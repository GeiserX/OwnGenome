use super::clinvar::text_or_null;
use super::*;
use crate::{state::mito_origin_needs_review, widgets};
use og_render::sections::{
    annotsv, chip, clinvar::D, lpa, mei, mito, mocha, sex_loss, smn1, str as repeats, vntyper,
};
use pycompat::fmt::fixed;

/// What `og chip report` starts each counted call's note with, and the
/// sentence it adds when the reads also fit an inherited heterozygous
/// variant (og-chip `CHIP_LABEL` and `fits_inherited`).
const CHIP_NOTE_LABEL: &str = "possible clonal haematopoiesis (not a diagnosis)";
const CHIP_GERMLINE_FIT: &str = "also fit an inherited heterozygous variant";

/// A class 4-5 row's benign-set AF for its finding: "no frequency data"
/// when step 05 says AnnotSV gave none, never blank, which would read as
/// rare. Null (no evidence line) for a row from before step 05 wrote its
/// per-record evidence, whatever its AF, so such a finding reads as before.
fn frequency(x: &Value) -> Read<Value> {
    let row = D::new(x, "AnnotSV row");
    if annotsv::no_frequency(&row)? {
        return Ok(s("no frequency data (unknown, not the same as rare)"));
    }
    if !annotsv::has_evidence(&row)? {
        return Ok(Value::Null);
    }
    Ok(match val(x, "population_af") {
        Value::Null => Value::Null,
        af => s(&format!(
            "{} (AnnotSV's aggregate over the benign records listed)",
            text(af)
        )),
    })
}

/// Step 05's `Benign_match` of a row in words, as the card's checks say it
/// ("only larger SVs around it"); null without the key.
fn benign_records(x: &Value) -> Read<Value> {
    Ok(match D::new(x, "AnnotSV row").opt("benign_match")? {
        Some(m) => s(annotsv::benign_match_text(m.string()?)),
        None => Value::Null,
    })
}

fn annotsv_support(summary: &Summary, x: &D<'_>) -> Read<String> {
    annotsv::support_text(x, truthy(val(data(summary, "annotsv"), "consensus")))
}

fn repeat_status(locus: &Value) -> Read<&str> {
    if string(locus, "sizing") == "no_call" {
        return Ok("");
    }
    let status = val(locus, "status");
    if !truthy(status) {
        return Ok("");
    }
    match status {
        Value::Str(s) => Ok(s),
        _ => Err(Malformed("repeat status is not a string".into())),
    }
}

fn repeat_flags(status: &str) -> impl Iterator<Item = &str> {
    status
        .split(',')
        .filter(|x| !x.is_empty() && *x != "normal")
}

fn benign_rfc1(locus: &Value) -> bool {
    string(locus, "locus") == "RFC1"
        && string(val(locus, "rfc1_motif"), "verdict") == "benign_motif"
}

/// Whether a repeat finding stays closed until the reader opens act results.
/// It follows the call's own grade, not the level it is shown at: a locus
/// policy, a failed filter or a wide interval lowers how sure the call is,
/// not how private it is. The collector's `clinical_may_act` says that a count
/// or its interval reaches the range to act on. Only one expanded copy of a recessive repeat beside
/// a clearly normal one is no act result, whatever its grade.
fn repeat_closes_with_act(locus: &Value, graded_act: bool, full: bool, recessive: bool) -> bool {
    graded_act
        || truthy(val(locus, "clinical_may_act"))
        || full && (!recessive || two_copies_may_be_expanded(locus))
}

/// A repeat without a grade to show whose interval reaches the disease range.
/// Only a finding closes a result, so this one is there to close the report.
fn reaching_finding(l: &Value) -> Result<Finding, og_render::model::Malformed> {
    let locus = val(l, "locus");
    let name = text(locus);
    let count = repeats::count(l)?;
    let filter = match repeats::failed_filter(l)?.as_deref() {
        Some(".") => {
            " Its filter status is unavailable (FILTER .: no filter was applied to the call), so the size is not reliable."
        }
        Some(_) => " ExpansionHunter did not pass this call, so the size is not reliable.",
        None => "",
    };
    let mut finding = Finding::new(
        Level::Review,
        "expansions",
        &["str", &text_or_null(locus)],
        format!("{name} repeat size to confirm"),
        format!(
            "The {name} repeat estimate ({count}) has no disease grade, but its interval reaches the disease range.{filter} A clinical test can settle the size."
        ),
    )
    .gene(locus)
    .detail(format!("{name} {count} repeats"))
    .evidence("Repeats", &s(&count))
    .evidence_fields(l, &[("95% interval", "ci"), ("Sizing", "allele_sizing")])
    .evidence("ExpansionHunter filter", val(l, "filter"));
    finding.close_with_act = true;
    Ok(finding)
}

/// Whether two alleles are expansion-sized by their estimate or by the upper
/// end of their interval, supported by the reads or not. Without a threshold
/// no allele is clearly normal.
fn two_copies_may_be_expanded(locus: &Value) -> bool {
    let Ok(min) = string(locus, "pathologic_min").parse::<u64>() else {
        return true;
    };
    let reaches = |size: &str| size.parse::<u64>().is_ok_and(|n| n >= min);
    let intervals: Vec<_> = string(locus, "ci").split('/').collect();
    string(locus, "repeat_count")
        .split('/')
        .enumerate()
        .filter(|&(i, count)| {
            let ci = if intervals.len() == 1 {
                intervals[0]
            } else {
                intervals.get(i).copied().unwrap_or("")
            };
            reaches(count) || ci.split_once('-').is_some_and(|(_, high)| reaches(high))
        })
        .count()
        >= 2
}

/// Count independently supported expansion-sized alleles. An estimated lower
/// bound can support an expansion without determining its exact size.
fn supported_expansions(locus: &Value) -> usize {
    let Ok(min) = string(locus, "pathologic_min").parse::<u64>() else {
        return 0;
    };
    let intervals: Vec<_> = string(locus, "ci").split('/').collect();
    string(locus, "repeat_count")
        .split('/')
        .zip(string(locus, "allele_sizing").split('/'))
        .enumerate()
        .filter(|&(i, (count, sizing))| {
            let ci = if intervals.len() == 1 {
                intervals[0]
            } else {
                intervals.get(i).copied().unwrap_or("")
            };
            matches!(sizing, "sized" | "in_repeat")
                && count.parse::<u64>().is_ok_and(|n| n >= min)
                && ci
                    .split('-')
                    .next()
                    .and_then(|n| n.parse::<u64>().ok())
                    .is_some_and(|n| n >= min)
        })
        .count()
}

pub(super) fn card(id: &str, summary: &Summary) -> Read<Adapter> {
    let mut out = Adapter::default();
    match id {
        "structural-variants" => {
            let m = summary.section("manta").data;
            let dl = summary.section("delly").data;
            let cn = summary.section("cnvpytor").data;
            let sv = summary.section("sv_consensus").data;
            let a = summary.section("annotsv").data;
            out.fact(
                "Manta VCF records (total / PASS)",
                format!("{} / {}", default(m, "total", "."), default(m, "pass", ".")),
            );
            out.fact(
                "Delly VCF records (total / PASS)",
                format!(
                    "{} / {}",
                    default(dl, "total", "."),
                    default(dl, "pass", ".")
                ),
            );
            out.fact(
                "CNVpytor CNVs (significant)",
                format!(
                    "{} ({})",
                    default(cn, "total", "."),
                    default(cn, "significant", ".")
                ),
            );
            out.fact("Consensus SVs (2+ callers)", cell(val(sv, "consensus")));
            let annotsv_data = D::new(a, "sections.annotsv.data");
            let none = annotsv::unavailable(&annotsv_data)?;
            // The SVs AnnotSV left without a class are not in that count,
            // and a table may be from an earlier run: the card says so, as
            // both reports do. With no count there is nothing to qualify.
            if none.is_none() {
                out.lines.extend(annotsv::unclassified_line(&annotsv_data));
                if let Some(note) = annotsv_data.opt("table_note")? {
                    out.lines.push(note.text()?);
                }
            }
            let unclassified = none.is_some();
            out.fact(
                "AnnotSV class 4 and 5",
                match none {
                    Some(why) => format!("unavailable ({why})"),
                    None => cell(val(a, "count")),
                },
            );
            // Only AnnotSV can add a finding here: without its result, or
            // with one that gives no class, the person page must not name
            // this card as assessed (person.js).
            if !summary.section("annotsv").state.ran() || unclassified {
                out.extra(
                    "unassessed",
                    s("called, not classified (AnnotSV has no result)"),
                );
            }
            let mut rows = Vec::new();
            for x in array(a, "rows")? {
                object_row(x)?;
                let record = D::new(x, "AnnotSV row");
                let mut r = row(x, &["type", "sv", "gt", "length", "acmg_class"]);
                let genes = if matches!(val(x, "genes"), Value::Null) {
                    ".".into()
                } else {
                    annotsv::genes_text(&record)?
                };
                let flags = if record.has("exon_edge") {
                    annotsv::flags(&record)?.join("; ")
                } else {
                    ".".into()
                };
                r.extend([
                    cell(&s(&genes)),
                    cell(&s(&annotsv::support_text(
                        &record,
                        truthy(val(a, "consensus")),
                    )?)),
                    cell(&s(&flags)),
                ]);
                rows.push(r);
            }
            out.table(
                &[
                    "Type", "Where", "Genotype", "Length", "Class", "Genes", "Support", "Checks",
                ],
                rows,
            );
            if truthy(a) {
                // Step 05's per-record evidence and unknown frequencies, said
                // only when a row carries them, as the report says them.
                let d = D::new(a, "sections.annotsv.data");
                if let Some(n) = annotsv::same_size_common(&d)? {
                    out.fact(annotsv::SAME_SIZE_LABEL, n);
                }
                // The class 4 or 5 SVs step 05's rules set aside (an MHC or
                // repeat-locus call, say): the count and one line each, in the
                // report's words and order, so the set-aside call is seen.
                if let Some(down) = d.opt("downgraded")? {
                    out.fact(annotsv::MOVED_LABEL, down.len()?.to_string());
                    out.lines.push(annotsv::MOVED_HEAD.to_owned());
                    for x in down.items()? {
                        out.lines.push(annotsv::moved_text(&x)?);
                    }
                }
                if annotsv::shows_evidence_note(&d)? {
                    out.lines.push(annotsv::BENIGN_EVIDENCE_NOTE.to_owned());
                }
                // The Genotype column holds the SV caller's call: the
                // report's caveat goes with it, as both reports give it.
                if array(a, "rows")?
                    .iter()
                    .any(|x| matches!(x, Value::Object(o) if o.contains_key("gt")))
                {
                    out.lines.push(annotsv::SV_GENOTYPE_NOTE.to_owned());
                }
            }
            out.attention = truthy(val(a, "count"));
        }
        "mei" => {
            let d = summary.section("mei").data;
            let sites = array(d, "sites")?;
            out.fact("Insertions called", cell(val(d, "calls")));
            let elements = fields(val(d, "by_element"))
                .map(|(k, v)| format!("{k} {}", text(v)))
                .collect::<Vec<_>>()
                .join(", ");
            out.fact("By element", text_or(&s(&elements), "none"));
            // A Reading column only when a row has one.
            let read = sites.iter().any(|x| mei::reading(x).is_some());
            // The call MEGAnE made at the site, so "call filtered out (LC)"
            // names the flagged call as the report does.
            let cells = sites
                .iter()
                .map(|site| {
                    let mut cells = row(
                        site,
                        &[
                            "gene",
                            "element",
                            "condition",
                            "inheritance",
                            "status",
                            "mean_depth",
                            "call",
                        ],
                    );
                    if mei::taf1_candidate(site) {
                        cells[4] = mei::TAF1_CANDIDATE.to_owned();
                    }
                    if read {
                        cells.push(mei::reading(site).unwrap_or_default().to_owned());
                    }
                    cells
                })
                .collect();
            let head = [
                "Gene",
                "Element",
                "Condition",
                "Inheritance",
                "Window status",
                "Depth",
                "Call",
                "Reading",
            ];
            out.table(&head[..if read { 8 } else { 7 }], cells);
            out.attention = sites
                .iter()
                .any(|x| !matches!(string(x, "status"), "" | "not seen"));
        }
        "expansions" => {
            let d = summary.section("expansions").data;
            let mut outside = 0;
            let mut rows = Vec::new();
            let mut gauge = Vec::new();
            let mut penetrance = Vec::new();
            let mut no_calls = 0;
            let loci = array(d, "loci")?;
            for l in loci {
                object_row(l)?;
                let taf1 = repeats::taf1_reference_repeat(l)?;
                let flagged = !taf1 && repeat_flags(repeat_status(l)?).next().is_some();
                outside += usize::from(flagged);
                let zone = val(l, "zone");
                let clinical = repeats::clinical_status(l)?;
                let withheld = repeats::withheld_in_saved_summary(d, l)?;
                let no_call = string(l, "sizing") == "no_call";
                no_calls += usize::from(no_call);
                out.attention |= !no_call
                    && !benign_rfc1(l)
                    && !withheld
                    && !matches!(clinical.as_str(), "normal" | "not_graded")
                    && (flagged || truthy(zone) || !clinical.is_empty());
                // A call ExpansionHunter did not pass reads "not assessed",
                // so the card is no negative screen at that locus: keep it
                // out of "Assessed, no finding".
                out.attention |= !no_call && repeats::failed_filter(l)?.is_some();
                let status = if no_call {
                    "no call".to_owned()
                } else {
                    repeats::reading_status(d, l)?
                };
                let shown = match status.as_str() {
                    "" => "not graded".to_owned(),
                    "not graded" | "no call" => status.clone(),
                    "not sized" => format!("not sized; {}", repeats::NOT_SIZED),
                    s if s.starts_with("not assessed") => status.clone(),
                    _ => format!("\"{status}\""),
                };
                // Stranger reads a count of reduced penetrance as a plain full
                // mutation: the range says what it is.
                let note = if withheld && !taf1 {
                    None
                } else {
                    repeats::clinical_text(l)?.or(repeats::penetrance_text(l)?)
                };
                let shown = match note {
                    Some(p) => format!("{shown}; {p}"),
                    // A filtered call keeps its "not assessed" reading, the
                    // filter and the raw grade; the motif note follows it.
                    None if benign_rfc1(l) && shown.starts_with("not assessed") => {
                        format!("{shown}; motif evidence does not support the RFC1 size flag")
                    }
                    None if benign_rfc1(l) => {
                        "Motif evidence does not support the RFC1 size flag".to_owned()
                    }
                    None => shown,
                };
                let count = if matches!(val(l, "repeat_count"), Value::Str(_)) {
                    repeats::count(l)?
                } else {
                    cell(val(l, "repeat_count"))
                };
                let mut r = vec![cell(val(l, "locus")), cell(&s(&count)), shown];
                if taf1 {
                    r.extend([".".to_owned(), ".".to_owned()]);
                } else {
                    r.extend(row(l, &["normal_max", "pathologic_min"]));
                }
                r.extend(row(l, &["ci", "sizing"]));
                r.push(if truthy(zone) {
                    repeats::zone_text(l)?.unwrap_or_else(|| ".".into())
                } else {
                    ".".into()
                });
                rows.push(r);
                if !taf1 {
                    gauge.push((l.clone(), status));
                    penetrance.push(val(l, "penetrance").clone());
                }
            }
            // A record with no genotype is in the output but was not sized.
            out.fact("Loci in output", cell(val(d, "records")));
            out.fact("No call", no_calls.to_string());
            if !loci.is_empty() && no_calls == loci.len() {
                // Nothing sized is no negative screen: keep the card out of
                // "Assessed, no finding".
                out.attention = true;
                out.lines.push(
                    "Not assessed: ExpansionHunter sized no repeat at any locus (every locus in \
                     the output is a no call), so this is not a negative repeat screen."
                        .to_owned(),
                );
            }
            out.lines.extend(
                og_summary::repeat_holds::notes(d)
                    .into_iter()
                    .map(str::to_owned),
            );
            // Held chrX grades are no negative screen either.
            if let Some(l) = repeats::chrx_line(d)? {
                out.attention = true;
                out.lines.push(l);
            }
            out.lines.extend(repeats::short_read_line(d)?);
            let (lines, flagged) = og_render::sections::str::reading_lines(d)?;
            out.lines.extend(lines.into_iter().flatten());
            out.attention |= flagged;
            out.fact(
                "Outside Stranger's \"normal\"",
                if truthy(val(d, "stranger")) {
                    outside.to_string()
                } else {
                    "Stranger not run".into()
                },
            );
            for (label, key) in [
                ("In an intermediate zone", "intermediate"),
                ("Not sized from short reads", "unsized"),
            ] {
                let value = array(d, key)?
                    .iter()
                    .map(text)
                    .collect::<Vec<_>>()
                    .join(", ");
                out.fact(label, text_or(&s(&value), "none"));
            }
            out.table(
                &[
                    "Locus",
                    "Repeats",
                    "Report interpretation",
                    "Catalog normal max",
                    "Catalog upper cutoff",
                    "95% interval",
                    "Sizing",
                    "Intermediate zone",
                ],
                rows,
            );
            let mut widget = widgets::str_gauge(gauge);
            // person.js names a locus's range of reduced penetrance under its
            // gauge; a locus without one carries no key.
            if let Value::Object(w) = &mut widget
                && let Some(Value::Array(loci)) = w.get_mut("loci")
            {
                for (g, p) in loci.iter_mut().zip(penetrance) {
                    if let Value::Object(g) = g
                        && truthy(&p)
                    {
                        g.insert("penetrance".into(), p);
                    }
                }
            }
            out.extra("widget", widget);
        }
        "vntyper" => {
            let sec = summary.section("vntyper");
            out.facts(
                sec.data,
                &[
                    ("Result", "status"),
                    ("Confidence", "confidence"),
                    ("Mean depth over the repeat", "vntr_mean_depth"),
                ],
            );
            out.lines = vntyper::lines(&sec)?;
            out.attention = matches!(string(sec.data, "status"), "positive" | "possible");
        }
        "mito" => {
            let sec = summary.section("mito");
            let d = sec.data;
            out.facts(
                d,
                &[
                    ("PASS variants on chrM", "pass"),
                    ("Heteroplasmic alleles", "heteroplasmic"),
                ],
            );
            let a = val(d, "annotation");
            // Without a ClinVar file step 20 looked nothing up: no count.
            if string(a, "clinvar").starts_with("not annotated") {
                out.fact(
                    "ClinVar pathogenic or likely pathogenic",
                    "not assessed (no ClinVar file)",
                );
            } else if let Some(n) = get(a, "clinvar_plp") {
                out.fact("ClinVar pathogenic or likely pathogenic", cell(n));
            }
            let unresolved_filter = get(a, "clinvar_plp_unresolved_filter")
                .filter(|n| num(Some(n)).is_some_and(|n| n > 0.0));
            if let Some(n) = unresolved_filter {
                out.fact(mito::UNRESOLVED_PLP_LABEL, cell(n));
            }
            let sites = array(d, "heteroplasmic_sites")?;
            let flagged = |x: &Value, key: &str| truthy(val(x, key));
            let has_flags = sites.iter().any(|x| {
                flagged(x, "origin_edge") || flagged(x, "low_af") || flagged(x, "artifact_prone")
            });
            let rows = sites
                .iter()
                .map(|x| {
                    // VCF-style, as the static report prints it: the raw REF
                    // and ALT are not HGVS for an indel or a multi-allelic site.
                    let mut row = vec![
                        format!(
                            "chrM:{} {}>{}",
                            text(val(x, "pos")),
                            text(val(x, "ref")),
                            text(val(x, "alt"))
                        ),
                        num(get(x, "af"))
                            .map_or_else(|| ".".into(), |n| format!("{}%", fixed(n * 100.0, 1))),
                    ];
                    if has_flags {
                        // Same wording as the HTML report's Flags column (og-render mito.rs).
                        let mut flags = Vec::new();
                        if flagged(x, "origin_edge") {
                            flags.push("origin edge");
                        }
                        if flagged(x, "low_af") {
                            flags.push("low AF (<10%)");
                        }
                        if flagged(x, "artifact_prone") {
                            flags.push("artifact-prone site");
                        }
                        row.push(flags.join("; "));
                    }
                    row
                })
                .collect();
            if has_flags {
                out.table(&["Site", "Allele fraction", "Flags"], rows);
            } else {
                out.table(&["Site", "Allele fraction"], rows);
            }
            out.lines = mito::mito_lines(&sec)?;
            out.attention = num(get(a, "clinvar_plp")).is_some_and(|n| n > 0.0)
                || array(d, "confirmed")?
                    .iter()
                    .any(mito::confirmed_sample_call)
                || mito_origin_needs_review(d)
                || unresolved_filter.is_some();
        }
        "lpa" => {
            let sec = summary.section("lpa");
            let d = sec.data;
            let message = string(d, "message");
            let repeats = if string(d, "status") == "estimated" {
                format!(
                    "{} ({})",
                    text(val(d, "kiv2_copies")),
                    lpa::interval_text(
                        message,
                        &text(val(d, "ci95_low")),
                        &text(val(d, "ci95_high"))
                    )
                )
            } else {
                cell(val(d, "status"))
            };
            out.fact("KIV-2 repeats", repeats);
            out.fact("Class", cell(val(d, "class")));
            if truthy(val(d, "null_allele")) {
                out.fact(
                    "KIV-2 4925G>A splice variant",
                    smn1::marker_state(val(d, "null_allele"))?,
                );
            }
            out.lines = lpa::lines(&sec)?;
            out.attention = og_summary::lpa::evidence(d).has_signal();
            let mut widget = widgets::lpa(d);
            // The whisker's label says what the interval covers (step 46's
            // message); person.js reads it, a widget without it keeps "95%
            // interval".
            if let (Value::Object(w), Some(label)) = (&mut widget, lpa::interval_label(message)) {
                w.insert("interval".into(), s(label));
            }
            out.extra("widget", widget);
        }
        "chip" => {
            let sec = summary.section("chip");
            let d = sec.data;
            let calls = array(d, "calls")?;
            out.fact("CHIP calls", calls.len().to_string());
            out.fact(
                "Typical read-support threshold (VAF)",
                cell(val(d, "median_limit")),
            );
            out.fields_table(
                &["Gene", "Change", "VAF", "Alt reads", "Depth", "Status"],
                calls,
                &[
                    "gene",
                    "protein_change",
                    "vaf",
                    "alt_reads",
                    "depth",
                    "status",
                ],
            );
            out.lines = chip::lines(&sec, &text(val(summary.root(), "sample")))?;
            let high = chip::high_fraction_hotspots(&sec)?;
            if !high.is_empty() {
                out.fact("High-fraction hotspots for review", high.len().to_string());
            }
            out.attention = !calls.is_empty() || !high.is_empty();
            out.extra("widget", widgets::chip(array(d, "genes")?, calls));
        }
        "mosaic" => {
            let sec = summary.section("mosaic_sex_loss");
            let d = sec.data;
            let call = string(d, "call");
            let label = match call {
                "not_detected" if sex_loss::depth_only(&sec)? => sex_loss::DEPTH_ONLY_LABEL,
                "not_detected" => "not detected above 10%",
                "gain" => "an extra copy, not a loss",
                "imbalance" => "chrX allele fractions shifted, copy state unresolved",
                "inconclusive" => sex_loss::INCONCLUSIVE_LABEL,
                "regional" => "regional shift in chrX (does not show a whole-X loss)",
                "extent_unresolved" => "a chrX change whose extent is not known",
                "not_estimated" => "not estimated",
                _ => call,
            };
            out.fact(
                text_or(val(d, "chrom"), "chrY or chrX"),
                if label.is_empty() { "." } else { label },
            );
            out.lines.push(text_or(val(d, "reason"), ""));
            out.lines.extend(sex_loss::lines(&sec)?);
            out.attention = matches!(
                call,
                "detected"
                    | "gain"
                    | "imbalance"
                    | "inconclusive"
                    | "regional"
                    | "extent_unresolved"
            );
        }
        "mosaic-mca" => {
            let sec = summary.section("mosaic");
            let d = sec.data;
            let calls = array(d, "calls")?;
            out.fact("Status", cell(val(d, "status")));
            out.fact(
                "Calls reported",
                get(d, "calls_reported").map_or_else(|| calls.len().to_string(), cell),
            );
            // The floor is where reporting starts, not what MoChA is sure to
            // find: its read-sampling part is worked out for a 10 Mb event,
            // and phasing errors and read bias are not in it.
            let floor = cell(val(d, "floor"));
            let floor = if matches!(floor.as_str(), "" | ".") {
                floor
            } else {
                format!(
                    "{floor}: nothing below it is reported, and an event above it can still be \
                     missed (the read-sampling part is for a 10 Mb gain or loss of one copy)"
                )
            };
            out.fact("Reporting floor (cell fraction)", floor);
            out.fields_table(
                &[
                    "Chromosome",
                    "Start",
                    "End",
                    "Length (Mb)",
                    "Type",
                    "Cell fraction",
                ],
                calls,
                &[
                    "chrom",
                    "start",
                    "end",
                    "length_mb",
                    "type",
                    "cell_fraction",
                ],
            );
            out.lines = mocha::lines(&sec)?;
            out.attention = !calls.is_empty();
        }
        _ => unreachable!(),
    }
    Ok(out)
}

pub(super) fn findings(summary: &Summary, page: bool, found: &mut Vec<Finding>) {
    let annotsv = data(summary, "annotsv");
    // The rows may be from an earlier run (group_c::annotsv_screen): each
    // finding says so, and none of them is a result to act on yet.
    let doubt = str_val(val(annotsv, "table_note"));
    // The second caller of a row comes from step 22's file alone: one of an
    // earlier run confirms nothing. The finding names the file.
    let current = doubt.is_empty() && !summary.section("annotsv").older;
    for x in rows(val(annotsv, "rows")) {
        add_row(found, "structural-variants", Level::Act, || {
            object_row(x)?;
            let genes = array(x, "genes")?;
            let gene = genes.first().unwrap_or(&Value::Null);
            let all = genes
                .iter()
                .map(|g| match g {
                    Value::Str(t) => Ok(t.as_str()),
                    _ => Err(Malformed("gene is not a string".into())),
                })
                .collect::<Read<Vec<_>>>()?;
            let genes = all.join(", ");
            let kind = text_or(val(x, "type"), "structural change");
            let class = val(x, "acmg_class");
            let gt = val(x, "gt");
            let depth_only = str_val(val(x, "caller")) == "cnvpytor"
                && matches!(str_val(gt), "" | "." | "./." | ".|.");
            let genotype = if depth_only {
                s("unresolved (read-depth evidence)")
            } else {
                gt.clone()
            };
            let sv = val(x, "sv");
            let length = num(get(x, "length"))
                .or_else(|| string(x, "length").trim().parse().ok())
                .filter(|n| n.is_finite())
                .unwrap_or(0.0)
                .abs() as i128;
            // Class 4 or 5 sets no minimum size: an SV can be 50 bases in
            // one exon, so the title gives the size, not "Large".
            let size = if length > 0 {
                format!(" ({} bp)", pycompat::fmt::int_grouped(length))
            } else {
                String::new()
            };
            let length = pycompat::fmt::int_grouped(length);
            let summary_genes = if genes.is_empty() { "no gene" } else { &genes };
            let mut first = kind.chars();
            let title_kind: String = first
                .next()
                .map(|c| c.to_uppercase().chain(first).collect())
                .unwrap_or_default();
            // AnnotSV's class reads the gene content, not whether the call is
            // real: with one caller, or callers not known, the change itself
            // is unconfirmed, so the finding is a possible one to review.
            let support = annotsv_support(summary, &D::new(x, "AnnotSV row"))?;
            let confirmed = num(get(x, "support")).is_some_and(|n| n >= 2.0);
            let (title, mut said) = if confirmed {
                (
                    format!("{title_kind} over {summary_genes}{size}"),
                    format!(
                        "A {kind} of {length} bases that AnnotSV ranks class {}. Short-read calls can misplace the ends of a structural change or misjudge its size: confirm it.",
                        text(class)
                    ),
                )
            } else {
                (
                    format!("Possible {kind} over {summary_genes}{size}"),
                    format!(
                        "A possible {kind} of {length} bases that AnnotSV ranks class {}. Caller support: {support}. The class describes the genes it would affect, not whether the change is real: it needs confirmation with another test before anything is decided on it.",
                        text(class)
                    ),
                )
            };
            if !doubt.is_empty() {
                said += &format!(" {doubt}.");
            }
            if str_val(val(x, "rule"))
                .split(';')
                .any(|rule| rule == "duphold_small")
            {
                said += " Duphold depth is uncalibrated up to 300 bp and cannot confirm this call.";
            }
            let class_five = text(class) == "5" && !depth_only;
            let mut finding = Finding::new(
                if class_five && confirmed && current {
                    Level::Act
                } else {
                    Level::Review
                },
                "structural-variants",
                &["sv", &text_or_null(sv)],
                title,
                said,
            )
            .gene(gene)
            .genes(&all)
            .detail(text_or(sv, ""))
            .event(EventKey::from_parts(str_val(val(x, "type")), str_val(sv)))
            .evidence("Class", class)
            .evidence("Callers", &s(&support))
            .evidence("Genotype", &genotype)
            .evidence(
                "Genotype caveat",
                &if depth_only || matches!(str_val(gt), "" | "." | "./." | ".|.") {
                    Value::Null
                } else {
                    s(annotsv::SV_GENOTYPE_NOTE)
                },
            )
            .evidence("Benign records", &benign_records(x)?)
            .evidence_fields(
                x,
                &[("Same-size benign record at 1% or more", "clinical_common")],
            )
            .evidence("Benign-set AF", &frequency(x)?)
            .viewer(text_or(sv, "").replace(' ', ""));
            // Review tier is about how sure the call is. The genes a class 5
            // change would hit stay as private as an act result: closed until
            // the reader opens act results.
            finding.close_with_act = class_five;
            Ok(Some(finding))
        });
    }
    let expansions = data(summary, "expansions");
    for l in rows(val(expansions, "loci")) {
        add_row(found, "expansions", Level::Act, || {
            object_row(l)?;
            let clinical = repeats::clinical_status(l)?;
            if string(l, "sizing") == "no_call"
                || repeats::withheld_in_saved_summary(expansions, l)?
                || benign_rfc1(l)
            {
                return Ok(None);
            }
            let mut flags = repeat_flags(repeat_status(l)?);
            let first = flags.next();
            if matches!(clinical.as_str(), "not_graded" | "normal")
                || first.is_none() && !truthy(val(l, "zone")) && clinical.is_empty()
            {
                return if truthy(val(l, "clinical_may_act")) {
                    reaching_finding(l).map(Some)
                } else {
                    Ok(None)
                };
            }
            let full = first
                .filter(|s| s.contains("full"))
                .or_else(|| flags.find(|s| s.contains("full")));
            let what = match full.or(first) {
                Some("pre_mutation") => "catalog intermediate size band".to_owned(),
                Some("full_mutation") => "full-mutation range".to_owned(),
                Some(s) => s.replace('_', " "),
                // The class only: the label's reassurance (not disease-causing)
                // is about one allele, and the zone column names that allele.
                None => {
                    let label = text_or(val(l, "zone_label"), "intermediate");
                    format!("{} range", label.split(" (").next().unwrap_or(&label))
                }
            };
            let count = if truthy(val(l, "repeat_count")) {
                repeats::count(l)?
            } else {
                "not given".into()
            };
            let locus = val(l, "locus");
            let name = text(locus);
            let recessive = matches!(name.as_str(), "RFC1" | "FXN") && full.is_some();
            let expansion_count = if recessive {
                supported_expansions(l)
            } else {
                0
            };
            let needs_second = recessive && expansion_count < 2;
            let note = repeats::clinical_text(l)?;
            // ExpansionHunter did not pass the call (LowDepth): the size, and
            // so Stranger's grade, rests on too few reads to act on.
            let filter = repeats::failed_filter(l)?;
            let graded_act = (clinical == "action"
                || clinical.is_empty() && note.is_none() && full.is_some())
                && !needs_second;
            let act = graded_act && filter.is_none();
            let next = if act {
                "See a clinical geneticist."
            } else {
                "Clinical meaning depends on the locus and the quality of the repeat estimate. A genetic counsellor can help interpret the result."
            };
            let sizing = val(l, "allele_sizing");
            // A count Stranger reads as a full mutation can sit in a range of
            // reduced penetrance (HTT 36-39). Each allele is read on its own:
            // the title follows the most severe one, so a pair with an allele
            // above the range (or one not sized) keeps Stranger's reading,
            // and the sentence names the allele of reduced penetrance.
            let alleles = repeats::penetrance_alleles(l)?;
            let (title, said) = if let Some(f) = filter.as_deref() {
                let why = if f == "." {
                    "Its filter status is unavailable (FILTER .: no filter was applied to the call)"
                        .to_owned()
                } else {
                    format!(
                        "ExpansionHunter did not pass this call ({f}: too little depth at the locus or too few reads across the repeat's edges)"
                    )
                };
                (
                    format!("{name} repeat flag from a call that did not pass its filter"),
                    format!(
                        "{name} has {count} estimated repeats, and Stranger reads it as \"{what}\". {why}, so the size is not reliable and the result is not assessed. Confirm it with a clinical repeat test before acting on it."
                    ),
                )
            } else if let Some(note) = note {
                // The card retains the source. Keep the compact finding's stored
                // note and the recollection message for older summaries.
                let stored = val(l, "clinical_note");
                let said = if truthy(stored) {
                    format!("{name} has {count} repeats. {}", text(stored))
                } else {
                    format!("The {name} repeat estimate is {count}. {note}")
                };
                (format!("{name} repeat result"), said)
            } else if needs_second {
                let result = if expansion_count == 1 {
                    "This screen supports one expansion-sized allele"
                } else {
                    "This screen cannot establish how many alleles are expanded"
                };
                (
                    format!("{name} repeat evidence to review"),
                    format!(
                        "{name} has {count} estimated repeats. {result}. The associated recessive condition requires a disease-causing change on both copies."
                    ),
                )
            } else {
                match repeats::penetrance_text(l)? {
                    Some(p) if matches!(alleles, Some((_, false))) => (
                        format!("{name} repeat in a reduced-penetrance range"),
                        format!(
                            "{name} has {count} repeats: Stranger reads it as \"{what}\", but {p}. {next}"
                        ),
                    ),
                    Some(p) => (
                        format!("{name} repeat in the {what}"),
                        format!(
                            "{name} has {count} repeats: Stranger reads it as \"{what}\"; {p}. {next}"
                        ),
                    ),
                    None => (
                        format!("{name} repeat in the {what}"),
                        format!(
                            "{name} has {count} repeats: Stranger reads it as \"{what}\". {next}"
                        ),
                    ),
                }
            };
            let mut finding = Finding::new(
                if act { Level::Act } else { Level::Review },
                "expansions",
                &["str", &text_or_null(locus)],
                title,
                said,
            )
            .gene(locus)
            .detail(format!("{name} {count} repeats"))
            .evidence("Repeats", &s(&count))
            .evidence_fields(
                l,
                &[
                    ("95% interval", "ci"),
                    ("Stranger upper cutoff", "pathologic_min"),
                    ("Reduced penetrance", "penetrance"),
                ],
            )
            .evidence(
                "Sizing",
                if truthy(sizing) {
                    sizing
                } else {
                    val(l, "sizing")
                },
            )
            .evidence("ExpansionHunter filter", val(l, "filter"))
            .evidence(
                "Stranger grade",
                if filter.is_some() {
                    val(l, "status")
                } else {
                    &Value::Null
                },
            );
            finding.close_with_act =
                repeat_closes_with_act(l, graded_act, full.is_some(), recessive);
            Ok(Some(finding))
        });
    }
    let vn = data(summary, "vntyper");
    let status = string(vn, "status");
    if matches!(status, "positive" | "possible") {
        found.push(
            Finding::new(
                if status == "positive" {
                    Level::Act
                } else {
                    Level::Review
                },
                "vntyper",
                &["muc1", status],
                format!("MUC1 kidney gene: {status}"),
                format!(
                    "VNtyper reads the MUC1 repeat as {status}; it needs a clinical confirmation."
                ),
            )
            .gene(&s("MUC1"))
            .evidence("Confidence", val(vn, "confidence")),
        );
    }
    let lp = data(summary, "lpa");
    let lpa_evidence = og_summary::lpa::evidence(lp);
    if lpa_evidence.has_signal() {
        // Step 46's KIV-2 4925G>A splice variant, read apart from the count:
        // when present or uncertain, the finding says so beside the signal.
        let splice = val(lp, "null_allele");
        let splice_state = matches!(str_val(val(splice, "status")), "present" | "uncertain")
            .then(|| smn1::marker_state(splice).ok())
            .flatten();
        let mut text = lpa_evidence.message();
        if splice_state.is_some() {
            text.push_str(
                " The KIV-2 4925G>A splice variant was also read. It lowers the Lp(a) made from \
                 the copy that carries it, but short reads cannot tell which copy that is, so it \
                 does not cancel this finding.",
            );
        }
        let mut finding = Finding::new(
            Level::Review,
            "lpa",
            &["lpa"],
            "Genetic finding associated with higher Lp(a)",
            text,
        )
        .gene(&s("LPA"))
        .evidence_fields(lp, &[("KIV-2 repeats", "kiv2_copies"), ("Class", "class")]);
        if let Some(state) = splice_state {
            finding = finding.evidence("KIV-2 4925G>A splice variant", &s(&state));
        }
        found.push(finding);
    }
    // The filters Mutect2 lacked, as the card and the reports say it: without
    // the contamination estimate another person's DNA can pass as a clone. A
    // value the card cannot read fails there and does not hide the calls here.
    let filters = chip::filters_line(&summary.section("chip"))
        .ok()
        .flatten()
        .map_or(Value::Null, |line| s(&line));
    for c in rows(val(data(summary, "chip"), "high_fraction_hotspots")) {
        add_row(found, "chip", Level::Review, || {
            object_row(c)?;
            let gene = val(c, "gene");
            let change = val(c, "protein_change");
            Ok(Some(Finding::new(
                Level::Review,
                "chip",
                &["high_fraction_hotspot", &text_or_null(gene), &text_or_null(change)],
                format!("High-fraction hotspot in {} for review",text(gene)),
                format!("{} {} was detected in the sampled DNA, origin unresolved (inherited vs acquired blood clone). This finding is outside the CHIP count. Review it with a clinician.",text(gene),text(change)),
            ).gene(gene)
                .evidence("VAF", val(c, "vaf"))
                .evidence("Reads", &s(&format!("{} of {}",text(val(c,"alt_reads")),text(val(c,"depth")))))
                .evidence("FILTER", val(c,"filter"))
                .evidence("Mutect2 filters", &filters)))
        });
    }
    for c in rows(val(data(summary, "chip"), "calls")) {
        add_row(found, "chip", Level::Review, || {
            object_row(c)?;
            let gene = val(c, "gene");
            let change = val(c, "protein_change");
            // og chip report adds the germline-fit sentence to the note of
            // each call whose reads fit an inherited heterozygous variant.
            // A note in that format without it rules the fit out; a note
            // from before has no answer, so it keeps the neutral sentence.
            // og chip report runs the fit test only with a depth of 1 or
            // more, so without one the missing sentence rules nothing out.
            let note = string(c, "note");
            let tested = text(val(c, "depth"))
                .trim()
                .parse::<f64>()
                .is_ok_and(|d| d.is_finite() && d >= 1.0);
            let origin = if note.contains(CHIP_GERMLINE_FIT) {
                "Its read counts also fit an inherited variant. A parent without the variant does not settle its origin because a constitutional variant can arise de novo. A clinician can arrange testing of a suitable non-blood tissue."
            } else if tested && note.starts_with(CHIP_NOTE_LABEL) {
                "Its allele fraction is low for an inherited heterozygous variant. The fraction alone cannot establish origin. Confirmation still needs a clinical test."
            } else {
                "An inherited variant and an acquired clone can produce similar read counts."
            };
            Ok(Some(
                Finding::new(
                    Level::Review,
                    "chip",
                    &["chip", &text_or_null(gene), &text_or_null(change)],
                    format!("Possible CHIP finding in {}", text(gene)),
                    format!(
                        "The {} {} variant was detected in the sampled DNA. {origin} A CHIP diagnosis requires clinical assessment. In population studies CHIP also went with a higher risk of coronary heart disease; a clinician can review the usual heart risk factors. This screen does not measure that risk.",
                        text(gene),
                        text_or(change, "")
                    ),
                )
                .gene(gene)
                .evidence("VAF", val(c, "vaf"))
                .evidence("Reads", &s(&format!("{} of {}", text(val(c, "alt_reads")), text(val(c, "depth")))))
                .evidence("Interpretation", val(c, "note"))
                .evidence("Mutect2 filters", &filters),
            ))
        });
    }
    // Depth and the allele fractions disagree on a small chrX loss: a question
    // still open, so it is no "Assessed, no finding", and no loss either.
    let loss = data(summary, "mosaic_sex_loss");
    if string(loss, "call") == "inconclusive" {
        found.push(Finding::new(
            Level::Review,
            "mosaic",
            &["sex-loss", "inconclusive"],
            "A small loss of one chrX is possible but unresolved",
            text_or(val(loss, "reason"), sex_loss::INCONCLUSIVE_LABEL),
        ));
    }
    for c in rows(val(data(summary, "mosaic"), "calls")) {
        add_row(found, "mosaic-mca", Level::Review, || {
            object_row(c)?;
            let kind = text_or(val(c, "type"), "change");
            let chrom = val(c, "chrom");
            let start = val(c, "start");
            let fraction = val(c, "cell_fraction");
            // MoChA's Undetermined: it could not tell the type, so the
            // sentence names no gain, loss or CN-LOH and says so.
            let (what, unknown) = if kind == "undetermined" {
                (
                    "mosaic change of unknown type".to_owned(),
                    ", but could not tell whether it is a gain, a loss or a copy-neutral loss of heterozygosity",
                )
            } else {
                (kind, "")
            };
            Ok(Some(
                Finding::new(
                    Level::Review,
                    "mosaic-mca",
                    &["mca", &text_or_null(chrom), &text_or_null(start)],
                    format!("A {what} on {} in some blood cells", text(chrom)),
                    format!(
                        "MoChA sees a {what} of {} Mb on {} in a share of the blood cells ({}){unknown}. It can be an acquired blood clone or a constitutional mosaic event, present since early development; one blood sample cannot tell which.",
                        text(val(c, "length_mb")),
                        text(chrom),
                        text(fraction)
                    ),
                )
                .evidence(
                    "Where",
                    &s(&format!(
                        "{}:{}-{}",
                        text(chrom),
                        text(start),
                        text(val(c, "end"))
                    )),
                )
                .evidence("Cell fraction", fraction),
            ))
        });
    }
    let listed = if page { 3 } else { usize::MAX };
    for x in rows(val(data(summary, "exomiser"), "genes"))
        .iter()
        .take(listed)
    {
        add_row(found, "exomiser", Level::Review, || {
            object_row(x)?;
            let gene = val(x, "gene");
            let title = if page {
                format!(
                    "Symptom ranking: {} ranks {}",
                    text(gene),
                    text(val(x, "rank"))
                )
            } else {
                format!("Symptom ranking: {}", text(gene))
            };
            Ok(Some(
                Finding::new(
                    Level::Review,
                    "exomiser",
                    &["exomiser", &text_or_null(gene)],
                    title,
                    "A ranking to bring to a clinical geneticist, not a diagnosis.",
                )
                .gene(gene)
                .evidence_fields(x, &[("Score", "exomiser_score"), ("Inheritance", "moi")]),
            ))
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(sections: &str) -> Summary {
        Summary::parse(&format!(r#"{{"sections": {{{sections}}}}}"#)).unwrap()
    }

    fn findings_of(summary: &Summary) -> Vec<Finding> {
        let mut found = Vec::new();
        findings(summary, true, &mut found);
        found
    }

    /// Depth reads a small chrX loss and the allele fractions rule it out: the
    /// question is open, so the card is not under "Assessed, no finding", and
    /// nothing says that a loss was found. A measured negative stays there.
    #[test]
    fn an_inconclusive_small_chrx_loss_is_open_and_no_loss() {
        const WHY: &str = "the two disagree and no loss is called";
        let page = |call: &str| {
            let summary = parse(&format!(
                r#""mosaic_sex_loss": {{"state": "ok", "title": "Mosaic loss of chromosome Y or X",
                "data": {{"call": "{call}", "chrom": "chrX", "reason": "{WHY}",
                "loss_depth": 0.12, "loss_af": 0.01}}}}"#
            ));
            let body = super::super::build_summary("S", &summary, None, None);
            let groups: Vec<_> = list(val(&body, "journal"))
                .iter()
                .filter(|j| list(val(j, "cards")).contains(&s("mosaic")))
                .map(|j| string(j, "key").to_owned())
                .collect();
            let said: Vec<_> = findings_of(&summary)
                .into_iter()
                .map(|f| (f.title, f.text))
                .collect();
            (card("mosaic", &summary).unwrap().attention, groups, said)
        };
        assert_eq!(
            page("inconclusive"),
            (
                true,
                vec!["look".to_owned()],
                vec![(
                    "A small loss of one chrX is possible but unresolved".to_owned(),
                    WHY.to_owned()
                )]
            )
        );
        assert_eq!(
            page("not_detected"),
            (false, vec!["assessed".to_owned()], Vec::new())
        );
    }

    #[test]
    fn unresolved_mito_observations_get_review_attention_without_attribution() {
        const ANNOTATED: &str = r#"{"pos":"3243","ref":"A","alt":"G",
            "clinvar_significance":"Pathogenic","origin_unresolved":true}"#;
        const UNCERTAIN: &str = r#"{"pos":"9000","ref":"A","alt":"G",
            "clinvar_significance":"Uncertain_significance"}"#;
        let catalog = |filter: &str| {
            format!(
                r#"{{"hgvs":"m.3243A>G","gene":"MT-TL1","disease":"Test condition","clinvar_id":"1",
                    "pmids":"1","note":"Synthetic call","af":"0.6","filter":"{filter}",
                    "origin_unresolved":true}}"#
            )
        };
        for (label, annotated, catalog, review) in [
            ("ClinVar P/LP", ANNOTATED, String::new(), true),
            ("Passing catalog", "", catalog("PASS"), true),
            ("Failed catalog", "", catalog("base_qual"), false),
            (
                "Unresolved allele filter",
                "",
                catalog("unresolved_allele_filter"),
                false,
            ),
            ("Uncertain annotation", UNCERTAIN, String::new(), false),
            ("No retained finding", "", String::new(), false),
        ] {
            let raw = format!(
                r#"{{"state":"ok","data":{{
                    "contamination_note":"The origin of disease-associated variants is unresolved.",
                    "annotation":{{"source":"VEP","clinvar_plp":0,"variants":[{annotated}]}},
                    "confirmed":[{catalog}]
                }}}}"#
            );
            let summary = parse(&format!(r#""mito":{raw}"#));
            let shown = card("mito", &summary).unwrap();
            let section = pycompat::json::loads(&raw).unwrap();
            let (headline, tone) =
                crate::state::headline("mito", Some(&section), &summary).unwrap();
            assert_eq!(
                (shown.attention, tone),
                (review, if review { "attention" } else { "info" }),
                "{label}"
            );
            assert!(
                shown
                    .facts
                    .contains(&strings(["ClinVar pathogenic or likely pathogenic", "0",]))
            );
            assert!(shown.lines.iter().any(|line| {
                line == "Listed mtDNA disease variants (a short list of common point variants, assets/mito_confirmed.tsv; not a full screen): 0"
            }));
            if review {
                assert!(headline.contains("origin is unresolved"), "{headline}");
            }
        }
    }

    fn mito_review_card(fields: &str) -> (Adapter, (String, &'static str)) {
        let raw = format!(r#"{{"state":"ok","data":{{{fields}}}}}"#);
        let summary = parse(&format!(r#""mito":{raw}"#));
        let shown = card("mito", &summary).unwrap();
        let section = pycompat::json::loads(&raw).unwrap();
        let headline = crate::state::headline("mito", Some(&section), &summary).unwrap();
        (shown, headline)
    }

    #[test]
    fn mito_review_includes_catalog_deletions_with_unresolved_origin() {
        let (shown, (headline, tone)) = mito_review_card(
            r#""deletions":{"total":1,"list_floor_pct":1.0,"listed":[{
                "bkp5":8469,"bkp3":13447,"length":4977,"level_pct":0.4,
                "known":{"disease":"Test condition","clinvar_id":"1","hgvs":"m.8470_13446del","pmids":"1"},
                "origin_unresolved":true
            }]}"#,
        );
        assert_eq!((shown.attention, tone), (true, "attention"));
        assert!(headline.contains("origin is unresolved"), "{headline}");
        assert!(headline.starts_with("Disease-associated"), "{headline}");

        let (shown, (_, tone)) = mito_review_card(
            r#""deletions":{"total":1,"list_floor_pct":1.0,"listed":[{
                "bkp5":1000,"bkp3":2000,"length":999,"level_pct":1.4
            }]}"#,
        );
        assert_eq!((shown.attention, tone), (false, "info"));
    }

    /// A deletion near a listed one (another junction, no ClinVar ID) whose
    /// origin is unresolved stays a review, but neither the headline nor the
    /// card calls it disease-associated or names it: the card says its
    /// breakpoints do not match the listed deletion, and the headline says so.
    #[test]
    fn a_near_deletion_of_unresolved_origin_is_not_called_disease_associated() {
        let (shown, (headline, tone)) = mito_review_card(
            r#""deletions":{"total":1,"list_floor_pct":1.0,"listed":[{
                "bkp5":8467,"bkp3":13447,"length":4979,"level_pct":0.4,
                "near_known":"m.8470_13446del","near_origin_unresolved":true
            }]}"#,
        );
        assert_eq!((shown.attention, tone), (true, "attention"));
        assert!(!headline.contains("Disease-associated"), "{headline}");
        assert!(
            headline.contains("origin is unresolved")
                && headline.contains("do not match the listed deletion"),
            "{headline}"
        );
        let lines = shown.lines.join("\n");
        assert!(
            lines.contains("near the listed deletion m.8470_13446del")
                && lines.contains("the catalog assigns it no ClinVar ID")
                && lines.contains("unnamed ones near a listed deletion (no ClinVar ID)"),
            "{lines}"
        );
    }

    #[test]
    fn mito_review_includes_clinvar_observations_with_unresolved_filters() {
        let (shown, (headline, tone)) = mito_review_card(
            r#""annotation":{"source":"VEP","clinvar_plp":0,"clinvar_plp_unresolved_filter":1,
                "variants":[{"pos":"3243","ref":"A","alt":"G","clinvar_significance":"Pathogenic",
                             "filter":"unresolved_allele_filter"}]}"#,
        );
        assert_eq!((shown.attention, tone), (true, "attention"));
        assert!(
            headline.contains("allele filters are unresolved"),
            "{headline}"
        );
        assert!(
            shown
                .facts
                .contains(&strings(["ClinVar pathogenic or likely pathogenic", "0",]))
        );
        assert!(shown.facts.contains(&strings([
            "ClinVar P/LP observations with unresolved allele filters",
            "1",
        ])));
    }

    /// The live mito card and headline of a synthetic sample whose only
    /// ClinVar P/LP chrM records have no star, or name only a trait of
    /// cultured cells, from `og summary collect`'s own reading of its folder.
    fn zero_star_mito_card(haplocheck: Option<&str>) -> (Adapter, (String, &'static str)) {
        use og_summary::collect::{Group, Input};
        use std::io::Write;
        use std::path::Path;

        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
        let sample = std::env::temp_dir().join(format!(
            "og-live-zero-star-{}-{}",
            std::process::id(),
            haplocheck.is_some()
        ));
        std::fs::create_dir_all(sample.join("mito")).unwrap();
        let mut vcf = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        vcf.write_all(
            b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
              chrM\t5000\t.\tC\tT\t50\tPASS\t.\tGT:AF\t0/1:0.40\n\
              chrM\t5001\t.\tC\tT\t50\tPASS\t.\tGT:AF\t0/1:0.40\n\
              chrM\t2939\t.\tC\tA\t50\tPASS\t.\tGT:AF\t0/1:0.30\n",
        )
        .unwrap();
        std::fs::write(
            sample.join("mito/S_chrM_filtered.vcf.gz"),
            vcf.finish().unwrap(),
        )
        .unwrap();
        std::fs::write(
            sample.join("mito/S_chrM_annotated.tsv"),
            "# clinvar\t2026-10-01\t-\n# gnomad\tv3.1\t-\n\
             chrom\tpos\tref\talt\tfilter\taf\tclinvar_id\tclinvar_significance\tclinvar_review\t\
             clinvar_condition\tgnomad_af_hom\tgnomad_af_het\tgnomad_max_hl\n\
             chrM\t5000\tC\tT\tPASS\t0.4\t1\tPathogenic\tno_assertion_criteria_provided\tTetralogy_of_Fallot\t0\t0\t0\n\
             chrM\t5001\tC\tT\tPASS\t0.4\t2\tLikely_pathogenic\tno_classification_for_the_single_variant\tTetralogy_of_Fallot\t0\t0\t0\n\
             chrM\t2939\tC\tA\tPASS\t0.3\t9627\tPathogenic\tcriteria_provided,_single_submitter\tChloramphenicol_resistance\t0\t0\t0\n",
        )
        .unwrap();
        if let Some(check) = haplocheck {
            std::fs::write(sample.join("mito/S_haplocheck.txt"), check).unwrap();
        }
        let collected = og_summary::collect::collect(&Input {
            sample: "S".into(),
            sample_dir: sample.display().to_string(),
            declared_sex: None,
            assets: root.join("assets").display().to_string(),
            group: Group::C,
            tables: root.join("bin").display().to_string(),
        })
        .unwrap()
        .to_json();
        std::fs::remove_dir_all(&sample).unwrap();
        let text = pycompat::json::dumps(&collected, &Default::default()).unwrap();
        let summary = Summary::parse(&text).unwrap();
        let section = get(get(&collected, "sections").unwrap(), "mito")
            .unwrap()
            .clone();
        let shown = card("mito", &summary).unwrap();
        let headline = crate::state::headline("mito", Some(&section), &summary).unwrap();
        (shown, headline)
    }

    #[test]
    fn zero_star_mito_clinvar_records_raise_no_live_attention() {
        // A Haplocheck report that found no contamination: the records
        // would count. No report: their origin would need review.
        for check in [
            Some("Sample\tContamination Status\tContamination Level\nS\tNO\t0.00\n"),
            None,
        ] {
            let (shown, (headline, tone)) = zero_star_mito_card(check);
            assert_eq!(
                (shown.attention, tone),
                (false, "info"),
                "{check:?}: {headline}"
            );
            assert!(
                shown
                    .facts
                    .contains(&strings(["ClinVar pathogenic or likely pathogenic", "0",])),
                "{check:?}"
            );
            // Each row the count leaves out says why on the card.
            for (site, why) in [
                (
                    "chrM:5000 C>T",
                    "0-star ClinVar record (no assertion criteria): not counted",
                ),
                (
                    "chrM:5001 C>T",
                    "no recognized nonzero ClinVar review status: not counted",
                ),
                (
                    "chrM:2939 C>A",
                    "a trait of cultured cells, not a disease (ClinVar condition): not counted",
                ),
            ] {
                assert!(
                    shown
                        .lines
                        .iter()
                        .any(|l| l.trim_start().starts_with(site) && l.ends_with(why)),
                    "{check:?}: {site} says {why:?}: {:#?}",
                    shown.lines
                );
            }
        }
    }

    #[test]
    fn mito_without_a_clinvar_file_shows_no_count() {
        let (shown, _) = mito_review_card(
            r#""annotation":{"source":"VEP","clinvar":"not annotated: no ClinVar file given",
                "clinvar_plp":0,"variants":[]}"#,
        );
        assert!(shown.facts.contains(&strings([
            "ClinVar pathogenic or likely pathogenic",
            "not assessed (no ClinVar file)",
        ])));
    }

    #[test]
    fn high_fraction_hotspot_is_visible_without_a_chip_call() {
        let summary = parse(
            r#""chip":{"state":"ok","data":{
            "calls":[],"genes":[],"other":0,"median_depth":40,"median_limit":0.1,
            "high_fraction_hotspots":[{"gene":"JAK2","protein_change":"V617F",
              "vaf":"0.500","alt_reads":"20","depth":"40","filter":"PASS",
              "note":"V617F, origin unresolved"}]}}"#,
        );
        let shown = card("chip", &summary).unwrap();
        let lines = shown.lines.join("\n");
        assert!(
            shown.attention && !lines.contains("No CHIP call."),
            "{lines}"
        );
        for term in [
            "JAK2",
            "V617F",
            "0.500",
            "20 of 40",
            "PASS",
            "origin unresolved",
            "outside the CHIP count",
        ] {
            assert!(lines.contains(term), "{term}: {lines}");
        }
        let found = findings_of(&summary);
        assert_eq!(found.len(), 1);
        assert!(found[0].title.contains("JAK2") && !found[0].title.contains("Possible CHIP"));
        assert!(found[0].text.contains("origin unresolved"));
        assert!(evidence_of(&found[0]).join(" ").contains("PASS"));
    }

    #[test]
    fn possible_chip_keeps_the_inherited_variant_evidence() {
        let summary = parse(
            r#""chip":{"state":"ok","data":{"calls":[
              {"gene":"IDH2","protein_change":"R140Q","vaf":"0.300","alt_reads":"9","depth":"30",
               "note":"possible clonal haematopoiesis (not a diagnosis): hotspot R140; 9 of 30 reads also fit an inherited heterozygous variant"}
            ]}}"#,
        );
        let found = findings_of(&summary);
        assert_eq!(found.len(), 1);
        let row = &found[0];
        assert_eq!(row.title, "Possible CHIP finding in IDH2");
        assert!(row.text.contains("sampled DNA"));
        assert!(!row.text.contains("blood cells"));
        assert!(
            row.text.contains(
                "In population studies CHIP also went with a higher risk of coronary heart disease"
            ) && row.text.contains("This screen does not measure that risk."),
            "{}",
            row.text
        );
        assert!(
            evidence_of(row)
                .iter()
                .any(|line| line
                    .contains("9 of 30 reads also fit an inherited heterozygous variant"))
        );
    }

    /// The card and the finding of a CHIP call both say that the
    /// contamination estimate did not run, or that the run does not record
    /// it. Controls: a run with every filter says nothing, and a value of
    /// the wrong kind does not hide the call.
    #[test]
    fn live_chip_names_the_missing_contamination_estimate() {
        let with = |filters: &str| {
            parse(&format!(
                r#""chip":{{"state":"ok","data":{{{filters}"calls":[
                  {{"gene":"DNMT3A","protein_change":"R882H","vaf":"0.050","alt_reads":"4","depth":"80",
                   "status":"chip","note":"possible clonal haematopoiesis (not a diagnosis): hotspot R882"}}
                ],"genes":[],"other":0,"median_depth":30,"median_limit":0.14,"not_covered":[]}}}}"#
            ))
        };
        let shown = |summary: &Summary| {
            let found = findings_of(summary);
            assert_eq!(found.len(), 1);
            assert_eq!(found[0].title, "Possible CHIP finding in DNMT3A");
            (
                card("chip", summary).unwrap().lines.join("\n"),
                evidence_of(&found[0]).join("\n"),
            )
        };
        let caveat = "the contamination estimate (another person's DNA in the sample can pass as a small clone)";
        for (filters, want) in [
            (r#""filters":"gnomad,pon","#, caveat),
            (r#""filters":"none","#, caveat),
            ("", "This run does not record whether Mutect2 had"),
        ] {
            let (lines, evidence) = shown(&with(filters));
            assert!(lines.contains(want), "{filters}: {lines}");
            assert!(evidence.contains(want), "{filters}: {evidence}");
        }
        let (lines, evidence) = shown(&with(r#""filters":"gnomad,pon,contamination","#));
        assert!(!lines.contains("another person's DNA"), "{lines}");
        assert!(!evidence.contains("Mutect2 filters"), "{evidence}");
        let found = findings_of(&with(r#""filters":7,"#));
        assert_eq!(found[0].title, "Possible CHIP finding in DNMT3A");
    }

    /// The sentence on where a CHIP call comes from follows og chip
    /// report's germline-fit test, as its note records it.
    #[test]
    fn possible_chip_origin_sentence_follows_the_germline_fit() {
        let call = |alt: &str, depth: &str, note: &str| {
            parse(&format!(
                r#""chip":{{"state":"ok","data":{{"calls":[
                  {{"gene":"DNMT3A","protein_change":"R882H","vaf":"0.050","alt_reads":"{alt}","depth":"{depth}",
                   "note":"{note}"}}
                ]}}}}"#
            ))
        };
        let low = findings_of(&call(
            "4",
            "80",
            "possible clonal haematopoiesis (not a diagnosis): hotspot R882",
        ));
        assert!(
            low[0]
                .text
                .contains("fraction alone cannot establish origin"),
            "{}",
            low[0].text
        );
        assert!(!low[0].text.contains("similar read counts"));
        assert!(
            low[0]
                .text
                .contains("A CHIP diagnosis requires clinical assessment.")
        );
        let fits = findings_of(&call(
            "13",
            "40",
            "possible clonal haematopoiesis (not a diagnosis): hotspot R882; 13 of 40 reads also fit an inherited heterozygous variant",
        ));
        assert!(fits[0].text.contains("also fit an inherited variant"));
        assert!(!fits[0].text.contains("tells them apart"));
        assert!(
            fits[0]
                .text
                .contains("A parent without the variant does not settle")
        );
        assert!(!fits[0].text.contains("more likely acquired"));
        // A note from before the fit test says nothing either way.
        let old = findings_of(&call("4", "80", "hotspot R882"));
        assert!(old[0].text.contains("similar read counts"));
        assert!(!old[0].text.contains("more likely acquired"));
        // No depth: og chip report could not run the fit test, so the
        // missing sentence rules nothing out.
        let no_depth = findings_of(&call(
            "4",
            "",
            "possible clonal haematopoiesis (not a diagnosis): hotspot R882",
        ));
        assert!(
            no_depth[0].text.contains("similar read counts"),
            "{}",
            no_depth[0].text
        );
        assert!(!no_depth[0].text.contains("more likely acquired"));
    }

    #[test]
    fn a_mosaic_finding_can_be_constitutional() {
        let summary = parse(
            r#""mosaic":{"state":"ok","data":{"calls":[
              {"chrom":"chr20","start":"60000","end":"20000000","length_mb":"19.94",
               "type":"CN-LOH","cell_fraction":"0.150"}
            ]}}"#,
        );
        let found = findings_of(&summary);
        assert_eq!(found.len(), 1);
        let row = &found[0];
        assert_eq!(row.title, "A CN-LOH on chr20 in some blood cells");
        assert!(
            row.text
                .contains("an acquired blood clone or a constitutional mosaic event"),
            "{}",
            row.text
        );
        assert!(
            row.text.contains("one blood sample cannot tell which"),
            "{}",
            row.text
        );
    }

    /// The live card and finding say "no frequency data", tell the
    /// aggregate AF from the same-size record, and count those records; a
    /// row from before the evidence columns reads as before.
    #[test]
    fn live_sv_shows_unknown_frequency_and_the_per_record_evidence() {
        let summary = parse(
            r#""annotsv": {"state": "ok", "data": {"count": 2, "consensus": null, "rows": [
                {"type": "DEL", "sv": "chr1:1000-5000", "gt": "0/1", "length": "-4000", "acmg_class": "4",
                 "genes": ["G1"], "caller": "manta", "support": 1, "support_callers": ["manta"],
                 "exon_edge": "no", "population_af": null, "population_source": "no frequency data",
                 "common": false, "benign_match": "none", "clinical_common": "no"},
                {"type": "DEL", "sv": "chr3:1000-9000", "gt": "0/1", "length": "-8000", "acmg_class": "5",
                 "genes": ["G3"], "caller": "manta", "support": 1, "support_callers": ["manta"],
                 "exon_edge": "no", "population_af": 0.05, "population_source": "gnomAD-SV_v4.1",
                 "common": true, "benign_match": "same", "clinical_common": "yes"}]}}"#,
        );
        let shown = card("structural-variants", &summary).unwrap();
        let table = shown.table.unwrap();
        let rows = val(&table, "rows");
        let checks = |i: usize| match rows {
            Value::Array(r) => text(&list(&r[i]).last().cloned().unwrap_or(Value::Null)),
            _ => String::new(),
        };
        assert_eq!(
            checks(0),
            "benign-set AF: no frequency data (unknown, not the same as rare); benign records: \
             none listed, same-size record at 1% or more: no"
        );
        assert_eq!(
            checks(1),
            "benign-set AF 0.05 (gnomAD-SV_v4.1; the highest AF of the benign records listed, \
             larger SVs around it included), common; benign records: one of about the same size, \
             same-size record at 1% or more: yes"
        );
        assert!(
            shown.facts.contains(&strings([
                "Calls with a confirmed same-size benign record at 1% or more",
                "1"
            ])),
            "{:?}",
            shown.facts
        );
        assert_eq!(
            shown.lines,
            [annotsv::BENIGN_EVIDENCE_NOTE, annotsv::SV_GENOTYPE_NOTE]
        );

        let found = findings_of(&summary);
        let evidence = |i: usize| {
            found[i]
                .evidence
                .iter()
                .map(|e| list(e).iter().map(text).collect::<Vec<_>>().join(": "))
                .collect::<Vec<_>>()
        };
        assert!(
            evidence(0).contains(
                &"Benign-set AF: no frequency data (unknown, not the same as rare)".into()
            ),
            "{:?}",
            evidence(0)
        );
        assert!(
            evidence(1).contains(&"Same-size benign record at 1% or more: yes".into()),
            "{:?}",
            evidence(1)
        );

        // Control: a row from before step 05 wrote the evidence.
        let old = parse(
            r#""annotsv": {"state": "ok", "data": {"count": 1, "consensus": null, "rows": [
                {"type": "DEL", "sv": "chr1:1000-5000", "acmg_class": "4", "genes": ["G1"],
                 "caller": "manta", "support": 1, "exon_edge": "no", "population_af": null,
                 "population_source": ""}]}}"#,
        );
        let shown = card("structural-variants", &old).unwrap();
        assert!(shown.lines.is_empty(), "{:?}", shown.lines);
        assert_eq!(shown.facts.len(), 5, "{:?}", shown.facts);
        let found = findings_of(&old);
        assert!(
            !found[0]
                .evidence
                .iter()
                .any(|e| text(&list(e)[0]).starts_with("Benign-set")),
            "{:?}",
            found[0].evidence
        );
    }

    #[test]
    fn a_small_call_reports_the_depth_limit_on_the_card_and_finding() {
        let summary = parse(
            r#""annotsv": {"state": "ok", "data": {"count": 1, "consensus": null, "rows": [
                {"type": "DEL", "sv": "chr1:1000-1300", "acmg_class": "4", "genes": ["G1"],
                 "caller": "manta", "support": 1, "exon_edge": "no", "population_af": null,
                 "population_source": "", "rule":"duphold_small", "rule_detail":"Depth uncalibrated up to 300 bp"}]}}"#,
        );
        let shown = card("structural-variants", &summary).unwrap();
        assert!(text(shown.table.as_ref().unwrap()).contains("Depth uncalibrated"));
        assert!(
            findings_of(&summary)[0]
                .text
                .contains("cannot confirm this call")
        );
    }

    /// The evidence of a finding as "label: value" lines.
    fn evidence_of(f: &Finding) -> Vec<String> {
        f.evidence
            .iter()
            .map(|e| list(e).iter().map(text).collect::<Vec<_>>().join(": "))
            .collect()
    }

    /// MoChA's Undetermined type is not a noun: the finding says the
    /// change is of unknown type and that MoChA could not tell a gain, a
    /// loss or CN-LOH apart. Control: a loss keeps its word. The calls are
    /// invented.
    #[test]
    fn an_undetermined_mosaic_change_says_its_type_is_unknown() {
        let summary = parse(
            r#""mosaic": {"state": "ok", "data": {"calls": [
                {"type": "undetermined", "chrom": "chr7", "start": 1000000, "end": 13300000,
                 "length_mb": "12.3", "cell_fraction": "0.05"},
                {"type": "loss", "chrom": "chr13", "start": 1000000, "end": 3000000,
                 "length_mb": "2.0", "cell_fraction": "0.12"}]}}"#,
        );
        let found = findings_of(&summary);
        let mca: Vec<_> = found
            .iter()
            .filter(|f| f.title.contains("blood cells"))
            .collect();
        assert_eq!(mca.len(), 2, "{}", found.len());
        assert_eq!(
            mca[0].title,
            "A mosaic change of unknown type on chr7 in some blood cells"
        );
        assert!(!mca[0].text.contains("a undetermined"), "{}", mca[0].text);
        assert!(
            mca[0]
                .text
                .contains("could not tell whether it is a gain, a loss or a copy-neutral loss of heterozygosity"),
            "{}",
            mca[0].text
        );
        assert!(mca[0].text.contains("12.3 Mb"), "{}", mca[0].text);
        assert_eq!(mca[1].title, "A loss on chr13 in some blood cells");
    }

    /// Class 4 or 5 sets no minimum size, so a 120-base class 5 deletion
    /// in one gene is not titled "Large": the title gives its size. A row
    /// with no length keeps a title without one. The rows are invented.
    #[test]
    fn a_class_five_sv_title_gives_its_size_not_large() {
        let summary = parse(
            r#""annotsv": {"state": "ok", "data": {"count": 2, "consensus": true, "rows": [
                {"type": "DEL", "sv": "chr1:1000-1120", "acmg_class": "5", "length": -120,
                 "genes": ["G1"], "caller": "manta", "support": 2,
                 "support_callers": ["manta", "delly"], "gt": "0/1"},
                {"type": "DUP", "sv": "chr2:1000-5000", "acmg_class": "4",
                 "genes": [], "caller": "manta", "support": 2,
                 "support_callers": ["manta", "delly"], "gt": "0/1"}]}}"#,
        );
        let found = findings_of(&summary);
        assert_eq!(found[0].title, "DEL over G1 (120 bp)");
        assert!(!found[0].text.contains("arge"), "{}", found[0].text);
        assert!(found[0].text.contains("120 bases"), "{}", found[0].text);
        assert_eq!(found[1].title, "DUP over no gene");
    }

    #[test]
    fn cnvpytor_class_five_with_unresolved_genotype_stays_review() {
        let summary = parse(
            r#""annotsv": {"state": "ok", "data": {"count": 2, "consensus": null, "rows": [
                {"type": "DEL", "sv": "chr1:1000-5000", "acmg_class": "5",
                 "genes": ["G1"], "caller": "cnvpytor", "support": 1, "gt": "./."},
                {"type": "DEL", "sv": "chr1:6000-10000", "acmg_class": "5",
                 "genes": ["G1"], "caller": "cnvpytor", "support": 2,
                 "support_callers": ["cnvpytor", "manta"], "gt": "0/1"}]}}"#,
        );
        let found = findings_of(&summary);
        assert_eq!(found[0].level, Level::Review);
        assert!(
            evidence_of(&found[0])
                .iter()
                .any(|e| e.contains("unresolved (read-depth evidence)"))
        );
        assert_eq!(found[1].level, Level::Act);
    }

    #[test]
    fn a_class_five_sv_without_two_callers_is_a_possible_change_to_confirm() {
        let summary = parse(
            r#""annotsv": {"state": "ok", "data": {"count": 3, "consensus": true, "rows": [
                {"type": "DEL", "sv": "chr1:1000-5000", "acmg_class": "5", "length": -4000,
                 "genes": ["G1"], "caller": "manta", "support": null, "gt": "0/1"},
                {"type": "DEL", "sv": "chr1:6000-10000", "acmg_class": "5", "length": -4000,
                 "genes": ["G1"], "caller": "manta", "support": 1, "gt": "0/1"},
                {"type": "DEL", "sv": "chr1:20000-24000", "acmg_class": "5", "length": -4000,
                 "genes": ["G1"], "caller": "manta", "support": 2,
                 "support_callers": ["manta", "delly"], "gt": "0/1"}]}}"#,
        );
        let found = findings_of(&summary);
        for (f, support) in found[..2]
            .iter()
            .zip(["not known", "single caller (manta)"])
        {
            assert_eq!(f.level, Level::Review, "{support}");
            assert!(f.title.starts_with("Possible DEL over G1"), "{}", f.title);
            assert!(
                f.text.contains(&format!("Caller support: {support}")),
                "{}",
                f.text
            );
            assert!(f.text.contains("needs confirmation"), "{}", f.text);
            assert!(f.closes_with_act(), "{support}: stays closed with act");
        }
        assert_eq!(found[2].level, Level::Act);
        assert!(
            found[2].title.starts_with("DEL over G1"),
            "{}",
            found[2].title
        );
    }

    /// Rows of a table that may be from an earlier run: each finding says it
    /// and none is a result to act on, while a class 5 one stays closed with
    /// the act results. Control: the same rows without the note.
    #[test]
    fn an_sv_finding_of_a_table_in_doubt_says_so_and_is_not_an_act_result() {
        let found_in = |older: &str, note: &str| {
            findings_of(&parse(&format!(
                r#""annotsv": {{"state": "ok", {older} "data": {{"count": 2, "consensus": true, "rows": [
                {{"type": "DEL", "sv": "chr1:1000-5000", "acmg_class": "5", "length": -4000,
                 "genes": ["G1"], "caller": "manta", "support": 2,
                 "support_callers": ["manta", "delly"], "gt": "0/1"}},
                {{"type": "DEL", "sv": "chr1:6000-10000", "acmg_class": "4", "length": -4000,
                 "genes": ["G1"], "caller": "manta", "support": 1, "gt": "0/1"}}]{note}}}}}"#
            )))
        };
        let found = |note: &str| found_in("", note);
        let note = "AnnotSV's table is older than its input, so the class 4-5 table may be \
                    from an earlier run";
        let doubted = found(&format!(r#", "table_note": "{note}""#));
        assert_eq!(doubted.len(), 2);
        for f in &doubted {
            assert_eq!(f.level, Level::Review);
            assert!(f.text.ends_with(&format!(" {note}.")), "{}", f.text);
        }
        assert!(doubted[0].closes_with_act() && !doubted[1].closes_with_act());
        let plain = found("");
        assert_eq!(plain[0].level, Level::Act);
        // The table is new, and the second caller is from an old file.
        let old = found_in(
            r#""note": "In part from an earlier run: F (D), step 22 was failed", "older_files": [{"file": "F"}],"#,
            "",
        );
        assert_eq!(old[0].level, Level::Review);
        assert!(old[0].closes_with_act());
        assert!(plain.iter().all(|f| !f.text.contains("earlier run")));
    }

    /// A legacy row (no per-record evidence, no "no frequency data" marker)
    /// with a numeric AF gains no new evidence line: its finding reads as
    /// before step 05 wrote the columns.
    #[test]
    fn live_sv_legacy_numeric_af_adds_no_evidence_line() {
        let old = parse(
            r#""annotsv": {"state": "ok", "data": {"count": 1, "consensus": null, "rows": [
                {"type": "DEL", "sv": "chr2:2000-2500", "acmg_class": "4", "genes": ["G1"],
                 "caller": "manta", "support": 1, "exon_edge": "no", "population_af": 0.05,
                 "population_source": "gnomAD-SV_v4.1", "common": true}]}}"#,
        );
        let found = findings_of(&old);
        let evidence = evidence_of(&found[0]);
        assert!(
            !evidence
                .iter()
                .any(|e| e.starts_with("Benign") || e.starts_with("Same-size")),
            "{evidence:?}"
        );
    }

    /// The card's Genotype column and each finding's genotype are the SV
    /// caller's call: both carry the reports' genotype caveat. A row with no
    /// genotype, and a read-depth call with none, get no caveat.
    #[test]
    fn live_sv_genotype_carries_the_reports_caveat() {
        let row = |sv: &str, gt: &str, caller: &str| {
            format!(
                r#"{{"type": "DEL", "sv": "{sv}", {gt}"length": "-4000", "acmg_class": "5",
                    "genes": ["G1"], "caller": "{caller}", "support": 1, "support_callers": ["{caller}"],
                    "exon_edge": "no", "population_af": null, "population_source": "no frequency data",
                    "common": false, "benign_match": "none", "clinical_common": "no"}}"#
            )
        };
        let of = |rows: &[String]| {
            parse(&format!(
                r#""annotsv": {{"state": "ok", "data": {{"count": {}, "consensus": null, "rows": [{}]}}}}"#,
                rows.len(),
                rows.join(", ")
            ))
        };
        let caveat =
            |e: &[String]| e.contains(&format!("Genotype caveat: {}", annotsv::SV_GENOTYPE_NOTE));
        let called = of(&[row("chr1:1000-5000", r#""gt": "0/1", "#, "manta")]);
        let shown = card("structural-variants", &called).unwrap();
        assert!(
            shown.lines.contains(&annotsv::SV_GENOTYPE_NOTE.to_owned()),
            "{:?}",
            shown.lines
        );
        assert!(caveat(&evidence_of(&findings_of(&called)[0])));
        // Control: no genotype key (a summary from before step 05 wrote it).
        let old = of(&[row("chr1:1000-5000", "", "manta")]);
        assert!(
            !card("structural-variants", &old)
                .unwrap()
                .lines
                .contains(&annotsv::SV_GENOTYPE_NOTE.to_owned())
        );
        assert!(!caveat(&evidence_of(&findings_of(&old)[0])));
        // A read-depth call with no genotype: "unresolved", no caveat.
        let depth = of(&[row("chr1:1000-5000", r#""gt": "./.", "#, "cnvpytor")]);
        assert!(!caveat(&evidence_of(&findings_of(&depth)[0])));
    }

    /// A finding names step 05's Benign_match in words, as the card does:
    /// "only larger SVs around it" is what tells a contained match with no
    /// same-size common record from a same-size one.
    #[test]
    fn live_sv_finding_names_the_benign_match() {
        let summary = parse(
            r#""annotsv": {"state": "ok", "data": {"count": 1, "consensus": null, "rows": [
                {"type": "DEL", "sv": "chr2:2000-2500", "gt": "0/1", "length": "-500", "acmg_class": "4",
                 "genes": ["G1"], "caller": "manta", "support": 1, "support_callers": ["manta"],
                 "exon_edge": "no", "population_af": 0.05, "population_source": "gnomAD-SV_v4.1",
                 "common": true, "benign_match": "contained", "clinical_common": "no"}]}}"#,
        );
        let evidence = evidence_of(&findings_of(&summary)[0]);
        assert!(
            evidence.contains(&"Benign records: only larger SVs around it".into()),
            "{evidence:?}"
        );
        assert!(
            evidence.contains(&"Same-size benign record at 1% or more: no".into()),
            "{evidence:?}"
        );
    }

    /// The card counts confirmed same-size matches and says how many the
    /// evidence could not assess, so every row unknown never reads as a bare
    /// 0; its caveat names no count the card does not show.
    #[test]
    fn live_sv_same_size_count_says_confirmed_and_not_assessed() {
        let row = |sv: &str| {
            format!(
                r#"{{"type": "DEL", "sv": "{sv}", "acmg_class": "4", "genes": ["G1"],
                    "caller": "manta", "support": 1, "exon_edge": "no", "population_af": 0.05,
                    "population_source": "gnomAD-SV_v4.1", "common": true,
                    "benign_match": "same", "clinical_common": "unknown"}}"#
            )
        };
        let summary = parse(&format!(
            r#""annotsv": {{"state": "ok", "data": {{"count": 2, "consensus": null, "rows": [{}, {}]}}}}"#,
            row("chr1:1000-5000"),
            row("chr3:1000-9000")
        ));
        let shown = card("structural-variants", &summary).unwrap();
        assert!(
            shown.facts.contains(&strings([
                "Calls with a confirmed same-size benign record at 1% or more",
                "0, not assessed: 2"
            ])),
            "{:?}",
            shown.facts
        );
        assert_eq!(shown.lines.len(), 1, "{:?}", shown.lines);
        assert!(
            !shown.lines[0].contains("common count"),
            "{:?}",
            shown.lines
        );
    }

    /// The MoChA floor is a reporting cut-off, not a detection limit: the
    /// card names it so and says that events above it can be missed.
    #[test]
    fn live_mocha_floor_is_a_reporting_floor_not_a_detection_limit() {
        let summary = parse(
            r#""mosaic": {"state": "ok", "data": {"status": "assessed", "calls": [],
                "calls_reported": 0, "calls_mocha": 3, "floor": "0.05", "floor_read": "0.021",
                "floor_min": "0.05", "depth": "30", "het_sites": "2900000",
                "chromosomes": "chr1-chr22"}}"#,
        );
        let shown = card("mosaic-mca", &summary).unwrap();
        let labels: Vec<String> = shown
            .facts
            .iter()
            .map(|f| text(&list(f)[0]).to_owned())
            .collect();
        assert!(!labels.iter().any(|l| l.contains("can see")), "{labels:?}");
        assert!(
            shown.facts.contains(&strings([
                "Reporting floor (cell fraction)",
                "0.05: nothing below it is reported, and an event above it can still be missed \
                 (the read-sampling part is for a 10 Mb gain or loss of one copy)"
            ])),
            "{:?}",
            shown.facts
        );
    }

    /// The CHIP card's median limit is the VAF at which 3 reads carry the
    /// change 8 times in 10, not the caller's sensitivity: the card does not
    /// call it a detection limit.
    #[test]
    fn live_chip_limit_is_a_read_support_threshold() {
        let summary = parse(
            r#""chip": {"state": "ok", "data": {"calls": [], "median_depth": 30,
                "median_limit": 0.14, "not_covered": []}}"#,
        );
        let shown = card("chip", &summary).unwrap();
        let labels: Vec<String> = shown.facts.iter().map(|f| text(&list(f)[0])).collect();
        assert!(
            labels
                .iter()
                .any(|l| l == "Typical read-support threshold (VAF)"),
            "{labels:?}"
        );
        assert!(
            !labels.iter().any(|l| l.contains("detection limit")),
            "{labels:?}"
        );
    }

    /// The MEI table names the call MEGAnE flagged, beside its status, and
    /// shows a site with too few reads as not assessed, including older summaries.
    #[test]
    fn live_mei_names_the_filtered_call_and_the_site_not_assessed() {
        let summary = parse(
            r#""mei": {"state": "ok", "data": {"calls": 1, "by_element": {"SVA": 1}, "sites": [
                {"gene": "FKTN", "element": "SVA", "condition": "FCMD", "inheritance": "AR",
                 "status": "call filtered out (LC)", "mean_depth": "30.0",
                 "call": "chr9:105639660 SVA_F 1 copy LC"},
                {"gene": "TAF1", "element": "SVA", "condition": "XDP", "inheritance": "XL",
                 "status": "not callable", "mean_depth": "4.0", "call": "."}]}}"#,
        );
        let shown = card("mei", &summary).unwrap();
        let table = shown.table.unwrap();
        assert_eq!(text(list(val(&table, "columns")).last().unwrap()), "Call");
        let Value::Array(rows) = val(&table, "rows") else {
            panic!("{table:?}")
        };
        let row = |i: usize| list(&rows[i]).iter().map(text).collect::<Vec<_>>();
        assert_eq!(
            row(0)[4..],
            [
                "call filtered out (LC)",
                "30.0",
                "chr9:105639660 SVA_F 1 copy LC"
            ]
        );
        assert_eq!(row(1)[4], "not assessed");
        assert!(shown.attention);
    }

    /// Red first: a one-copy call at a recessive or X-linked site sat beside
    /// the disease name with nothing to say one copy is a carrier state.
    #[test]
    fn red_first_live_mei_reads_one_copy_as_a_carrier_state() {
        let summary = parse(
            r#""mei": {"state": "ok", "data": {"calls": 2, "by_element": {"SVA": 2}, "sites": [
                {"gene": "FKTN", "element": "SVA", "condition": "FCMD", "inheritance": "autosomal recessive",
                 "status": "nearby call (unconfirmed)", "mean_depth": "30.0",
                 "call": "chr9:105639660–. SVA_F 1 copy PASS"},
                {"gene": "TAF1", "element": "SVA", "condition": "XDP", "inheritance": "X-linked",
                 "status": "nearby call (unconfirmed)", "mean_depth": "30.0",
                 "call": "chrX:71440500–. SVA_E 1 copy PASS"}]}}"#,
        );
        let table = card("mei", &summary).unwrap().table.unwrap();
        let columns = list(val(&table, "columns"))
            .iter()
            .map(text)
            .collect::<Vec<_>>();
        let Value::Array(rows) = val(&table, "rows") else {
            panic!("{table:?}")
        };
        let reading = |i: usize| {
            let row = list(&rows[i]).iter().map(text).collect::<Vec<_>>();
            let at = columns.iter().position(|c| c == "Reading");
            at.map(|at| row[at].clone()).unwrap_or_default()
        };
        assert!(
            reading(0).starts_with("One copy: a carrier state if confirmed, unless"),
            "{columns:?}"
        );
        assert!(
            reading(1).contains("in a woman, a carrier state"),
            "{columns:?}"
        );
    }

    /// The range of reduced penetrance `og summary collect` puts on an HTT
    /// locus with a sized count of 36 to 39.
    const PEN: &str = r#", "penetrance": "36-39", "penetrance_label": "reduced penetrance (may or may not cause Huntington disease; full penetrance from 40)", "penetrance_citation": "GeneReviews""#;

    /// The invented counts of a mixed HTT pair: one allele in the range of
    /// reduced penetrance, the other above it, a full mutation.
    const MIXED: &str = "38/42";

    /// Invented controls: one count of reduced penetrance; one full
    /// mutation (of 42, and of 40, the first count of full penetrance).
    const REDUCED: &str = "17/38";
    const FULL: &str = "17/42";
    const FULL_40: &str = "17/40";

    /// A summary whose only expansions locus is HTT with `counts` (sized,
    /// flagged by Stranger as a full mutation) and `extra` keys.
    fn htt(counts: &str, extra: &str) -> Summary {
        let ci = counts
            .split('/')
            .map(|c| format!("{c}-{c}"))
            .collect::<Vec<_>>()
            .join("/");
        parse(&format!(
            r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                "loci": [{{"locus": "HTT", "repeat_count": "{counts}", "status": "full_mutation",
                "normal_max": "26", "pathologic_min": "36", "ci": "{ci}", "sizing": "sized",
                "allele_sizing": "sized/sized", "zone": ""{extra}}}], "unsized": [],
                "intermediate": []}}}}"#
        ))
    }

    /// An HTT count of reduced penetrance says so in the table, the gauge
    /// and the finding; a count of 40 reads as before.
    #[test]
    fn live_htt_of_reduced_penetrance_says_so() {
        let summary = htt(REDUCED, PEN);
        let shown = card("expansions", &summary).unwrap();
        let table = shown.table.unwrap();
        let Value::Array(rows) = val(&table, "rows") else {
            panic!("{table:?}")
        };
        assert_eq!(
            text(&list(&rows[0])[2]),
            "\"full_mutation\"; 38 repeats in 36-39: reduced penetrance (may or may not cause \
             Huntington disease; full penetrance from 40)"
        );
        let widget = shown.extra.get("widget").unwrap();
        assert_eq!(
            text(val(&list(val(widget, "loci"))[0], "penetrance")),
            "36-39"
        );
        let found = findings_of(&summary);
        assert_eq!(found[0].title, "HTT repeat in a reduced-penetrance range");
        assert!(
            found[0]
                .text
                .contains("but 38 repeats in 36-39: reduced penetrance"),
            "{}",
            found[0].text
        );

        let summary = htt(FULL_40, "");
        let shown = card("expansions", &summary).unwrap();
        let widget = shown.extra.get("widget").unwrap();
        assert!(get(&list(val(widget, "loci"))[0], "penetrance").is_none());
        let found = findings_of(&summary);
        assert_eq!(found[0].title, "HTT repeat in the full-mutation range");
    }

    /// chrX repeats held for a contradicted sex: the card asks for attention
    /// and gives the reason, so it never sits with the cards that found
    /// nothing. A usual count makes no finding; an expanded one stays one to
    /// review, never to act on.
    #[test]
    fn chrx_repeats_under_a_contradicted_sex_need_attention_on_the_live_card() {
        let of = |status: &str, clinical: &str, hold: &str| {
            parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                "loci": [{{"locus": "FMR1", "repeat_count": "250", "status": "{status}",
                    "normal_max": "", "pathologic_min": "", "ci": "250-250", "sizing": "sized",
                    "allele_sizing": "sized", "zone": "", "clinical_status": "{clinical}",
                    "clinical_note": "Held note.", "clinical_citation": ""}}],
                "unsized": [], "intermediate": []{hold}}}}}"#
            ))
        };
        let hold = r#", "chrx_not_assessed": "Not assessed: the reason.""#;
        let held = of("", "not_graded", hold);
        let shown = card("expansions", &held).unwrap();
        assert!(shown.attention);
        assert!(
            shown
                .lines
                .iter()
                .any(|l| l == "X chromosome repeats. Not assessed: the reason."),
            "{:?}",
            shown.lines
        );
        // Control: without the hold this card has nothing to look at.
        let plain = card("expansions", &of("", "not_graded", "")).unwrap();
        assert!(
            !plain.attention && plain.lines.is_empty(),
            "{:?}",
            plain.lines
        );
        let found = |s: &Summary| {
            let mut found = Vec::new();
            findings(s, true, &mut found);
            found
        };
        assert!(found(&held).is_empty());
        let expanded = found(&of("full_mutation", "uncertain", hold));
        assert_eq!(expanded.len(), 1);
        assert_eq!(expanded[0].level, Level::Review);
    }

    /// Loci whose expansion short reads can miss: the card gives the reason
    /// and the row does not read as normal. It is a limit of every run, so it
    /// makes no finding and asks for no attention by itself.
    #[test]
    fn the_live_card_says_where_short_reads_can_miss_a_repeat() {
        let (usual, ci) = ("3/3", "3-3/3-3");
        let of = |why: &str| {
            parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                "loci": [{{"locus": "CSTB", "repeat_count": "{usual}", "status": "",
                    "normal_max": "", "pathologic_min": "", "ci": "{ci}", "sizing": "sized",
                    "allele_sizing": "sized/sized", "zone": "", "clinical_status": "not_graded",
                    "clinical_note": "Held note.", "clinical_citation": ""}}],
                "unsized": [], "intermediate": []{why}}}}}"#
            ))
        };
        let held = of(r#", "short_read_not_assessed": "Not assessed at CSTB: the reason.""#);
        let shown = card("expansions", &held).unwrap();
        assert_eq!(shown.lines, ["Not assessed at CSTB: the reason."]);
        assert!(!shown.attention);
        let table = shown.table.unwrap();
        let Value::Array(rows) = val(&table, "rows") else {
            panic!("{table:?}")
        };
        let status = text(&list(&rows[0])[2]);
        assert!(
            status.contains("Held note.") && !status.contains("normal"),
            "{status}"
        );
        let mut found = Vec::new();
        findings(&held, true, &mut found);
        assert!(found.is_empty());
        assert!(card("expansions", &of("")).unwrap().lines.is_empty());
    }

    #[test]
    fn a_shared_repeat_interval_supports_each_sized_allele() {
        let count = 400;
        let summary = parse(&format!(
            r#""expansions":{{"state":"ok","data":{{"loci":[
              {{"locus":"FXN","repeat_count":"{count}/{count}","ci":"{count}-{count}",
               "allele_sizing":"sized/sized","pathologic_min":"66"}}
            ]}}}}"#
        ));
        let loci = array(summary.section("expansions").data, "loci").unwrap();
        assert_eq!(supported_expansions(&loci[0]), 2);
    }

    #[test]
    fn saved_repeat_cbl_needs_a_refresh() {
        let summary = parse(
            r#""expansions":{"state":"ok","data":{"loci":[
                {"locus":"CBL","repeat_count":"20/120","status":"full_mutation",
                 "sizing":"sized","allele_sizing":"sized/sized"}
            ]}}"#,
        );
        let found = findings_of(&summary);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].level, Level::Review);
        assert!(found[0].text.contains("FRA11B"));
        assert!(found[0].text.contains("Refresh"));
        assert!(!found[0].text.contains("See a clinical geneticist"));
    }

    /// The CBL repeat is the FRA11B fragile site: the summary grades a
    /// full-mutation count "review" with its note, never an action.
    #[test]
    fn live_cbl_fragile_site_is_reviewed_not_acted_on() {
        let cbl = |extra: &str| {
            parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                    "loci": [{{"locus": "CBL", "repeat_count": "20/120", "status": "full_mutation",
                    "normal_max": "79", "pathologic_min": "101", "ci": "20-20/120-120",
                    "sizing": "sized", "allele_sizing": "sized/sized", "zone": ""{extra}}}],
                    "unsized": [], "intermediate": [], "withheld_by_source": true}}}}"#
            ))
        };
        let graded = cbl(
            r#", "clinical_status": "review", "clinical_note": "The CBL CGG repeat is the FRA11B fragile site. An expansion does not cause Jacobsen syndrome in the person who carries it.", "clinical_citation": "https://pubmed.ncbi.nlm.nih.gov/7603564/""#,
        );
        let found = findings_of(&graded);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].level, Level::Review);
        assert!(found[0].text.contains("FRA11B"));
        assert!(!found[0].text.contains("See a clinical geneticist"));
        assert!(!found[0].title.contains("full-mutation"));
    }

    #[test]
    fn normal_repeat_clinical_status_does_not_raise_attention() {
        let count = 30;
        for (clinical, expected) in [("normal", false), ("review", true)] {
            let summary = parse(&format!(
                r#""expansions": {{"state":"ok","data":{{"records":1,"stranger":true,
                    "loci":[{{"locus":"FMR1","repeat_count":"{count}/{count}","status":"normal",
                    "normal_max":"44","pathologic_min":"201","ci":"30-30/30-30",
                    "sizing":"sized","allele_sizing":"sized/sized","zone":"",
                    "clinical_status":"{clinical}","clinical_note":"Synthetic note"}}],
                    "unsized":[],"intermediate":[]}}}}"#
            ));
            assert_eq!(card("expansions", &summary).unwrap().attention, expected);
        }
    }

    /// A locus STRchive rates only Limited stays a review finding: the
    /// summary grades its full mutation uncertain, with the note.
    #[test]
    fn live_weak_strchive_link_is_reviewed_not_acted_on() {
        let repeat = |locus: &str, extra: &str| {
            parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                    "loci": [{{"locus": "{locus}", "repeat_count": "12/25", "status": "full_mutation",
                    "normal_max": "15", "pathologic_min": "25", "ci": "12-12/25-25",
                    "sizing": "sized", "allele_sizing": "sized/sized", "zone": ""{extra}}}],
                    "unsized": [], "intermediate": [], "withheld_by_source": true}}}}"#
            ))
        };
        let weak = repeat(
            "TBX1",
            r#", "clinical_status": "uncertain", "clinical_note": "STRchive rates the evidence for this repeat-disease link as Limited: few reports support it. A count in this range is not an established diagnosis.", "clinical_citation": "https://strchive.org/critria/""#,
        );
        let found = findings_of(&weak);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].level, Level::Review);
        assert!(found[0].text.contains("as Limited"));
        assert!(!found[0].text.contains("See a clinical geneticist"));
        // Control: the same grade with no clinical note is an action.
        let plain = findings_of(&repeat("HTT", ""));
        assert_eq!(plain[0].level, Level::Act);
    }

    /// A full-mutation flag on a call ExpansionHunter did not pass goes to
    /// review with the filter, the raw grade and confirmation advice; the
    /// same call passed stays an action.
    #[test]
    fn a_filtered_expansion_flag_goes_to_review() {
        let locus = |filter: &str| {
            parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                    "loci": [{{"locus": "DMPK", "repeat_count": "5/80", "status": "normal,full_mutation",
                    "normal_max": "34", "pathologic_min": "50", "ci": "5-5/78-82",
                    "sizing": "{sizing}", "allele_sizing": "{sizing}/{sizing}", "zone": ""{filter}}}],
                    "unsized": [], "intermediate": []}}}}"#,
                sizing = if filter.is_empty() {
                    "sized"
                } else {
                    "low_confidence"
                },
            ))
        };
        let passed = findings_of(&locus(""));
        assert_eq!(passed.len(), 1);
        assert_eq!(passed[0].level, Level::Act);
        assert_eq!(passed[0].title, "DMPK repeat in the full-mutation range");

        let summary = locus(r#", "filter": "LowDepth""#);
        let filtered = findings_of(&summary);
        assert_eq!(filtered.len(), 1);
        assert_eq!(filtered[0].level, Level::Review);
        // Review clinically, but as private as the act result it would be.
        assert!(passed[0].closes_with_act());
        assert!(filtered[0].closes_with_act());
        assert_eq!(
            filtered[0].title,
            "DMPK repeat flag from a call that did not pass its filter"
        );
        assert!(
            filtered[0]
                .text
                .contains("ExpansionHunter did not pass this call (LowDepth")
                && filtered[0]
                    .text
                    .contains("Confirm it with a clinical repeat test"),
            "{}",
            filtered[0].text
        );
        let evidence = Value::Array(filtered[0].evidence.clone());
        let evidence = cell(&evidence);
        assert!(evidence.contains("LowDepth"), "{evidence}");
        assert!(evidence.contains("normal,full_mutation"), "{evidence}");
        let table = card("expansions", &summary).unwrap().table.unwrap();
        let Value::Array(rows) = val(&table, "rows") else {
            panic!("{table:?}")
        };
        assert_eq!(
            text(&list(&rows[0])[2]),
            "not assessed (ExpansionHunter filter LowDepth; Stranger: normal,full_mutation)"
        );

        // FILTER `.`: no filter was applied, so the call was never passed.
        let dot = findings_of(&locus(r#", "filter": ".""#));
        assert_eq!(dot.len(), 1);
        assert_eq!(dot[0].level, Level::Review);
        assert!(
            dot[0]
                .text
                .contains("Its filter status is unavailable (FILTER .")
                && !dot[0].text.contains("ExpansionHunter did not pass"),
            "{}",
            dot[0].text
        );
    }

    /// A call without a grade whose interval reaches the disease range says
    /// what its filter says: nothing when it passed, that it did not pass, or
    /// that no filter was applied. It is a review closed with act results each time.
    #[test]
    fn a_size_to_confirm_names_the_state_of_its_filter() {
        const NOT_PASSED: &str = "ExpansionHunter did not pass this call";
        const NO_FILTER: &str =
            "Its filter status is unavailable (FILTER .: no filter was applied to the call)";
        for (filter, says) in [
            ("", None),
            (r#", "filter": "LowDepth""#, Some(NOT_PASSED)),
            (r#", "filter": ".""#, Some(NO_FILTER)),
        ] {
            let found = findings_of(&parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                    "loci": [{{"locus": "DMPK",
                    "repeat_count": "5/33", "status": "normal,normal",
                    "normal_max": "34", "pathologic_min": "50", "ci": "5-5/21-54",
                    "sizing": "sized", "allele_sizing": "sized/sized", "zone": "",
                    "clinical_may_act": true{filter}}}],
                    "unsized": [], "intermediate": []}}}}"#
            )));
            assert_eq!(found.len(), 1, "{filter}");
            assert_eq!(found[0].title, "DMPK repeat size to confirm");
            assert_eq!(found[0].level, Level::Review, "{filter}");
            assert!(found[0].closes_with_act(), "{filter}");
            for text in [NOT_PASSED, NO_FILTER] {
                assert_eq!(
                    found[0].text.contains(text),
                    says == Some(text),
                    "{filter}: {}",
                    found[0].text
                );
            }
        }
    }

    /// A normal-range call ExpansionHunter did not pass gives no finding,
    /// but the card is not assessed there, so it keeps attention and stays
    /// out of "Assessed, no finding". The same call passed is a negative.
    #[test]
    fn a_filtered_normal_call_keeps_the_card_out_of_assessed() {
        let locus = |filter: &str| {
            parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                    "loci": [{{"locus": "DMPK",
                    "repeat_count": "5/12", "status": "normal,normal",
                    "normal_max": "34", "pathologic_min": "50", "ci": "5-5/12-12",
                    "sizing": "sized", "allele_sizing": "sized/sized", "zone": ""{filter}}}],
                    "unsized": [], "intermediate": []}}}}"#
            ))
        };
        let passed = locus("");
        assert!(findings_of(&passed).is_empty());
        assert!(!card("expansions", &passed).unwrap().attention);

        for filter in [r#", "filter": "LowDepth""#, r#", "filter": ".""#] {
            let filtered = locus(filter);
            assert!(findings_of(&filtered).is_empty(), "{filter}");
            assert!(card("expansions", &filtered).unwrap().attention, "{filter}");
        }
    }

    /// A filtered call under a locus policy (FMR1 premutation range) reads
    /// not assessed in the table and keeps the locus note beside it.
    #[test]
    fn a_filtered_call_under_a_locus_policy_reads_not_assessed() {
        let summary = parse(
            r#""expansions": {"state": "ok", "data": {"records": 1, "stranger": true,
                "loci": [{"locus": "FMR1", "repeat_count": "30/95", "status": "normal,pre_mutation",
                "normal_max": "44", "pathologic_min": "201", "ci": "30-30/93-97",
                "sizing": "low_confidence", "allele_sizing": "sized/low_confidence", "zone": "",
                "filter": "LowDepth", "clinical_status": "uncertain",
                "clinical_note": "Synthetic locus note."}],
                "unsized": ["FMR1"], "intermediate": []}}"#,
        );
        let table = card("expansions", &summary).unwrap().table.unwrap();
        let Value::Array(rows) = val(&table, "rows") else {
            panic!("{table:?}")
        };
        let shown = text(&list(&rows[0])[2]);
        assert!(
            shown.starts_with(
                "not assessed (ExpansionHunter filter LowDepth; Stranger: normal,pre_mutation); Synthetic locus note."
            ),
            "{shown}"
        );
    }

    /// A filtered RFC1 call with a benign motif keeps "not assessed", the
    /// filter and the raw grade, and adds the motif note; a passing call
    /// keeps the motif sentence alone.
    #[test]
    fn a_filtered_benign_rfc1_call_keeps_its_filter_reading() {
        let rfc1 = |filter: &str| {
            parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                    "loci": [{{"locus": "RFC1", "repeat_count": "9/400", "status": "full_mutation",
                    "normal_max": "33", "pathologic_min": "66", "ci": "9-9/400-400",
                    "sizing": "sized", "allele_sizing": "sized/sized", "zone": "",
                    "rfc1_motif": {{"verdict": "benign_motif"}}{filter}}}],
                    "unsized": [], "intermediate": []}}}}"#
            ))
        };
        let shown = |summary: &Summary| {
            let table = card("expansions", summary).unwrap().table.unwrap();
            let Value::Array(rows) = val(&table, "rows") else {
                panic!("{table:?}")
            };
            text(&list(&rows[0])[2])
        };
        assert_eq!(
            shown(&rfc1("")),
            "Motif evidence does not support the RFC1 size flag"
        );
        let filtered = rfc1(r#", "filter": "LowDepth""#);
        assert_eq!(
            shown(&filtered),
            "not assessed (ExpansionHunter filter LowDepth; Stranger: full_mutation); motif evidence does not support the RFC1 size flag"
        );
        assert!(card("expansions", &filtered).unwrap().attention);
    }

    #[test]
    fn live_repeat_results_require_clinical_evidence_before_action() {
        let repeat_in = |locus: &str, extra: &str, section: &str| {
            parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                    "loci": [{{"locus": "{locus}", "repeat_count": "9/400", "status": "full_mutation",
                    "normal_max": "33", "pathologic_min": "66", "ci": "9-9/400-400",
                    "sizing": "sized", "allele_sizing": "sized/sized", "zone": ""{extra}}}],
                    "unsized": [], "intermediate": []{section}}}}}"#
            ))
        };
        let repeat = |locus: &str, extra: &str| repeat_in(locus, extra, "");
        let benign = repeat("RFC1", r#", "rfc1_motif": {"verdict": "benign_motif"}"#);
        assert!(findings_of(&benign).is_empty());
        let dmd = repeat(
            "DMD",
            r#", "clinical_status": "not_graded", "clinical_note": "Disease link refuted.""#,
        );
        assert!(findings_of(&dmd).is_empty());
        for locus in ["DMD", "DIP2B", "NIPA1", "GOLGA8A"] {
            let saved = repeat(locus, "");
            assert!(findings_of(&saved).is_empty(), "{locus}");
            assert!(!card("expansions", &saved).unwrap().attention, "{locus}");
            // A current collector withholds by STRchive source ID, so a row
            // it left graded (another catalog) keeps its finding.
            let current = repeat_in(locus, "", r#", "withheld_by_source": true"#);
            assert_eq!(findings_of(&current).len(), 1, "{locus}");
            assert!(card("expansions", &current).unwrap().attention, "{locus}");
            // Only a boolean true marks a current summary.
            for marker in [
                r#", "withheld_by_source": false"#,
                r#", "withheld_by_source": "false""#,
            ] {
                assert!(
                    findings_of(&repeat_in(locus, "", marker)).is_empty(),
                    "{locus} {marker}"
                );
            }
        }
        let current_dmd = repeat_in(
            "DMD",
            r#", "clinical_status": "not_graded", "clinical_note": "Disease link refuted.""#,
            r#", "withheld_by_source": true"#,
        );
        assert!(findings_of(&current_dmd).is_empty());
        let legacy = repeat(
            "DIP2B",
            r#", "clinical_note": "Confirm the saved clinical grade.""#,
        );
        let table = card("expansions", &legacy).unwrap().table.unwrap();
        assert!(!format!("{table:?}").contains("Confirm the saved clinical grade"));
        let table = card("expansions", &current_dmd).unwrap().table.unwrap();
        assert!(format!("{table:?}").contains("Disease link refuted"));
        let fxn = findings_of(&repeat("FXN", ""));
        assert_eq!(fxn.len(), 1);
        assert!(matches!(fxn[0].level, Level::Review));
        assert!(
            fxn[0].text.contains("one expansion-sized allele"),
            "{}",
            fxn[0].text
        );
        let fmr1 = repeat(
            "FMR1",
            r#", "clinical_status": "review", "clinical_note": "Confirm the repeat size.",
                "clinical_citation": "https://example.org/fmr1""#,
        );
        let found = findings_of(&fmr1);
        assert_eq!(found.len(), 1);
        assert_eq!(
            found[0].text, "FMR1 has 9/400 repeats. Confirm the repeat size.",
            "the finding names no source; the expansions card does"
        );
        let numeric = repeat(
            "FMR1",
            r#", "clinical_status": "review", "clinical_note": 42,
                "clinical_citation": "https://example.org/fmr1""#,
        );
        assert_eq!(findings_of(&numeric)[0].text, "FMR1 has 9/400 repeats. 42");
        let table = card("expansions", &fmr1).unwrap().table.unwrap();
        let Value::Array(rows) = val(&table, "rows") else {
            panic!("{table:?}")
        };
        let row = text(&list(&rows[0])[2]);
        assert!(
            row.contains("Confirm the repeat size. (https://example.org/fmr1)"),
            "{row}"
        );
    }

    #[test]
    fn old_prnp_and_zfhx3_flags_use_review_and_request_original_evidence() {
        for (gene, counts, grade, note) in [
            ("PRNP", "4/5", "full_mutation", "four octapeptides"),
            ("PRNP", "4/9", "full_mutation", "four octapeptides"),
            (
                "ZFHX3",
                "21/44",
                "pre_mutation",
                "reported in people with SCA4",
            ),
        ] {
            let summary = parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"loci": [{{"locus": "{gene}",
                    "repeat_count": "{counts}", "status": "{grade}", "sizing": "sized"}}]}}}}"#
            ));
            let found = findings_of(&summary);
            assert_eq!(found.len(), 1, "{gene}: {counts}");
            assert_eq!(found[0].level, Level::Review);
            assert!(found[0].text.contains(note));
            assert!(found[0].text.contains("Refresh this summary"));
            assert!(!found[0].text.contains("premutation"));
            assert!(!found[0].text.contains("full-mutation"));
        }
    }

    #[test]
    fn taf1_reference_repeat_and_nearby_mobile_element_do_not_form_a_disease_finding() {
        let expansion = r#""expansions": {"state": "ok", "data": {"records": 1, "stranger": true,
            "loci": [{"locus": "TAF1", "repeat_count": "40", "status": "full_mutation", "sizing": "sized"}],
            "flagged": [{"locus": "TAF1", "repeat_count": "40", "status": "full_mutation"}]}}"#;
        let insertion = r#""mei": {"state": "ok", "data": {"sites": [{"gene": "TAF1", "element": "SVA",
            "condition": "XDP", "inheritance": "XL", "status": "seen", "mean_depth": "45", "call": "SVA chrX:71440512"}]}}"#;
        for summary in [parse(expansion), parse(&format!("{expansion},{insertion}"))] {
            assert!(findings_of(&summary).is_empty());
            let table = card("expansions", &summary).unwrap().table.unwrap();
            let first = &list(val(&table, "rows"))[0];
            assert_eq!(text(&list(first)[1]), "40");
            let interpretation = text(&list(first)[2]);
            assert!(interpretation.contains("reference repeat only"));
            assert!(interpretation.contains("outside the disease-associated TAF1 SVA"));
            assert!(!interpretation.contains("full_mutation"));
            let lines = repeats::text(&summary).unwrap().join("\n");
            assert!(lines.contains("reference repeat only"));
            assert!(!lines.contains("Repeat results to review"));
            assert!(!lines.contains("full_mutation"));
        }
        let summary = parse(&format!("{expansion},{insertion}"));
        let table = card("mei", &summary).unwrap().table.unwrap();
        let row = &list(val(&table, "rows"))[0];
        assert_eq!(text(&list(row)[4]), mei::TAF1_CANDIDATE);
        assert!(
            mei::lines(&summary.section("mei"))
                .unwrap()
                .iter()
                .any(|line| line.contains(mei::TAF1_CANDIDATE))
        );
    }

    #[test]
    fn lrp12_saved_repeat_flags_prompt_refresh_without_a_clinical_grade() {
        for (count, raw) in [
            ("20/49", "pre_mutation"),
            ("20/58", "pre_mutation"),
            ("20/85", "full_mutation"),
        ] {
            let summary = parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                    "loci": [{{"locus": "LRP12", "repeat_count": "{count}", "status": "{raw}",
                    "normal_max": "45", "pathologic_min": "85", "sizing": "sized",
                    "allele_sizing": "sized/sized", "zone": ""}}],
                    "unsized": [], "intermediate": []}}}}"#
            ));
            let found = findings_of(&summary);
            assert_eq!(found[0].level, Level::Review);
            assert!(found[0].text.contains("Refresh this summary"));
            assert!(found[0].text.contains("from 50 repeats"));
            assert!(!found[0].text.contains("premutation"));
            assert!(!found[0].text.contains("passed on"));
            let table = card("expansions", &summary).unwrap().table.unwrap();
            let rows = list(val(&table, "rows"));
            let shown = text(&list(&rows[0])[2]);
            assert!(shown.contains("clinical significance uncertain"));
            assert!(shown.contains("Refresh this summary"));
        }
    }

    #[test]
    fn live_uses_clinical_repeat_notes_and_does_not_reuse_unqualified_flags() {
        for name in ["C9ORF72", "ATXN8OS"] {
            let saved = parse(&format!(
                r#""expansions": {{"state": "ok", "data": {{"loci": [{{"locus": "{name}",
                    "repeat_count": "12/40", "sizing": "sized", "status": "full_mutation"}}]}}}}"#
            ));
            let findings = findings_of(&saved);
            assert_eq!(findings.len(), 1);
            assert_eq!(findings[0].level, Level::Review);
            assert!(findings[0].text.contains("Refresh the repeat section"));
        }
        let no_call = parse(
            r#""expansions": {"state": "ok", "data": {"loci": [
            {"locus": "C9ORF72", "repeat_count": ".", "sizing": "no_call", "status": "normal"}]}}"#,
        );
        assert!(findings_of(&no_call).is_empty());
        let catalog_only = parse(
            r#""expansions": {"state": "ok", "data": {"loci": [
            {"locus": "TBP", "repeat_count": "20/44", "sizing": "sized", "status": "pre_mutation"}]}}"#,
        );
        let findings = findings_of(&catalog_only);
        assert!(findings[0].text.contains("catalog intermediate size band"));
        assert!(!findings[0].text.contains("passed on"));
    }

    #[test]
    fn saved_repeat_atxn10_needs_a_refresh() {
        let summary = parse(
            r#""expansions":{"state":"ok","data":{"loci":[
                {"locus":"ATXN10","repeat_count":"20/400","status":"pre_mutation",
                 "sizing":"sized","allele_sizing":"sized/sized"}
            ]}}"#,
        );
        let found = findings_of(&summary);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].level, Level::Review);
        assert!(found[0].text.contains("reduced penetrance"));
        assert!(found[0].text.contains("Refresh"));
        assert!(!found[0].text.contains("See a clinical geneticist"));
    }

    /// An ATXN10 estimate in the range of reduced penetrance names the range,
    /// the lower bound and the interruptions, not only the catalog band.
    #[test]
    fn live_atxn10_names_the_lower_bound_and_the_range() {
        let note = "Short reads give only a lower bound for an allele this long: it may be in or above the range of 280–850 ATTCT repeats, where reduced penetrance for spinocerebellar ataxia type 10 is reported. ATCCT or ATTCC interruptions, which change the risk, are not assessed. A clinical test can confirm the size and the repeat sequence.";
        let saved = parse(&format!(
            r#""expansions": {{"state": "ok", "data": {{"loci": [{{"locus": "ATXN10",
            "repeat_count": "14/400", "sizing": "in_repeat", "allele_sizing": "sized/in_repeat",
            "status": "pre_mutation", "clinical_status": "uncertain",
            "clinical_allele_status": "unclassified/uncertain", "clinical_note": "{note}",
            "clinical_citation": "https://www.ncbi.nlm.nih.gov/books/NBK1175/"}}]}}}}"#
        ));
        let findings = findings_of(&saved);
        assert_eq!(findings.len(), 1);
        assert_eq!(findings[0].level, Level::Review);
        assert_eq!(findings[0].title, "ATXN10 repeat result");
        assert!(
            findings[0].text.contains("lower bound"),
            "{}",
            findings[0].text
        );
        assert!(findings[0].text.contains("280–850"), "{}", findings[0].text);
        assert!(
            !findings[0].text.contains("catalog intermediate size band"),
            "{}",
            findings[0].text
        );
    }

    /// Each sized HTT allele is read on its own: in a mixed pair the
    /// finding keeps the full-mutation reading of the allele above the
    /// range and names the other as reduced penetrance. Controls: a pair
    /// with only a count of reduced penetrance, and one with only a full
    /// mutation.
    #[test]
    fn live_htt_mixed_pair_keeps_the_full_mutation_reading() {
        let found = findings_of(&htt(MIXED, PEN));
        assert_eq!(found[0].title, "HTT repeat in the full-mutation range");
        assert!(
            found[0].text.contains(
                "Stranger reads it as \"full-mutation range\"; 38 repeats in 36-39: reduced \
                 penetrance (may or may not cause Huntington disease; full penetrance from 40). \
                 See a clinical geneticist."
            ),
            "{}",
            found[0].text
        );
        assert!(!found[0].text.contains(", but "), "{}", found[0].text);

        let found = findings_of(&htt(REDUCED, PEN));
        assert_eq!(found[0].title, "HTT repeat in a reduced-penetrance range");
        let found = findings_of(&htt(FULL, ""));
        assert_eq!(found[0].title, "HTT repeat in the full-mutation range");
        assert!(!found[0].text.contains("reduced"), "{}", found[0].text);
    }

    /// A higher-Lp(a) finding names a KIV-2 4925G>A splice variant read as
    /// present or uncertain, and only then.
    #[test]
    fn live_lpa_finding_names_the_4925_splice_variant() {
        let at = |status: &str| {
            parse(&format!(
                r#""lpa": {{"state": "ok", "data": {{"status": "estimated", "kiv2_copies": "15.0",
                    "ci95_low": "13.0", "ci95_high": "17.0", "class": "low", "message": "ok",
                    "advice": ".", "risk_alleles": 0, "variants": [],
                    "null_allele": {{"marker": "LPA KIV-2 4925G>A", "rsid": "rs1484919544",
                        "status": "{status}", "alt_reads": "9", "depth": "640", "fraction": ".",
                        "copies": ".", "kiv2_copies": "15.0", "message": "."}}}}}}"#
            ))
        };
        let found = findings_of(&at("present"));
        let lpa: Vec<_> = found.iter().filter(|f| f.card == "lpa").collect();
        assert_eq!(lpa.len(), 1, "{}", found.len());
        assert!(
            lpa[0].text.contains("4925G>A splice variant was also read"),
            "{}",
            lpa[0].text
        );
        assert!(
            evidence_of(lpa[0])
                .iter()
                .any(|e| e.contains("KIV-2 4925G>A splice variant")
                    && e.contains("present, 9 of 640 reads")),
            "{:?}",
            evidence_of(lpa[0])
        );
        let found = findings_of(&at("not seen"));
        let lpa: Vec<_> = found.iter().filter(|f| f.card == "lpa").collect();
        assert_eq!(lpa.len(), 1, "{}", found.len());
        assert!(!lpa[0].text.contains("4925G>A"), "{}", lpa[0].text);
        assert!(!evidence_of(lpa[0]).iter().any(|e| e.contains("4925G>A")));
    }

    /// The KIV-2 fact and the whisker say the interval covers read sampling
    /// only; a message from before keeps "95% interval".
    #[test]
    fn live_lpa_labels_the_interval_read_sampling() {
        let at = |message: &str| {
            parse(&format!(
                r#""lpa": {{"state": "ok", "data": {{"status": "estimated", "kiv2_copies": "29.4",
                    "ci95_low": "23.8", "ci95_high": "35.8", "class": "typical", "message": "{message}",
                    "advice": ".", "flag": "", "flag_text": "."}}}}"#
            ))
        };
        let shown = card(
            "lpa",
            &at(
                "about 29 KIV-2 repeats in total over both copies (95% interval for read \
                 sampling, 23.8 to 35.8; aligner or library bias not included): typical",
            ),
        )
        .unwrap();
        assert_eq!(
            shown.facts[0],
            strings([
                "KIV-2 repeats",
                "29.4 (95% interval for read sampling only, 23.8 to 35.8)"
            ])
        );
        let widget = shown.extra.get("widget").unwrap();
        assert_eq!(
            text(val(widget, "interval")),
            "95% interval for read sampling only"
        );

        let shown = card("lpa", &at("ok")).unwrap();
        assert_eq!(
            shown.facts[0],
            strings(["KIV-2 repeats", "29.4 (95% interval 23.8 to 35.8)"])
        );
        assert!(get(shown.extra.get("widget").unwrap(), "interval").is_none());
    }

    /// The card prints each reading of the repeats STRchive leaves out in the
    /// text report's own lines, and a 5T allele draws attention.
    #[test]
    fn live_repeat_card_prints_the_reports_readings() {
        let read = |five_t: bool| {
            Summary::parse(&format!(
                r#"{{"sections": {{"expansions": {{"state": "ok", "data": {{"records": 1, "stranger": true,
                "loci": [{{"locus": "HTT", "repeat_count": "17", "status": "normal", "sizing": "sized"}}],
                "readings": [
                    {{"locus": "CFTR", "repeat": "intron 9 tract", "status": "read", "genotype": "TG11/TG12 5T/7T",
                      "five_t": {five_t}, "reading": "5T: 1 copy, phase unknown.", "source": "source A"}},
                    {{"locus": "UGT1A1", "repeat": "promoter TA repeat", "status": "read", "genotype": "TA6/TA7",
                      "agreement": "agrees", "reading": "1 decreased-function allele.", "source": "source B"}},
                    {{"locus": "SLC6A4", "repeat": "5-HTTLPR", "status": "not_tested", "genotype": ".",
                      "reading": "not tested by any step.", "source": "source C"}}]}}}}}}}}"#
            ))
            .unwrap()
        };
        let summary = read(true);
        let shown = card("expansions", &summary).unwrap();
        assert_eq!(
            shown.lines,
            [
                "CFTR intron 9 tract: TG11/TG12 5T/7T",
                "5T: 1 copy, phase unknown. (source A)",
                "UGT1A1 promoter TA repeat: TA6/TA7",
                "1 decreased-function allele. (source B)",
                "SLC6A4 5-HTTLPR: not tested",
                "not tested by any step. (source C)",
            ]
        );
        assert!(shown.attention);
        let report = og_render::sections::str::text(&summary).unwrap().join("\n");
        for line in &shown.lines {
            assert!(report.contains(line), "{line}: {report}");
        }
        assert!(!card("expansions", &read(false)).unwrap().attention);
    }

    /// An ExpansionHunter record with no genotype is a locus in the output,
    /// not a sized one. The card counts the no-calls, and a run where every
    /// locus is a no-call is not read as a negative repeat screen.
    #[test]
    fn live_repeat_card_counts_no_calls_and_flags_an_all_no_call_run() {
        let page = |loci: &str| {
            let raw = format!(
                r#"{{"sections": {{"expansions": {{"state": "ok", "step": "10",
                    "data": {{"records": 2, "loci": [{loci}]}}}}}}}}"#
            );
            crate::results::build("S", &pycompat::json::loads(&raw).unwrap(), None).unwrap()
        };
        let card_of = |page: &Value| {
            rows(val(page, "chapters"))
                .iter()
                .flat_map(|ch| rows(val(ch, "sections")))
                .find(|c| str_val(val(c, "id")) == "expansions")
                .cloned()
                .expect("the repeat card")
        };
        let fact = |card: &Value, label: &str| {
            rows(val(card, "facts"))
                .iter()
                .map(|f| list(f).iter().map(text).collect::<Vec<_>>())
                .find(|f| f[0] == label)
                .map(|f| f[1].clone())
        };
        const NO_CALL: &str = r#"{"locus": "C9ORF72", "repeat_count": ".", "sizing": "no_call", "status": "normal"},
            {"locus": "HTT", "repeat_count": ".", "sizing": "no_call", "status": "normal"}"#;
        let all = card_of(&page(NO_CALL));
        assert_eq!(fact(&all, "Loci in output").as_deref(), Some("2"));
        assert_eq!(fact(&all, "Loci tested"), None);
        assert_eq!(fact(&all, "No call").as_deref(), Some("2"));
        assert_eq!(val(&all, "attention"), &Value::Bool(true));
        assert_ne!(val(&all, "section"), &int(8), "{all:?}");
        assert!(
            list(val(&all, "lines"))
                .iter()
                .any(|l| text(l).starts_with("Not assessed")),
            "{all:?}"
        );
        const MIXED: &str = r#"{"locus": "C9ORF72", "repeat_count": ".", "sizing": "no_call", "status": "normal"},
            {"locus": "HTT", "repeat_count": "17/19", "sizing": "sized", "status": "normal"}"#;
        let mixed = card_of(&page(MIXED));
        assert_eq!(fact(&mixed, "Loci in output").as_deref(), Some("2"));
        assert_eq!(fact(&mixed, "No call").as_deref(), Some("1"));
        assert_eq!(val(&mixed, "attention"), &Value::Bool(false));
        assert!(
            !list(val(&mixed, "lines"))
                .iter()
                .any(|l| text(l).starts_with("Not assessed"))
        );
    }

    /// The summary `og summary collect` writes for these repeat records,
    /// with the catalog step 09 ran on beside them when given.
    fn summary_of_records(records: &str, catalog: Option<&str>) -> Value {
        summary_with_sex(records, catalog, None)
    }

    /// `sex`: what the sample's own check (step 33) reads.
    fn summary_with_sex(records: &str, catalog: Option<&str>, sex: Option<&str>) -> Value {
        summary_in(records, catalog, sex, None)
    }

    /// `reads`: the JSON that ExpansionHunter writes beside its VCF.
    fn summary_in(
        records: &str,
        catalog: Option<&str>,
        sex: Option<&str>,
        reads: Option<&str>,
    ) -> Value {
        use std::sync::atomic::{AtomicU32, Ordering};
        static NEXT: AtomicU32 = AtomicU32::new(0);
        let root = std::env::temp_dir().join(format!(
            "og-live-repeat-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        let _ = std::fs::remove_dir_all(&root);
        let eh = root.join("S/expansion_hunter");
        std::fs::create_dir_all(&eh).unwrap();
        std::fs::create_dir_all(root.join("assets")).unwrap();
        let vcf = format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n{records}"
        );
        if let Some(catalog) = catalog {
            std::fs::write(eh.join("S_eh_catalog.json"), catalog).unwrap();
        }
        if let Some(sex) = sex {
            let qc = root.join("S/qc");
            std::fs::create_dir_all(&qc).unwrap();
            let table = format!("key\tvalue\ninferred_sex\t{sex}\n");
            std::fs::write(qc.join("S_sample_qc.tsv"), table).unwrap();
        }
        if let Some(reads) = reads {
            std::fs::write(eh.join("S_eh.json"), reads).unwrap();
        }
        std::fs::write(eh.join("S_eh.vcf"), &vcf).unwrap();
        std::fs::write(eh.join("S_eh_stranger.vcf"), &vcf).unwrap();
        let json = og_summary::collect::collect(&og_summary::collect::Input {
            sample: "S".into(),
            sample_dir: root.join("S").display().to_string(),
            declared_sex: None,
            assets: root.join("assets").display().to_string(),
            group: og_summary::collect::Group::C,
            tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
        })
        .unwrap()
        .to_json();
        std::fs::remove_dir_all(&root).unwrap();
        json
    }

    /// One repeat record with eight spanning reads per allele. `site` is its
    /// CHROM and POS.
    fn repeat_record(
        site: &str,
        filter: &str,
        info: &str,
        gt: &str,
        counts: &str,
        ci: &str,
    ) -> String {
        let n = counts.split('/').count();
        format!(
            "{site}\t.\tG\t<STR>\t.\t{filter}\t{info}\tGT:REPCN:REPCI:SO:ADSP\t{gt}:{counts}:{ci}:{}:{}\n",
            vec!["SPANNING"; n].join("/"),
            vec!["8"; n].join("/"),
        )
    }

    /// An ATXN3 call read from its VCF: the live finding follows the most
    /// severe allele, in either order, and names both sizes.
    #[test]
    fn an_atxn3_finding_follows_its_most_severe_allele() {
        let found = |gt: &str, counts: &str, ci: &str, status: &str| {
            let info = format!(
                "REPID=ATXN3;VARID=ATXN3;STR_STATUS={status};STR_NORMAL_MAX=44;STR_PATHOLOGIC_MIN=60"
            );
            let record = repeat_record("chr14\t92071010", "PASS", &info, gt, counts, ci);
            findings_of(&super::super::parsed(&summary_of_records(&record, None)).unwrap())
        };
        const FULL: &str = "full_mutation";
        const PRE: &str = "pre_mutation";
        for (tag, gt, counts, ci, status, level) in [
            (
                "mixed",
                "1/2",
                "50/70",
                "50-50/70-70",
                FULL,
                Some(Level::Act),
            ),
            (
                "swapped",
                "1/2",
                "70/50",
                "70-70/50-50",
                FULL,
                Some(Level::Act),
            ),
            (
                "two-full",
                "1/1",
                "70/70",
                "70-70/70-70",
                FULL,
                Some(Level::Act),
            ),
            (
                "one-full",
                "0/1",
                "23/70",
                "23-23/70-70",
                FULL,
                Some(Level::Act),
            ),
            ("haploid", "1", "70", "70-70", FULL, Some(Level::Act)),
            (
                "band",
                "0/1",
                "23/50",
                "23-23/50-50",
                PRE,
                Some(Level::Review),
            ),
            (
                "wide",
                "0/1",
                "23/70",
                "23-23/58-82",
                FULL,
                Some(Level::Review),
            ),
            (
                "mixed-wide",
                "1/2",
                "50/70",
                "50-50/58-82",
                FULL,
                Some(Level::Review),
            ),
            ("normal", "0/1", "23/27", "23-23/27-27", "normal", None),
            ("missing", "./1", "./70", "./70-70", FULL, None),
        ] {
            let found = found(gt, counts, ci, status);
            assert_eq!(found.first().map(|f| f.level), level, "{tag}");
            assert_eq!(found.len(), usize::from(level.is_some()), "{tag}");
            let Some(f) = found.first() else { continue };
            assert!(
                f.text.contains(&format!("ATXN3 has {counts} repeats")),
                "{tag}: {}",
                f.text
            );
            assert_eq!(
                f.text.contains("full-penetrance size range"),
                level == Some(Level::Act),
                "{tag}: {}",
                f.text
            );
            assert_eq!(
                f.text.contains("45–59 repeats are an intermediate range"),
                counts.contains("50"),
                "{tag}: {}",
                f.text
            );
        }
    }

    /// A call Stranger grades as a full mutation is closed with the act
    /// results whatever level the locus policy gives it: one ExpansionHunter
    /// did not pass, and one whose interval reaches below the range. The loci
    /// are all those of the catalog `og str catalog` writes, so a new locus is
    /// tested too, and one that gives no finding here fails by name. The rows
    /// are the ones `og mcp`'s og_findings filters.
    #[test]
    fn a_full_mutation_is_private_at_every_locus_of_the_catalog() {
        let catalog = std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../tests/parity/golden/str-catalog/release/catalog.json"
        ))
        .unwrap();
        let Value::Array(loci) = pycompat::json::loads(&catalog).unwrap() else {
            panic!("the catalog is no list")
        };
        let words = |v: &Value| match v {
            Value::Array(a) => a.iter().map(text).collect::<Vec<_>>(),
            v => vec![text(v)],
        };
        let mut wrong = Vec::new();
        let planted = std::cell::RefCell::new(Vec::new());
        for entry in &loci {
            let id = string(entry, "LocusId");
            // The graded repeat of a locus with several has the locus's name.
            let at = words(val(entry, "VariantId")).iter().position(|v| v == id);
            let region = words(val(entry, "ReferenceRegion"))[at.unwrap_or(0)].clone();
            // The unit tells a corrected region from STRchive's own.
            let unit = string(entry, "LocusStructure")
                .split('(')
                .nth(at.unwrap_or(0) + 1)
                .and_then(|s| s.split(')').next())
                .unwrap();
            let (chrom, span) = region.split_once(':').unwrap();
            let (start, end) = span.split_once('-').unwrap();
            let held = og_summary::repeat_holds::always_held(id);
            let graded = !truthy(val(entry, "NoThresholds")) && !held;
            let min = match val(entry, "PathologicMin") {
                Value::Int(n) => u32::try_from(*n).unwrap(),
                _ => 30,
            };
            let mut info = format!(
                "END={end};REPID={id};VARID={id};STR_STATUS=normal,full_mutation;\
                 STR_PATHOLOGIC_MIN={min};Source=STRchive;SourceId={};RU={unit}",
                string(entry, "SourceId")
            );
            if id == "PRNP" {
                // Its policy also reads the reference count.
                info += ";REF=4";
            }
            let call = |filter: &str, small: u32, small_ci: &str, large_ci: &str| {
                let (counts, ci) = (
                    format!("{small}/{}", min + 5),
                    format!("{small_ci}/{large_ci}"),
                );
                let site = format!("{chrom}\t{start}");
                let mut records = String::new();
                if id == "ATXN8OS" {
                    // SCA8 is graded on this tract with the CTA one before it.
                    records += &repeat_record(
                        "chr13\t70139353",
                        filter,
                        "END=70139383;REPID=ATXN8OS;VARID=ATXN8OS_CTA;RU=CTA;STR_STATUS=normal,normal",
                        "0/1",
                        &[10, 10].map(|n: u32| n.to_string()).join("/"),
                        "10-10/10-10",
                    );
                }
                records += &repeat_record(&site, filter, &info, "0/1", &counts, &ci);
                if id == "XYLT1" {
                    // The export counts the same repeat in a second record.
                    let second = "END=17470907;REPID=XYLT1;VARID=XYLT1_GCC;RU=GCC;REF=0";
                    let at = "chr16\t17470907";
                    records += &repeat_record(at, filter, second, "0/1", &counts, &ci);
                }
                let summary = summary_of_records(&records, Some(&catalog));
                // A held locus gives no finding that could close its row, so
                // the summary itself must not tell the count.
                let told = pycompat::json::dumps(&summary, &pycompat::json::Dump::default());
                if held && told.unwrap().contains(&counts) {
                    planted
                        .borrow_mut()
                        .push(format!("{id} {filter}: the count is open"));
                }
                super::super::findings(&summary).unwrap()
            };
            let (tight, wide) = (format!("{0}-{0}", min + 5), format!("1-{}", min + 9));
            for (filter, ci) in [
                ("PASS", &tight),
                ("PASS", &wide),
                ("LowDepth", &tight),
                ("LowDepth", &wide),
                (".", &tight),
            ] {
                let rows = call(filter, 1, "1-1", ci);
                // One copy of a recessive expansion is no act result.
                let open = matches!(id, "FXN" | "RFC1");
                // Stranger does not grade a locus without thresholds: there a
                // planted grade may give no finding, but never an open one.
                if rows.is_empty() && graded {
                    wrong.push(format!("{id} {filter} {ci}: no finding"));
                }
                for f in rows.iter().filter(|f| f.closes_with_act() == open) {
                    wrong.push(format!("{id} {filter} {ci}: {} open={}", f.level, !open));
                }
                if open && filter == "PASS" && *ci == tight {
                    let both = call(filter, min + 5, &tight, &tight);
                    if both.len() != 1 || !both[0].closes_with_act() {
                        wrong.push(format!("{id}: two copies are not closed"));
                    }
                }
            }
        }
        wrong.extend(planted.into_inner());
        assert!(
            wrong.is_empty(),
            "{} wrong calls over {} loci: {wrong:#?}",
            wrong.len(),
            loci.len()
        );
    }

    /// A count just below a locus's disease threshold with an interval that
    /// crosses it, at every graded locus of the catalog: Stranger's status is
    /// not "full" there, and the result is private all the same. One such copy
    /// of a recessive repeat beside a clearly normal one stays open.
    #[test]
    fn an_interval_that_crosses_the_disease_threshold_is_closed_at_every_locus() {
        let catalog = std::fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../tests/parity/golden/str-catalog/release/catalog.json"
        ))
        .unwrap();
        let Value::Array(loci) = pycompat::json::loads(&catalog).unwrap() else {
            panic!("the catalog is no list")
        };
        let (mut wrong, mut seen, mut one_copy) = (Vec::new(), 0, 0);
        for entry in &loci {
            let id = string(entry, "LocusId");
            let Value::Int(min) = val(entry, "PathologicMin") else {
                continue;
            };
            let min = u32::try_from(*min).unwrap();
            let small = min.saturating_sub(1).min(3);
            let info = |status: &str| {
                format!("REPID={id};VARID={id};STR_STATUS={status};STR_PATHOLOGIC_MIN={min}")
            };
            let (near, wide) = (min - 1, format!("{}-{}", small.max(1), min + 4));
            for (status, filter) in [
                ("normal,pre_mutation", "PASS"),
                ("normal,pre_mutation", "LowDepth"),
                ("normal,normal", "PASS"),
            ] {
                let call = |a: u32, a_ci: &str| {
                    let (counts, ci) = (format!("{a}/{near}"), format!("{a_ci}/{wide}"));
                    let record =
                        repeat_record("chr1\t100", filter, &info(status), "0/1", &counts, &ci);
                    super::super::findings(&summary_of_records(&record, Some(&catalog))).unwrap()
                };
                let recessive = string(entry, "InheritanceMode") == "AR";
                one_copy += usize::from(recessive);
                let rows = call(small, &format!("{small}-{small}"));
                // Nothing on the page closes a record without a finding.
                if rows.is_empty() && !recessive {
                    wrong.push(format!("{id} {status} {filter}: no finding"));
                }
                for f in rows {
                    seen += 1;
                    if f.closes_with_act() == recessive {
                        wrong.push(format!("{id} {status} {filter}: open={}", !recessive));
                    }
                }
                if recessive {
                    let rows = call(near, &wide);
                    if rows.is_empty() {
                        wrong.push(format!("{id} {status} {filter}, two copies: no finding"));
                    }
                    for f in rows {
                        if !f.closes_with_act() {
                            wrong.push(format!("{id} {status} {filter}, two copies: open"));
                        }
                    }
                }
            }
        }
        assert!(seen > 100, "only {seen} findings");
        assert_eq!(one_copy, 8 * 3, "recessive loci with a threshold");
        assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
    }

    /// Loci whose top grade is only "review": the size range reported in
    /// people with the disease is private too. SCA8 is read from both tracts.
    #[test]
    fn a_disease_range_without_an_act_grade_is_closed() {
        let one = |locus: &str, info: &str, filter: &str, n: u32, lo: u32, hi: u32| {
            let info = format!("REPID={locus};VARID={locus};{info}");
            let (counts, ci) = (format!("20/{n}"), format!("20-20/{lo}-{hi}"));
            repeat_record("chr1\t100", filter, &info, "0/1", &counts, &ci)
        };
        let mut wrong = Vec::new();
        let mut check = |name: String, records: &str, closed: bool| {
            let rows = super::super::findings(&summary_of_records(records, None)).unwrap();
            assert_eq!(rows.len(), 1, "{name}");
            if rows[0].closes_with_act() != closed {
                wrong.push(format!("{name}: closed={}", !closed));
            }
        };
        let gaa = "STR_STATUS=normal,pre_mutation;STR_PATHOLOGIC_MIN=320";
        for (n, lo, hi, closed) in [
            (305, 305, 305, true),
            (290, 280, 310, true),
            (290, 290, 290, false),
        ] {
            for filter in ["PASS", "LowDepth"] {
                let name = format!("FGF14 {n} {lo}-{hi} {filter}");
                check(name, &one("FGF14", gaa, filter, n, lo, hi), closed);
            }
        }
        let sca8 = |filter: &str, n: u32, lo: u32, hi: u32, status: &str| {
            let tract = |site: &str, info: &str, counts: &str, ci: &str| {
                repeat_record(site, filter, info, "0/1", counts, ci)
            };
            let cta = [10, 10].map(|n: u32| n.to_string()).join("/");
            tract(
                "chr13\t70139353",
                "END=70139383;REPID=ATXN8OS;VARID=ATXN8OS_CTA;RU=CTA;STR_STATUS=normal,normal",
                &cta,
                "10-10/10-10",
            ) + &tract(
                "chr13\t70139383",
                &format!(
                    "END=70139429;REPID=ATXN8OS;VARID=ATXN8OS;RU=CTG;STR_STATUS={status};STR_PATHOLOGIC_MIN=80"
                ),
                &format!("20/{n}"),
                &format!("20-20/{lo}-{hi}"),
            )
        };
        for (filter, n, lo, hi, status, closed) in [
            ("PASS", 60, 60, 60, "normal,normal", true),
            ("PASS", 42, 40, 46, "normal,normal", true),
            ("LowDepth", 60, 60, 60, "normal,pre_mutation", true),
            ("PASS", 42, 42, 42, "normal,normal", false),
        ] {
            check(
                format!("SCA8 {n} {lo}-{hi} {filter}"),
                &sca8(filter, n, lo, hi, status),
                closed,
            );
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    }

    /// One call: the reads of each allele, and the units they show.
    struct Case {
        name: &'static str,
        info: &'static str,
        filter: &'static str,
        counts: &'static str,
        ci: &'static str,
        /// Spanning, flanking and in-repeat reads.
        reads: [&'static str; 3],
        /// `CountsOfFlankingReads` and `CountsOfInrepeatReads`.
        units: Option<[&'static str; 2]>,
        want: Want,
    }

    #[derive(Debug, Clone, Copy, PartialEq)]
    enum Want {
        /// A finding that closes the row, the gauge and the search.
        Closed,
        /// No finding, and no size anywhere.
        NotSized,
        /// No finding: the row stands open with its size.
        Open,
    }

    /// A usual count whose interval reaches the disease range, by what the
    /// reads show of the allele. The whole page is read: only a finding closes
    /// a row, so a size without one must not be there.
    #[test]
    fn a_usual_count_whose_interval_reaches_the_range_is_closed_or_not_sized() {
        const DMPK: &str = "STR_STATUS=normal,normal;STR_NORMAL_MAX=34;STR_PATHOLOGIC_MIN=50";
        const DAB1: &str = "STR_STATUS=normal,normal;STR_NORMAL_MAX=30;STR_PATHOLOGIC_MIN=31";
        const RFC1: &str = "STR_STATUS=normal,normal;STR_NORMAL_MAX=11;STR_PATHOLOGIC_MIN=400";
        let none = Some(["()", "()"]);
        let case = |name, info, counts, ci, reads, units, want| Case {
            name,
            info,
            filter: "PASS",
            counts,
            ci,
            reads,
            units,
            want,
        };
        let mut cases = vec![
            case(
                "DMPK",
                DMPK,
                "5/33",
                "5-5/21-54",
                ["8/2", "0/9", "0/0"],
                none,
                Want::Closed,
            ),
            case(
                "DMPK",
                DMPK,
                "3/49",
                "3-3/3-54",
                ["8/0", "0/9", "0/0"],
                none,
                Want::Closed,
            ),
            case(
                "TCF4",
                DMPK,
                "3/49",
                "3-3/3-54",
                ["8/0", "0/9", "0/0"],
                none,
                Want::Closed,
            ),
            // A usual count, but one read shows more units than that.
            case(
                "DMPK",
                DMPK,
                "5/21",
                "5-5/21-54",
                ["8/0", "0/0", "0/1"],
                Some(["()", "(50, 1)"]),
                Want::Closed,
            ),
            case(
                "DMPK",
                DMPK,
                "5/21",
                "5-5/21-54",
                ["8/0", "0/9", "0/0"],
                Some(["(4, 7), (35, 1)", "()"]),
                Want::Closed,
            ),
            case(
                "DMPK",
                DMPK,
                "5/21",
                "5-5/21-54",
                ["8/0", "0/9", "0/0"],
                Some(["(4, 7), (34, 1)", "()"]),
                Want::NotSized,
            ),
            case(
                "DAB1",
                DAB1,
                "0/0",
                "0-714/0-714",
                ["0/0", "0/0", "0/0"],
                none,
                Want::NotSized,
            ),
            // Without the JSON the units are not known, only the reads.
            case(
                "DAB1",
                DAB1,
                "0/0",
                "0-714/0-714",
                ["0/0", "0/0", "0/0"],
                None,
                Want::NotSized,
            ),
            case(
                "DMPK",
                DMPK,
                "5/21",
                "5-5/21-54",
                ["8/0", "0/9", "0/0"],
                None,
                Want::Closed,
            ),
            // Recessive: two copies, or one beside a clearly normal one.
            case(
                "RFC1",
                RFC1,
                "0/0",
                "0-714/0-714",
                ["0/0", "0/0", "0/0"],
                none,
                Want::NotSized,
            ),
            case(
                "RFC1",
                RFC1,
                "9/9",
                "9-714/9-714",
                ["2/2", "3/3", "0/0"],
                none,
                Want::Closed,
            ),
            case(
                "RFC1",
                RFC1,
                "9/9",
                "9-9/9-714",
                ["9/2", "3/3", "0/0"],
                none,
                Want::Open,
            ),
            case(
                "RFC1",
                RFC1,
                "9/9",
                "9-9/9-714",
                ["9/0", "3/0", "0/0"],
                none,
                Want::NotSized,
            ),
            // Control: the interval ends below the range.
            case(
                "DMPK",
                DMPK,
                "5/21",
                "5-5/21-49",
                ["8/0", "0/9", "0/0"],
                none,
                Want::Open,
            ),
            case(
                "TCF4",
                DMPK,
                "5/21",
                "5-5/21-49",
                ["8/0", "0/9", "0/0"],
                none,
                Want::Open,
            ),
        ];
        let failed = Case {
            filter: "LowDepth",
            ..case(
                "DAB1",
                DAB1,
                "0/0",
                "0-714/0-714",
                ["0/0", "0/0", "0/0"],
                none,
                Want::NotSized,
            )
        };
        cases.push(failed);
        let mut wrong = Vec::new();
        for c in &cases {
            let id = c.name;
            let record = format!(
                "chr1\t100\t.\tG\t<STR>\t.\t{}\tREPID={id};VARID={id};{}\t\
                 GT:SO:REPCN:REPCI:ADSP:ADFL:ADIR\t0/1:SPANNING/SPANNING:{}:{}:{}\n",
                c.filter,
                c.info,
                c.counts,
                c.ci,
                c.reads.join(":"),
            );
            let reads = c.units.map(|[flanking, in_repeat]| {
                format!(
                    r#"{{"LocusResults": {{"{id}": {{"Variants": {{"{id}": {{"CountsOfFlankingReads": "{flanking}", "CountsOfInrepeatReads": "{in_repeat}"}}}}}}}}}}"#
                )
            });
            let root = summary_in(&record, None, None, reads.as_deref());
            let page = super::super::build("S", &root, None).unwrap();
            if c.want == Want::NotSized {
                let data = val(val(val(&root, "sections"), "expansions"), "data");
                let listed: Vec<String> =
                    array(data, "unsized").unwrap().iter().map(text).collect();
                assert_eq!(listed, [id], "{id} {}", c.ci);
            }
            let closing = list(val(&page, "findings"))
                .iter()
                .filter(|f| string(f, "level") == "act" || truthy(val(f, "close_with_act")))
                .count();
            let row = &list(val(val(val(&page, "veil"), "rows"), "expansions"));
            let row_closed = row.first().is_some_and(truthy);
            let spans = super::super::closable_of(&root);
            let line = format!("{id} {} {}", c.counts, c.ci);
            let search_closed = og_render::index::veil_of(&spans, &line).is_some();
            let told = [&root, &page].map(|v| {
                let text = pycompat::json::dumps(v, &pycompat::json::Dump::default()).unwrap();
                (
                    text.contains(&format!("\"{}\"", c.counts)) || text.contains(c.ci),
                    text.contains(og_summary::repeat_holds::NOT_SIZED),
                )
            });
            let got = match (closing, row_closed, search_closed, told) {
                (1, true, true, [(true, false), (true, false)]) => Some(Want::Closed),
                (0, false, false, [(false, true), (false, true)]) => Some(Want::NotSized),
                (0, false, false, [(true, false), (true, false)]) => Some(Want::Open),
                _ => None,
            };
            if got != Some(c.want) {
                wrong.push(format!(
                    "{id} {} {} {:?} {:?}: {got:?}, not {:?} ({closing} {row_closed} {search_closed} {told:?})",
                    c.counts, c.ci, c.reads, c.units, c.want
                ));
            }
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    }

    /// SCA8 is read from two records: with no read of the CTG one, neither
    /// the size nor a grade is shown.
    #[test]
    fn an_unread_sca8_tract_is_not_sized() {
        let of = |status: &str, reads: &str| {
            let record = |at: &str, info: &str, sample: &str| {
                format!(
                    "chr13\t{at}\t.\tG\t<STR>\t.\tPASS\t{info}\tGT:SO:REPCN:REPCI:ADSP:ADFL:ADIR\t{sample}\n"
                )
            };
            let records = record(
                "70139353",
                "END=70139383;REPID=ATXN8OS;VARID=ATXN8OS_CTA;RU=CTA;STR_STATUS=normal,normal",
                "0/0:SPANNING/SPANNING:10/10:10-10/10-10:9/9:0/0:0/0",
            ) + &record(
                "70139383",
                &format!(
                    "END=70139428;REPID=ATXN8OS;VARID=ATXN8OS;RU=CTG;STR_STATUS={status};STR_NORMAL_MAX=50;STR_PATHOLOGIC_MIN=71"
                ),
                &format!("0/0:SPANNING/SPANNING:0/0:0-714/0-714:{reads}"),
            );
            let root = summary_of_records(&records, None);
            let text = pycompat::json::dumps(&root, &pycompat::json::Dump::default()).unwrap();
            let rows = super::super::findings(&root).unwrap();
            (
                rows.iter().filter(|f| f.closes_with_act()).count(),
                rows.len(),
                text.contains("0-714"),
                text.contains(og_summary::repeat_holds::NOT_SIZED),
            )
        };
        assert_eq!(of("normal,normal", "0/0:0/0:0/0"), (0, 0, false, true));
        // A flanking read of unknown length closes it with a finding.
        assert_eq!(of("normal,normal", "0/0:0/4:0/0"), (1, 1, true, false));
    }

    /// A repeat whose whole count can reach an act range is private, whatever
    /// grade is shown: a tract the bundled catalog counts in part (its Stranger
    /// status is blank or `normal`), a call that did not pass, an interval that
    /// only touches the range, and a chrX repeat held for its sex.
    #[test]
    fn a_repeat_that_can_reach_an_act_range_is_closed_whatever_its_grade() {
        let mut wrong = Vec::new();
        for (locus, small, large, lo, hi, closed) in [
            ("PABPN1", 6, 8, 8, 8, true),
            ("PABPN1", 6, 11, 11, 11, true),
            ("PABPN1", 6, 7, 7, 8, true),
            ("ATXN3", 20, 57, 57, 57, true),
            ("ATXN3", 20, 55, 54, 57, true),
            // Controls: the whole count stays below the act range.
            ("PABPN1", 6, 7, 7, 7, false),
            ("ATXN3", 20, 55, 55, 55, false),
        ] {
            let unit = match locus {
                "PABPN1" => "RU=GCG;REF=6",
                _ => "RU=GCT;REF=11",
            };
            for filter in ["PASS", "LowDepth"] {
                let info = format!("REPID={locus};VARID={locus};{unit};STR_STATUS=normal,normal");
                let (counts, ci) = (
                    format!("{small}/{large}"),
                    format!("{small}-{small}/{lo}-{hi}"),
                );
                let record = repeat_record("chr14\t100", filter, &info, "0/1", &counts, &ci);
                let rows = super::super::findings(&summary_of_records(&record, None)).unwrap();
                let name = format!("{locus} {large} {lo}-{hi} {filter}");
                assert_eq!(rows.len(), 1, "{name}");
                if rows[0].closes_with_act() != closed {
                    wrong.push(format!("{name}: closed={}", !closed));
                }
            }
        }
        // The usual count is held, with no finding to close.
        let info = "REPID=PABPN1;VARID=PABPN1;RU=GCG;REF=6;STR_STATUS=normal";
        let usual = [6, 6].map(|n: u32| n.to_string()).join("/");
        let record = repeat_record("chr14\t100", "PASS", info, "0/0", &usual, "6-6/6-6");
        let rows = super::super::findings(&summary_of_records(&record, None)).unwrap();
        assert!(rows.is_empty());
        // One FMR1 copy counted in a sample whose check reads female.
        for (n, lo, hi, status, closed) in [
            (250, 250, 250, "full_mutation", true),
            (190, 180, 210, "pre_mutation", true),
            (70, 70, 70, "pre_mutation", false),
        ] {
            let info = format!("REPID=FMR1;VARID=FMR1;STR_STATUS={status}");
            let (count, ci) = (n.to_string(), format!("{lo}-{hi}"));
            let record = repeat_record("chrX\t147912050", "PASS", &info, "1", &count, &ci);
            let summary = summary_with_sex(&record, None, Some("female"));
            let rows = super::super::findings(&summary).unwrap();
            assert_eq!(rows.len(), 1, "FMR1 {n}");
            assert_eq!(rows[0].level, "review", "FMR1 {n}: held");
            if rows[0].closes_with_act() != closed {
                wrong.push(format!("FMR1 {n} held: closed={}", !closed));
            }
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    }

    /// A size below the full range is no act result: it stays open.
    #[test]
    fn a_repeat_below_the_full_range_stays_open() {
        for filter in ["PASS", "LowDepth"] {
            let info =
                "REPID=ATXN3;VARID=ATXN3;STR_STATUS=normal,pre_mutation;STR_PATHOLOGIC_MIN=60";
            let counts = [5, 50].map(|n: u32| n.to_string()).join("/");
            let record =
                repeat_record("chr14\t92071010", filter, info, "0/1", &counts, "5-5/50-50");
            let rows = super::super::findings(&summary_of_records(&record, None)).unwrap();
            assert_eq!(rows.len(), 1, "{filter}");
            assert_eq!(rows[0].level, "review");
            assert!(!rows[0].closes_with_act(), "{filter}: {}", rows[0].text);
        }
    }

    /// Two expansion-sized copies of a recessive repeat are private whether or
    /// not the call supports them; one beside a clearly normal copy stays open.
    #[test]
    fn two_expansion_sized_copies_of_a_recessive_repeat_are_closed() {
        let mut wrong = Vec::new();
        for (locus, min) in [("FXN", 56), ("RFC1", 400)] {
            let (n, m) = (min + 5, min + 20);
            let tight = |n: u32| format!("{n}-{n}");
            let wide = |n: u32| format!("{}-{}", min - 20, n + 20);
            for (name, filter, small, small_ci, large_ci, closed) in [
                ("two", "PASS", n, tight(n), tight(m), true),
                ("two", "LowDepth", n, tight(n), tight(m), true),
                ("two", ".", n, tight(n), tight(m), true),
                ("two wide", "PASS", n, wide(n), wide(m), true),
                ("two, one wide", "PASS", n, wide(n), tight(m), true),
                (
                    "second reaches",
                    "PASS",
                    min - 5,
                    wide(min - 5),
                    tight(m),
                    true,
                ),
                (
                    "second reaches",
                    "LowDepth",
                    min - 5,
                    wide(min - 5),
                    tight(m),
                    true,
                ),
                ("one", "PASS", 9, tight(9), tight(m), false),
                ("one", "LowDepth", 9, tight(9), tight(m), false),
                ("one", ".", 9, tight(9), tight(m), false),
                ("one wide", "PASS", 9, tight(9), wide(m), false),
            ] {
                let info = format!(
                    "REPID={locus};VARID={locus};STR_STATUS=full_mutation;STR_PATHOLOGIC_MIN={min}"
                );
                let (counts, ci) = (format!("{small}/{m}"), format!("{small_ci}/{large_ci}"));
                let record = repeat_record("chr1\t100", filter, &info, "1/2", &counts, &ci);
                let rows = super::super::findings(&summary_of_records(&record, None)).unwrap();
                assert_eq!(rows.len(), 1, "{locus} {name} {filter}");
                if rows[0].closes_with_act() != closed {
                    wrong.push(format!("{locus} {name} {filter}: closed={}", !closed));
                }
            }
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    }

    /// AnnotSV produced no classification: the live card says unavailable,
    /// not "." or 0, and makes no finding and no attention flag.
    #[test]
    fn live_sv_card_says_an_absent_classification_is_unavailable() {
        let summary = parse(
            r#""annotsv": {"state": "ok", "data": {"count": null, "consensus": null, "rows": [], "downgraded": [],
            "single_caller": 0, "exon_edge": 0, "exon_edge_checked": true, "common": 0,
            "annotsv_status": "unavailable", "input_svs": 12, "unannotated_svs": 12,
            "unavailable": "AnnotSV gave a class to 0 of 12 SVs; AnnotSV gives a class only to deletions and duplications of 50 bp or more"}}"#,
        );
        let shown = card("structural-variants", &summary).unwrap();
        assert!(
            shown.facts.contains(&strings([
                "AnnotSV class 4 and 5",
                "unavailable (AnnotSV gave a class to 0 of 12 SVs; AnnotSV gives a class only to deletions and duplications of 50 bp or more)"
            ])),
            "{:?}",
            shown.facts
        );
        // No count, so nothing is "not in this count".
        assert!(
            !shown.lines.iter().any(|l| l.contains("not in this count")),
            "{:?}",
            shown.lines
        );
        assert!(!shown.attention);
        assert!(findings_of(&summary).is_empty());
    }

    /// A summary saved before the collector kept AnnotSV's status: the live
    /// card says unavailable with the reason, not 0, as the headline and
    /// both reports do. Control: the same zero with AnnotSV's status that it
    /// classified every SV is a 0.
    #[test]
    fn live_sv_card_says_a_saved_zero_without_a_status_is_unavailable() {
        let data = |status: &str| {
            parse(&format!(
                r#""annotsv": {{"state": "ok", "data": {{"count": 0, "rows": [], "downgraded": [],
                "consensus": "sv_merged/S_sv_consensus.vcf.gz", "consensus_note": null,
                "single_caller": 0, "exon_edge": 0, "exon_edge_checked": true, "common": 0{status}}}}}"#
            ))
        };
        let saved = data("");
        let shown = card("structural-variants", &saved).unwrap();
        let why = format!(
            "unavailable ({})",
            og_summary::collect::group_c::SAVED_WITHOUT_STATUS
        );
        assert!(
            shown
                .facts
                .contains(&strings(["AnnotSV class 4 and 5", why.as_str()])),
            "{:?}",
            shown.facts
        );
        assert!(!shown.attention);
        assert!(findings_of(&saved).is_empty());
        let classified = data(
            r#", "annotsv_status": "classified", "input_svs": 3, "unannotated_svs": 0, "classified_svs": 3"#,
        );
        let shown = card("structural-variants", &classified).unwrap();
        assert!(
            shown
                .facts
                .contains(&strings(["AnnotSV class 4 and 5", "0"])),
            "{:?}",
            shown.facts
        );
    }

    /// AnnotSV classified the SVs but left some without a class: those are
    /// not in the class 4-5 count, and the live card says how many, as both
    /// reports do; none left, no line.
    #[test]
    fn live_sv_card_says_how_many_svs_annotsv_left_unannotated() {
        let data = |left: u32| {
            parse(&format!(
                r#""annotsv": {{"state": "ok", "data": {{"count": 0, "consensus": null, "rows": [], "downgraded": [],
                "single_caller": 0, "exon_edge": 0, "exon_edge_checked": true, "common": 0,
                "annotsv_status": "classified", "input_svs": 12, "unannotated_svs": {left},
                "unavailable": null}}}}"#
            ))
        };
        let shown = card("structural-variants", &data(2)).unwrap();
        assert!(
            shown.lines.contains(
                &"AnnotSV left 2 of 12 SVs unannotated, with no class: not in this count"
                    .to_owned()
            ),
            "{:?}",
            shown.lines
        );
        assert!(
            shown
                .facts
                .contains(&strings(["AnnotSV class 4 and 5", "0"]))
        );
        let none = card("structural-variants", &data(0)).unwrap();
        assert!(
            !none.lines.iter().any(|l| l.contains("unannotated")),
            "{:?}",
            none.lines
        );
    }

    /// SVs AnnotSV annotated without a class (ACMG_class NA) are not in the
    /// class 4-5 count either: the live card counts them with the ones it
    /// left out, as both reports do; every SV with a class, no line.
    #[test]
    fn live_sv_card_counts_svs_annotated_without_a_class() {
        let data = |classified: u32| {
            parse(&format!(
                r#""annotsv": {{"state": "ok", "data": {{"count": 0, "consensus": null, "rows": [], "downgraded": [],
                "single_caller": 0, "exon_edge": 0, "exon_edge_checked": true, "common": 0,
                "annotsv_status": "classified", "input_svs": 5, "unannotated_svs": 1,
                "classified_svs": {classified}, "unavailable": null}}}}"#
            ))
        };
        let shown = card("structural-variants", &data(2)).unwrap();
        assert!(
            shown.lines.contains(
                &"AnnotSV gave no class to 3 of 5 SVs (2 annotated without a class, 1 unannotated): \
                  not in this count"
                    .to_owned()
            ),
            "{:?}",
            shown.lines
        );
        let all = card("structural-variants", &data(5)).unwrap();
        assert!(
            !all.lines.iter().any(|l| l.contains("no class")),
            "{:?}",
            all.lines
        );
    }

    /// An FMR1 allele no read spanned, on a catalog where FMR1 is a plain
    /// Repeat, shows in the live table that a larger expansion cannot be
    /// excluded: with Stranger and when only ExpansionHunter ran. A
    /// RareRepeat catalog gives no note. Collected from step 09's files.
    #[test]
    fn a_live_unspanned_fmr1_allele_on_a_plain_catalog_says_a_larger_expansion_cannot_be_excluded()
    {
        const FMR1: &str = concat!(
            "chrX\t147912049\t.\tC\t<STR30>,<STR150>\t.\tPASS\tREPID=FMR1{status}",
            "\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t",
            "1/2:30/150:30-30/140-160:SPANNING/INREPEAT:12/0:4/0:0/30\n",
        );
        const C9: &str = concat!(
            "chr9\t27573484\t.\tC\t<STR6>,<STR55>\t.\tPASS\tREPID=C9ORF72{status}",
            "\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t",
            "1/2:6/55:6-6/50-60:SPANNING/INREPEAT:12/0:4/0:0/30\n",
        );
        const CATALOG: &str = r#"[{"LocusId": "FMR1", "LocusStructure": "(CGG)*", "ReferenceRegion": "chrX:147912049-147912111", "VariantType": "{kind}"{regions}},
            {"LocusId": "C9ORF72", "LocusStructure": "(CCCCGG)*", "ReferenceRegion": "chr9:27573484-27573546", "VariantType": "{kind}"{regions}}]"#;
        const NOTE: &str = "a larger expansion cannot be excluded";
        let repo = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..");
        for stranger in [true, false] {
            for (kind, regions, noted) in [
                ("Repeat", "", true),
                (
                    "RareRepeat",
                    r#", "OfftargetRegions": ["chr1:1-100"]"#,
                    false,
                ),
            ] {
                let nanos = std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .unwrap()
                    .as_nanos();
                let d = std::env::temp_dir().join(format!(
                    "og-live-str-fragment-{}-{nanos}",
                    std::process::id()
                ));
                let eh = d.join("expansion_hunter");
                std::fs::create_dir_all(&eh).unwrap();
                let (name, status) = if stranger {
                    ("S_eh_stranger.vcf", ";STR_STATUS=normal,pre_mutation")
                } else {
                    ("S_eh.vcf", "")
                };
                let c9_status = if stranger {
                    ";STR_STATUS=normal,full_mutation"
                } else {
                    ""
                };
                let calls = FMR1.replace("{status}", status) + &C9.replace("{status}", c9_status);
                std::fs::write(eh.join(name), calls).unwrap();
                std::fs::write(
                    eh.join("S_eh_catalog.json"),
                    CATALOG
                        .replace("{kind}", kind)
                        .replace("{regions}", regions),
                )
                .unwrap();
                let input = og_summary::collect::Input {
                    sample: "S".to_owned(),
                    sample_dir: d.display().to_string(),
                    declared_sex: None,
                    assets: repo.join("assets").display().to_string(),
                    group: og_summary::collect::Group::All,
                    tables: repo.join("bin").display().to_string(),
                };
                let collected = og_summary::collect::post::collect(&input);
                let _ = std::fs::remove_dir_all(&d);
                let json =
                    pycompat::json::dumps(&collected.unwrap(), &pycompat::json::Dump::default())
                        .unwrap();
                let summary = Summary::parse(&json).unwrap();
                let shown = card("expansions", &summary).unwrap();
                let table = shown.table.unwrap();
                let Value::Array(rows) = val(&table, "rows") else {
                    panic!("{table:?}")
                };
                let row = list(&rows[0]);
                assert_eq!(text(&row[0]), "FMR1");
                let interpretation = text(&row[2]);
                assert_eq!(
                    interpretation.contains(NOTE),
                    noted,
                    "stranger {stranger}, {kind}: {interpretation}"
                );
                assert!(!interpretation.contains("lower bound"), "{interpretation}");
                let c9 = list(&rows[1]);
                assert_eq!(text(&c9[0]), "C9ORF72");
                let note = text(&c9[2]);
                assert_eq!(note.contains(NOTE), noted);
                assert!(!note.contains("a full mutation can read as premutation"));
            }
        }
    }
}
