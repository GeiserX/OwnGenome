//! The quality-control section: mean depth (step 16b), reads kept by the
//! alignment (step 02), the sex measured from the reads by indexcov (step
//! 16) and somalier (step 33) against the declared sex, contamination
//! (VerifyBamID2, step 33), a duplicate or swapped sample, and the
//! sex-chromosome karyotype when a step names one.

use pycompat::json::Value;

use crate::model::{
    Card, Colour, HtmlPart, Inline, Line, Malformed, Section, State, Summary, is_str, num, py,
    py_eq, truthy,
};
use crate::notes::{KARYOTYPE_NOTE, stale_note};
use crate::sections::coverage::{depth_label, depth_note, low_depth_warning, mean_depth};
use crate::sections::pgx::{or_none, or_text};
use crate::text;

/// The four summary keys of the section, in the order their notes show.
pub const KEYS: [&str; 4] = ["coverage", "sex_check", "sample_qc", "read_count"];

/// What somalier says when the declared and the measured sex agree.
pub const SEX_CHECK_AGREE: &str = "declared and measured sex agree";

/// The label for a similarity signal that did not settle identity.
pub const POSSIBLE_MATCH: &str = "Possible match to";
/// A firm match (relatedness 0.9 or more on 1,000 shared sites or more):
/// somalier's sites cannot tell a duplicate or a swap from an identical twin.
pub const GENETIC_MATCH: &str = "Genetic match with";
/// What a firm genetic match can be.
pub const MATCH_CAUSES: &str = "a duplicate, a sample swap or an identical twin";

/// Why a same-person match is only possible when identity was checked on
/// another pair: the two share fewer than og-summary's
/// `MIN_IDENTITY_SITES` genotyped sites (a test keeps the two in step).
pub const THIN_MATCH: &str = "on fewer than 1,000 shared sites";

/// The other samples at the same-person relatedness (`same_person_as`),
/// split into the firm matches and the possible ones, each a list joined
/// with ", " or `None`. With identity uncertain, every match is possible
/// and the identity line says why. Otherwise the matches step 33 names in
/// `possible_same_person_as` (their pair shares too few sites) are
/// possible, shown with [`THIN_MATCH`] after them, and the rest are firm.
pub fn same_person(q: &Section<'_>) -> Result<(Option<String>, Option<String>), Malformed> {
    let listed = |key: &str| -> Result<Vec<String>, Malformed> {
        Ok(match q.get(key)?.filter(|v| truthy(v)) {
            Some(v) => py(v)?
                .split(", ")
                .filter(|p| !p.is_empty())
                .map(str::to_owned)
                .collect(),
            None => Vec::new(),
        })
    };
    let all = listed("same_person_as")?;
    let joined = |v: Vec<String>| (!v.is_empty()).then(|| v.join(", "));
    if identity_uncertainty(q)?.is_some() {
        return Ok((None, joined(all)));
    }
    let thin = listed("possible_same_person_as")?;
    let (possible, firm): (Vec<String>, Vec<String>) =
        all.into_iter().partition(|p| thin.contains(p));
    Ok((
        joined(firm),
        joined(possible).map(|p| format!("{p} ({THIN_MATCH})")),
    ))
}

/// The identity verdict and the producer's reason when identity is uncertain.
pub fn identity_uncertainty(q: &Section<'_>) -> Result<Option<String>, Malformed> {
    if !is_str(q.get("identity")?, "uncertain") {
        return Ok(None);
    }
    Ok(Some(match q.get("identity_reason")? {
        Some(Value::Str(reason)) if !reason.is_empty() => format!("uncertain ({reason})"),
        _ => "uncertain".to_owned(),
    }))
}

/// Whether VerifyBamID2's estimate relies on uncertain evidence.
pub fn contamination_is_uncertain(q: &Section<'_>) -> Result<bool, Malformed> {
    Ok(is_str(q.get("contamination_confidence")?, "uncertain"))
}

/// Step 02's two counts as one line, in both reports.
pub fn read_count_text(d: &Section<'_>) -> Result<String, Malformed> {
    let mut txt = format!(
        "{} reads in, {} primary records in the BAM",
        py(d.need("input_reads")?)?,
        py(d.need("primary_records")?)?
    );
    if is_str(d.get("read_count_check")?, "mismatch") {
        let m = d.need("missing_reads")?;
        let lost = num(Some(m)).ok_or_else(|| {
            Malformed("sections.read_count.data.missing_reads is not a number".into())
        })?;
        txt += &if lost > 0.0 {
            format!(": {} reads missing", py(m)?)
        } else {
            ": more records than reads in".to_owned()
        };
        txt += " (the BAM was kept by the warn setting, see docs/troubleshooting.md)";
    }
    Ok(txt)
}

/// The caveat on a FREEMIX under the warning threshold: VerifyBamID2 models
/// the other person from population allele frequencies, so DNA from a
/// relative reads lower than it is.
pub const RELATIVE_READS_LOW: &str = "a relative's DNA reads lower than it is";

/// FREEMIX with its verdict, as both reports print it.
pub fn freemix_text(q: &Section<'_>) -> Result<String, Malformed> {
    let freemix = q.get("freemix")?;
    let contamination = q.get("contamination")?;
    let warned = is_str(contamination, "warn");
    let uncertainty = if contamination_is_uncertain(q)? {
        Some(match q.get("contamination_confidence_reason")? {
            Some(Value::Str(reason)) if !reason.is_empty() => format!(": {reason}"),
            _ => String::new(),
        })
    } else {
        None
    };
    if is_str(contamination, "ok")
        && let Some(reason) = &uncertainty
    {
        let mut result = "uncertain".to_owned();
        let low = freemix.filter(|v| truthy(v));
        if let Some(value) = low {
            result += &format!(" (FREEMIX {})", py(value)?);
        }
        result += reason;
        if low.is_some() {
            result += &format!("; {RELATIVE_READS_LOW}");
        }
        return Ok(result);
    }
    if is_str(contamination, "not_run") || !freemix.is_some_and(truthy) {
        return Ok("not run".to_owned());
    }
    let freemix = py(freemix.expect("checked above"))?;
    let warn = q.get("freemix_warn_above")?.map_or(Ok(String::new()), py)?;
    let few = if is_str(q.get("verifybamid2_marker_check")?, "skipped") {
        "; too few panel markers had reads for VerifyBamID2's marker check (it needs more than 1,000 and more than a tenth of the panel), so VerifyBamID2 ran without it"
    } else {
        ""
    };
    let mut result = if warned {
        format!("{freemix} (above {warn}: possible contamination, see docs/33-sample-qc.md{few})")
    } else {
        format!("{freemix} (warning above {warn}; {RELATIVE_READS_LOW}{few})")
    };
    if warned && let Some(reason) = uncertainty {
        result += ". The estimate is uncertain";
        result += &reason;
    }
    Ok(result)
}

/// One line per step that names a sex-chromosome karyotype (indexcov, step
/// 16; somalier, step 33). The caller adds [`KARYOTYPE_NOTE`] when there is
/// one.
pub fn karyotype_lines(s: &Summary) -> Result<Vec<String>, Malformed> {
    Ok(karyotype_sources(s)?.into_iter().map(|(_, l)| l).collect())
}

/// [`karyotype_lines`], each with the summary key it was read from.
pub fn karyotype_sources(s: &Summary) -> Result<Vec<(&'static str, String)>, Malformed> {
    let mut out = Vec::new();
    let sc = s.section("sex_check");
    if sc.state.ran()
        && let Some(k) = sc.get("karyotype")?.filter(|v| truthy(v))
    {
        let line = format!(
            "Sex chromosomes: read depth consistent with {}, not a confirmed karyotype (indexcov copy \
             number chrX {}, chrY {})",
            py(k)?,
            or_none(sc.get("cn_chrX")?)?,
            or_none(sc.get("cn_chrY")?)?
        );
        out.push(("sex_check", line));
    }
    let sq = s.section("sample_qc");
    if sq.state.ran()
        && let Some(k) = sq.get("karyotype")?.filter(|v| truthy(v))
    {
        let line = format!(
            "Sex chromosomes: read depth consistent with {}, not a confirmed karyotype (somalier depth \
             over the autosomes chrX {}, chrY {}; one copy reads 0.5)",
            py(k)?,
            or_none(sq.get("x_depth_ratio")?)?,
            or_none(sq.get("y_depth_ratio")?)?
        );
        out.push(("sample_qc", line));
    }
    Ok(out)
}

/// Why step 16 did not check the sex: the BAM is no whole genome with even
/// coverage (`assessed` is false). Its `unknown` is then no mismatch. `None`
/// too for a summary written before the field was there.
pub fn sex_not_assessed(sc: &Section) -> Result<Option<String>, Malformed> {
    match sc.get("assessed")? {
        Some(Value::Bool(false)) if sc.state.ran() => sex_reason(sc).map(Some),
        _ => Ok(None),
    }
}

/// Why step 16 read neither sex from a whole genome, as for 45,X or 47,XXY.
/// This `unknown` is a finding. `None` for a summary without `assessed`.
pub fn sex_fits_neither(sc: &Section) -> Result<Option<String>, Malformed> {
    match sc.get("assessed")? {
        Some(Value::Bool(true)) if sc.state.ran() && is_str(sc.get("inferred_sex")?, "unknown") => {
            sex_reason(sc).map(Some)
        }
        _ => Ok(None),
    }
}

fn sex_reason(sc: &Section) -> Result<String, Malformed> {
    or_text(
        sc.get("reason")?.filter(|v| truthy(v)),
        "no reason was recorded",
    )
}

/// What no step names. First, one chrX with a chrY in part of the cells (step
/// 16, `chry_reduced`): the sex reads male, and why chrY is low is open.
/// Or one chrX with about two chrY (`chry_two`): [`karyotype_lines`] names
/// 47,XYY, and this line says what the steps that use the sex did.
/// Then what step 33 could not name: its depth ratios point to a sex-chromosome
/// pattern, but too few of somalier's chrY sites had reads to read chrY's
/// copy number (`karyotype_sparse_y`), so nothing is named.
pub fn karyotype_limit_lines(s: &Summary) -> Result<Vec<String>, Malformed> {
    let mut out = Vec::new();
    let sc = s.section("sex_check");
    if sc.state.ran() && sc.get("chry_reduced")?.is_some_and(truthy) {
        out.push(format!(
            "Sex chromosomes: one chrX and less than one chrY (indexcov copy number chrX {}, chrY \
             {}). This can be loss of Y in blood cells, common with age. A 45,X/46,XY mosaic is \
             not excluded by this",
            or_none(sc.get("cn_chrX")?)?,
            or_none(sc.get("cn_chrY")?)?
        ));
    }
    if sc.state.ran() && sc.get("chry_two")?.is_some_and(truthy) {
        out.push(format!(
            "Sex chromosomes: one chrX and about two chrY (indexcov copy number chrX {}, chrY {}). \
             This fits 47,XYY, and only a karyotype can confirm it. The steps that use the sex go \
             on as male. The Y haplogroup and Y-STR steps have not been checked on data with two \
             chrY: if the two copies differ, a Y-STR value can be wrong",
            or_none(sc.get("cn_chrX")?)?,
            or_none(sc.get("cn_chrY")?)?
        ));
    }
    let sq = s.section("sample_qc");
    if !(sq.state.ran() && sq.get("karyotype_sparse_y")?.is_some_and(truthy)) {
        return Ok(out);
    }
    let sites = match sq.get("y_sites")? {
        Some(v) if truthy(v) => py(v)?,
        _ => "no count of".to_owned(),
    };
    out.push(format!(
        "Sex chromosomes: no pattern named from somalier's depth: {sites} of its chrY sites had \
         reads (7 or more each), and 11 are needed to read chrY's copy number (chrX {}, chrY {}; \
         one copy reads 0.5)",
        or_none(sq.get("x_depth_ratio")?)?,
        or_none(sq.get("y_depth_ratio")?)?
    ));
    Ok(out)
}

/// The label of the line of results kept from an older release.
pub const INPUTS_UNKNOWN: &str = "Inputs unknown";

/// The steps whose result stays although nobody can check what it was made
/// from, in one line, or `None` when there is none: those that lack their BAM
/// (`kept_without_bam`) and those OwnGenome 1.0 made (`inputs_unknown`).
fn inputs_unknown(s: &Summary) -> Result<Option<String>, Malformed> {
    let named = |key: &str| -> Result<Option<String>, Malformed> {
        let Some(Value::Array(steps)) = s.get(key).filter(|v| truthy(v)) else {
            return Ok(None);
        };
        let names = steps.iter().map(py).collect::<Result<Vec<_>, _>>()?;
        let word = if names.len() == 1 { "step" } else { "steps" };
        Ok(Some(format!("{word} {}", names.join(", "))))
    };
    let mut parts = Vec::new();
    if let Some(steps) = named("kept_without_bam")? {
        parts.push(format!(
            "{steps}: kept from an earlier run, because the BAM is not there any more"
        ));
    }
    if let Some(steps) = named("inputs_unknown")? {
        parts.push(format!(
            "{steps}: kept from OwnGenome 1.0, which did not record the content of the reference"
        ));
    }
    if parts.is_empty() {
        return Ok(None);
    }
    Ok(Some(format!(
        "{}. The output of run-all.sh has the command that makes them again",
        parts.join("; ")
    )))
}

/// One line that names every section of the summary with a file from an
/// earlier run: each says which one under its own title.
fn older_line(s: &Summary) -> Result<Option<String>, Malformed> {
    let titles = s
        .sections()
        .iter()
        .filter(|sec| sec.older)
        .map(|sec| py(sec.title))
        .collect::<Result<Vec<_>, _>>()?;
    Ok((!titles.is_empty()).then(|| {
        format!(
            "{} (each section names the files): {}",
            og_summary::collect::older::LEAD,
            titles.join("; ")
        )
    }))
}

/// The text report's block, when any of its four keys is in the summary, or a
/// result was kept from an older release.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let secs = KEYS.map(|k| s.section(k));
    let [_, sexc, sqc, rdc] = secs;
    let unknown = inputs_unknown(s)?;
    let older = older_line(s)?;
    if unknown.is_none() && older.is_none() && secs.iter().all(|x| x.state == State::Missing) {
        return Ok(Vec::new());
    }
    let mut w = vec!["## Quality control".to_owned(), "---".to_owned()];
    // The fault-new-since-text-qc control drops the keys the badge looks at.
    let since_keys: &[&str] = if cfg!(feature = "fault-new-since-text-qc") {
        &[]
    } else {
        &KEYS
    };
    if let Some(line) = text::new_since(s, since_keys)? {
        w.push(line);
    }
    for sec in &secs {
        let note = stale_note(sec)?;
        if !note.is_empty() {
            w.push(format!("  [{}: {note}]", py(sec.title)?));
        }
    }
    w.extend(older.map(|line| format!("  [{line}]")));
    let label = depth_label(s)?;
    w.push(match mean_depth(s)? {
        Some(md) => format!("  {label}: {md}"),
        None => format!("  {label}: not available"),
    });
    if let Some(warning) = low_depth_warning(s)? {
        w.push(format!("  ** {warning} **"));
    }
    if rdc.state.ran() {
        let flag = if is_str(rdc.get("read_count_check")?, "mismatch") {
            "  ** READS LOST IN ALIGNMENT **"
        } else {
            ""
        };
        w.push(format!("  Alignment: {}{flag}", read_count_text(&rdc)?));
    }
    let inferred = sexc.get("inferred_sex")?.filter(|v| truthy(v));
    let declared = Some(s.need2("run", "declared_sex")?).filter(|v| truthy(v));
    w.push(format!(
        "  Inferred sex: {}",
        or_text(inferred, "not available")?
    ));
    let unchecked = sex_not_assessed(&sexc)?;
    if let Some(why) = &unchecked {
        w.push(format!("    not checked: {why}"));
    } else if let Some(why) = sex_fits_neither(&sexc)? {
        w.push(format!("    why: {why}"));
    }
    let clash = match (inferred, declared) {
        (Some(i), Some(d)) if unchecked.is_none() && !py_eq(i, d) => {
            "  ** DOES NOT MATCH the inferred sex **"
        }
        _ => "",
    };
    w.push(format!(
        "  Declared sex: {}{clash}",
        or_text(declared, "not declared")?
    ));
    if sqc.state.ran() {
        let check = sqc.get("sex_check")?;
        let tail = if is_str(check, "mismatch") {
            "  ** DOES NOT MATCH the declared sex **".to_owned()
        } else if is_str(check, "ok") {
            format!(" ({SEX_CHECK_AGREE})")
        } else {
            String::new()
        };
        w.push(format!(
            "  Sex from the reads (somalier): {}{tail}",
            or_none(sqc.get("inferred_sex")?)?
        ));
        if is_str(check, "not_checked") {
            w.push(format!(
                "    not checked: {}",
                or_none(sqc.get("sex_check_reason")?)?
            ));
        }
        w.push(format!(
            "  Contamination (VerifyBamID2 FREEMIX): {}",
            freemix_text(&sqc)?
        ));
        if let Some(result) = identity_uncertainty(&sqc)? {
            w.push(format!("  Sample identity: {result}"));
        }
        let (firm, possible) = same_person(&sqc)?;
        if let Some(p) = firm {
            w.push(format!("  ** {GENETIC_MATCH}: {p} ({MATCH_CAUSES}) **"));
        }
        if let Some(p) = possible {
            w.push(format!("  {POSSIBLE_MATCH}: {p}"));
        }
    }
    let kl = karyotype_lines(s)?;
    let karyotype = !kl.is_empty();
    w.extend(kl.into_iter().map(|l| format!("  {l}")));
    if karyotype {
        w.push(format!("  {KARYOTYPE_NOTE}"));
    }
    w.extend(
        karyotype_limit_lines(s)?
            .into_iter()
            .map(|l| format!("  {l}")),
    );
    if let Some(line) = unknown {
        w.push(format!("  {INPUTS_UNKNOWN}: {line}"));
    }
    w.push(format!("  {}", depth_note(s)?));
    w.push(String::new());
    Ok(w)
}

fn stat(label: &str, value: Inline) -> Line {
    Line::Stat(label.to_owned(), value)
}

fn badge(text: String, colour: Colour) -> Inline {
    Inline::Badge(text, colour)
}

/// The HTML report's card. It is always there, so a run with none of the
/// four steps still says what it could not measure.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let [cov, sexc, sqc, rdc] = KEYS.map(|k| s.section(k));
    let inferred = sexc.get("inferred_sex")?.filter(|v| truthy(v));
    let declared = Some(s.need2("run", "declared_sex")?).filter(|v| truthy(v));
    let unchecked = sex_not_assessed(&sexc)?;
    let neither = sex_fits_neither(&sexc)?;
    let sex = match (inferred, declared) {
        (Some(i), _) if unchecked.is_some() => badge(py(i)?, Colour::Gray),
        (Some(i), _) if neither.is_some() => badge(py(i)?, Colour::Red),
        (Some(i), Some(d)) => badge(
            py(i)?,
            if py_eq(i, d) {
                Colour::Green
            } else {
                Colour::Red
            },
        ),
        _ => Inline::Text(or_text(inferred, "not available")?),
    };
    let mut body = vec![
        stat(
            depth_label(s)?,
            match (mean_depth(s)?, low_depth_warning(s)?) {
                (Some(md), Some(_)) => badge(md, Colour::Yellow),
                (md, _) => Inline::Text(md.unwrap_or_else(|| "not available".to_owned())),
            },
        ),
        stat("Inferred sex (indexcov)", sex),
    ];
    if let Some(why) = unchecked {
        body.push(stat("Sex not checked (indexcov)", Inline::Quiet(why)));
    } else if let Some(why) = neither {
        body.push(stat(
            "Why the sex is unknown (indexcov)",
            Inline::Quiet(why),
        ));
    }
    body.push(stat(
        "Declared sex",
        Inline::Text(or_text(declared, "not declared")?),
    ));
    if rdc.state.ran() {
        let colour = if is_str(rdc.get("read_count_check")?, "ok") {
            Colour::Green
        } else {
            Colour::Red
        };
        body.insert(
            1,
            stat(
                "Reads kept by alignment",
                badge(read_count_text(&rdc)?, colour),
            ),
        );
    }
    if let Some(warning) = low_depth_warning(s)? {
        body.insert(1, stat("Low depth", Inline::Text(warning)));
    }
    if sqc.state.ran() {
        let check = sqc.get("sex_check")?;
        let colour = if is_str(check, "ok") {
            Colour::Green
        } else if is_str(check, "mismatch") {
            Colour::Red
        } else {
            Colour::Gray
        };
        let said = sqc.get("inferred_sex")?.map_or(Ok("unknown".into()), py)?;
        body.push(stat("Sex from the reads (somalier)", badge(said, colour)));
        if is_str(check, "not_checked") {
            let why = sqc.get("sex_check_reason")?.map_or(Ok(String::new()), py)?;
            body.push(stat("Not checked", Inline::Quiet(why)));
        }
        let contamination = sqc.get("contamination")?;
        let colour = if contamination_is_uncertain(&sqc)? || is_str(contamination, "warn") {
            Colour::Yellow
        } else if is_str(contamination, "ok") {
            Colour::Green
        } else {
            Colour::Gray
        };
        body.push(stat(
            "Contamination (FREEMIX)",
            badge(freemix_text(&sqc)?, colour),
        ));
        if let Some(result) = identity_uncertainty(&sqc)? {
            body.push(stat("Sample identity", badge(result, Colour::Yellow)));
        }
        let (firm, possible) = same_person(&sqc)?;
        if let Some(p) = firm {
            body.push(stat(
                GENETIC_MATCH,
                badge(format!("{p} ({MATCH_CAUSES})"), Colour::Red),
            ));
        }
        if let Some(p) = possible {
            body.push(stat(POSSIBLE_MATCH, badge(p, Colour::Yellow)));
        }
    } else {
        body.push(stat(
            "Identity and contamination (step 33)",
            badge("Not run".to_owned(), Colour::Gray),
        ));
    }
    let mut caveats = Vec::new();
    for line in karyotype_lines(s)? {
        let named = line.split_once(": ").map_or("", |(_, b)| b).to_owned();
        body.push(stat("Sex chromosomes", badge(named, Colour::Red)));
        if caveats.is_empty() {
            caveats.push(KARYOTYPE_NOTE);
        }
    }
    for line in karyotype_limit_lines(s)? {
        let why = line.split_once(": ").map_or("", |(_, b)| b).to_owned();
        body.push(stat("Sex chromosomes", badge(why, Colour::Gray)));
    }
    if let Some(line) = inputs_unknown(s)? {
        body.push(stat(INPUTS_UNKNOWN, badge(line, Colour::Yellow)));
    }
    caveats.push(depth_note(s)?);
    let mut stale = Vec::new();
    for sec in [&cov, &sexc, &sqc, &rdc] {
        let note = stale_note(sec)?;
        if !note.is_empty() {
            stale.push(format!("{}: {note}", py(sec.title)?));
        }
    }
    stale.extend(older_line(s)?);
    Ok(HtmlPart {
        cards: vec![Card {
            title: "Quality Control".to_owned(),
            caveats,
            stale,
            body,
            ..Card::default()
        }],
        files: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    //! From step 33's own table to both reports: a same-person relatedness
    //! on too few shared sites reads as a possible match, in yellow, even
    //! when another pair of the run makes identity `checked`; a pair
    //! compared on enough sites stays the same person, in red.
    use crate::model::Summary;
    use crate::{html, text};
    use og_summary::qc::{FREEMIX_WARN, Inputs, table};

    const SAMPLES: &str = "#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\t\
original_pedigree_sex\tgt_depth_mean\tn_hom_ref\tn_het\tn_hom_alt\tp_middling_ab\t\
X_depth_mean\tX_n\tX_hom_ref\tX_het\tX_hom_alt\tY_depth_mean\tY_n\n\
S\tS\t-9\t-9\t1\t-9\t-9\t30.0\t5000\t6000\t4000\t0.010\t15.0\t39\t0\t0\t39\t14.0\t5\n";

    /// The keys of the table the QC card reads for identity.
    const KEYS: [&str; 4] = [
        "identity",
        "identity_reason",
        "same_person_as",
        "possible_same_person_as",
    ];

    /// Step 33's table for S with these pairs, as summary.json's
    /// `sample_qc` data, and both reports of that summary.
    fn reports(tag: &str, pairs: &str) -> [String; 2] {
        let d = std::env::temp_dir().join(format!("og-render-thin-{}-{tag}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let (sp, pp) = (d.join("s.samples.tsv"), d.join("s.pairs.tsv"));
        std::fs::write(&sp, SAMPLES).unwrap();
        std::fs::write(&pp, pairs).unwrap();
        let rows = table(&Inputs {
            sample: "S",
            samples_tsv: sp.to_str().unwrap(),
            pairs_tsv: pp.to_str(),
            freemix_warn: FREEMIX_WARN,
            ..Inputs::default()
        })
        .unwrap();
        let _ = std::fs::remove_dir_all(&d);
        let data = rows
            .iter()
            .filter(|(k, _)| KEYS.contains(k))
            .map(|(k, v)| format!("\"{k}\": \"{v}\""))
            .collect::<Vec<_>>()
            .join(", ");
        let summary = Summary::parse(&format!(
            r#"{{"sample": "S", "generated_utc": "2026-01-02 03:04 UTC",
                "run": {{"started_utc": null, "declared_sex": "male"}},
                "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
                "cyp2d6": null, "manifest": [], "not_run": [], "not_assessed": [],
                "sections": {{"sample_qc": {{"state": "ok", "data": {{{data}}}}}}}}}"#
        ))
        .unwrap();
        [
            text::report(&summary).unwrap(),
            html::report(&summary).unwrap(),
        ]
    }

    #[test]
    fn results_nobody_can_check_are_one_line_in_both_reports() {
        let both = |kept: &str| {
            let summary = Summary::parse(&format!(
                r#"{{"sample": "S", "generated_utc": "2026-01-02 03:04 UTC",
                    "run": {{"started_utc": null, "declared_sex": "male"}},
                    "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
                    "cyp2d6": null, "manifest": [], "not_run": [], "not_assessed": [],{kept}
                    "sections": {{}}}}"#
            ))
            .unwrap();
            [
                text::report(&summary).unwrap(),
                html::report(&summary).unwrap(),
            ]
        };
        for report in both(r#" "inputs_unknown": ["03a (GATK HaplotypeCaller)", "03d (Octopus)"],"#)
        {
            assert_eq!(report.matches("Inputs unknown").count(), 1, "{report}");
            assert!(
                report.contains(
                    "steps 03a (GATK HaplotypeCaller), 03d (Octopus): kept from OwnGenome 1.0"
                ),
                "{report}"
            );
        }
        for report in both(
            r#" "inputs_unknown": ["03a (GATK HaplotypeCaller)"], "kept_without_bam": ["16b", "29"],"#,
        ) {
            assert_eq!(report.matches("Inputs unknown").count(), 1, "{report}");
            for want in [
                "steps 16b, 29: kept from an earlier run",
                "step 03a (GATK HaplotypeCaller): kept from OwnGenome 1.0",
            ] {
                assert!(report.contains(want), "{report}");
            }
        }
        for report in both("") {
            assert!(!report.contains("Inputs unknown"), "{report}");
        }
    }

    fn stat(label: &str, colour: &str, value: &str) -> String {
        format!(
            r#"<span class="label">{label}</span><span class="value"><span class="badge badge-{colour}">{value}<"#
        )
    }

    #[test]
    fn a_thin_pair_is_a_possible_match_beside_a_well_compared_one() {
        // T: the same person on 12,000 shared sites; U: 0.97 on 300; V:
        // unrelated on 15,000. T and V make identity `checked`.
        let [txt, page] = reports(
            "mixed",
            "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\n\
             S\tT\t0.99\t0\t300\t12000\nU\tS\t0.97\t0\t300\t300\nS\tV\t0.1\t9\t300\t15000\n",
        );
        assert!(
            txt.contains("  ** Genetic match with: T (0.99) (a duplicate, a sample swap or an identical twin) **\n"),
            "{txt}"
        );
        assert!(
            txt.contains("  Possible match to: U (0.97) (on fewer than 1,000 shared sites)\n"),
            "{txt}"
        );
        assert!(!txt.contains("Sample identity"), "{txt}");
        assert!(
            page.contains(&stat(
                "Genetic match with",
                "red",
                "T (0.99) (a duplicate, a sample swap or an identical twin)"
            )),
            "{page}"
        );
        assert!(
            page.contains(&stat(
                "Possible match to",
                "yellow",
                "U (0.97) (on fewer than 1,000 shared sites)"
            )),
            "{page}"
        );
        for report in [&txt, &page] {
            assert!(!report.contains("U (0.97), "), "U is never firm: {report}");
            assert!(!report.contains("T (0.99), U"), "U is never firm: {report}");
        }
    }

    #[test]
    fn well_compared_pairs_stay_the_same_person_in_red() {
        let [txt, page] = reports(
            "firm",
            "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\n\
             S\tT\t0.99\t0\t300\t12000\nU\tS\t0.95\t0\t300\t1000\n",
        );
        assert!(
            txt.contains(
                "  ** Genetic match with: T (0.99), U (0.95) (a duplicate, a sample swap or an identical twin) **\n"
            ),
            "{txt}"
        );
        assert!(!txt.contains("Possible match to"), "{txt}");
        assert!(
            page.contains(&stat(
                "Genetic match with",
                "red",
                "T (0.99), U (0.95) (a duplicate, a sample swap or an identical twin)"
            )),
            "{page}"
        );
        assert!(!page.contains("Possible match to"), "{page}");
    }

    #[test]
    fn thin_pairs_alone_are_possible_matches_with_identity_uncertain() {
        // No pair shares enough: identity is uncertain and its line says
        // why, so the match carries no second reason.
        let [txt, page] = reports(
            "uncertain",
            "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\nU\tS\t0.97\t0\t300\t300\n",
        );
        assert!(txt.contains("  Sample identity: uncertain ("), "{txt}");
        assert!(txt.contains("  Possible match to: U (0.97)\n"), "{txt}");
        let identity = stat("Sample identity", "yellow", "uncertain (");
        assert!(page.contains(identity.trim_end_matches('<')), "{page}");
        assert!(
            page.contains(&stat("Possible match to", "yellow", "U (0.97)")),
            "{page}"
        );
        for report in [&txt, &page] {
            assert!(!report.contains("Genetic match with"), "{report}");
        }
    }

    #[test]
    fn a_clean_unrelated_pair_does_not_read_as_a_ruled_out_swap() {
        // S and V: unrelated on 15,000 shared sites, so identity is
        // `checked` and nothing is flagged. Had their labels been exchanged
        // (both the same sex), the table would read the same, so neither
        // report may say the checks catch a swap.
        let [txt, page] = reports(
            "unrelated",
            "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\nS\tV\t0.1\t9\t300\t15000\n",
        );
        for report in [&txt, &page] {
            assert!(!report.contains(super::GENETIC_MATCH), "{report}");
            assert!(!report.contains("Possible match to"), "{report}");
            assert!(!report.contains("catch a swapped"), "{report}");
            assert!(
                report.contains("a swap with someone of the same sex passes them"),
                "{report}"
            );
        }
        // The exome note carries the same sentence.
        for note in [
            crate::notes::COVERAGE_NOTE,
            crate::notes::COVERAGE_ON_TARGET_NOTE,
        ] {
            assert!(!note.contains("catch a swapped"), "{note}");
            assert!(
                note.contains("a swap with someone of the same sex passes them"),
                "{note}"
            );
        }
    }

    #[test]
    fn the_thin_match_note_names_the_identity_floor() {
        assert_eq!(og_summary::qc::MIN_IDENTITY_SITES, 1000);
        assert_eq!(super::THIN_MATCH, "on fewer than 1,000 shared sites");
    }
}
