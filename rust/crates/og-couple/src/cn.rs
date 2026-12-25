//! The carrier deletion alleles and a male partner's AZF regions, from step
//! 35's interval table (`<id>_cn_intervals.tsv`), with step 18's CNVpytor
//! calls as their cross-check.

use crate::files::{each_line, each_record, info_get, int, is_digits};
use crate::findings::Finding;
use crate::list::CarrierList;
use og_io::Utf8;
use og_pedigree::Die;
use og_steps::sv::add_callers::{MAX_EVAL, MAX_Q0};
use og_summary::collect::acmg::words;
use std::collections::HashMap;

/// The rows of `bin/cn_loci.tsv` the screen reads, with their names here.
const CN_ALLELES: [(&str, &str); 5] = [
    (
        "GJB6_D13S1830",
        "GJB6-CRYL1 deletion (del(GJB6-D13S1830) or the nested del(GJB6-D13S1854); depth cannot tell them apart, a breakpoint test names the allele)",
    ),
    ("CFTR_dele2_3", "CFTRdele2,3"),
    ("HBB_exon3_del", "HBB exon 3 deletion"),
    ("HBB_619bp_del", "HBB 619 bp deletion"),
    ("HBD_HBB_Sicilian_del", "Sicilian (delta-beta)0 deletion"),
];
/// The genes each allele is a change of, as the list names them
/// (the GJB6-CRYL1 deletion is a DFNB1 allele beside GJB2 changes).
const CN_ALLELE_GENES: [(&str, &[&str], &[&str]); 3] = [
    ("GJB2/GJB6 (DFNB1)", &["GJB2", "GJB6"], &["GJB6_D13S1830"]),
    ("CFTR", &["CFTR"], &["CFTR_dele2_3"]),
    (
        "HBB",
        &["HBB"],
        &["HBB_exon3_del", "HBB_619bp_del", "HBD_HBB_Sicilian_del"],
    ),
];
/// The dominant skin conditions of GJB2 and GJB6: gene, OMIM number, and the
/// names ClinVar and MedGen give them, as [`words`] reads them. One changed
/// copy causes each, so none is the recessive hearing loss (DFNB1) of the
/// GJB6-CRYL1 deletion. Sources: Richard 2002, PMC447609 (148210); van Geel
/// 2002, PMID 12072059 (602540 has the same GJB2 change as 148210);
/// Maestrini 1999, PMID 10369869 (124500); MedGen C1835672 (148350) and
/// C0266004 (149200); GeneReviews, PMID 20301379 (129500). The dominant
/// hearing losses DFNA3A and DFNA3B are left out: they are hearing loss too.
const DOMINANT_SKIN: [(&str, &str, &[&str]); 6] = [
    (
        "GJB2",
        "OMIM:148210",
        &[
            "senter syndrome",
            "kid syndrome",
            "keratitis ichthyosis deafness syndrome",
            "keratitis ichthyosis deafness syndrome autosomal dominant",
            "autosomal dominant keratitis ichthyosis hearing loss syndrome",
        ],
    ),
    (
        "GJB2",
        "OMIM:602540",
        &[
            "ichthyosis hystrix like with hearing loss",
            "ichthyosis hystrix like with deafness",
            "hystrix like ichthyosis with deafness",
            "hid syndrome",
        ],
    ),
    (
        "GJB2",
        "OMIM:124500",
        &[
            "mutilating keratoderma",
            "mutilating keratoderma of vohwinkel",
        ],
    ),
    (
        "GJB2",
        "OMIM:148350",
        &[
            "palmoplantar keratoderma with deafness syndrome",
            "palmoplantar keratoderma deafness syndrome",
            "keratoderma palmoplantar with deafness",
        ],
    ),
    (
        "GJB2",
        "OMIM:149200",
        &[
            "knuckle pads leukonychia sensorineural deafness palmoplantar hyperkeratosis syndrome",
            "knuckle pads deafness and leukonychia syndrome",
            "bart pumphrey syndrome",
        ],
    ),
    (
        "GJB6",
        "OMIM:129500",
        &[
            "hidrotic ectodermal dysplasia syndrome",
            "clouston syndrome",
        ],
    ),
];

/// Whether ClinVar names a finding for one of [`DOMINANT_SKIN`] and for no
/// other condition. A finding without a condition, or with a name not listed,
/// is never taken as another condition.
fn dominant_skin(f: &Finding) -> bool {
    f.condition.as_ref().is_some_and(|c| {
        let name = words(&c.name);
        DOMINANT_SKIN.iter().any(|(gene, id, names)| {
            *gene == f.gene && (names.contains(&name.as_str()) || c.ids.iter().any(|x| x == id))
        })
    })
}

/// The HBB rows overlap (the exon 3 and 619 bp rows share 487 bp, and the
/// Sicilian row covers both), so one deletion can lower more than one of
/// them: with two or more present, depth does not name the allele.
const HBB_LOCI: [&str; 3] = ["HBB_exon3_del", "HBB_619bp_del", "HBD_HBB_Sicilian_del"];
const HBB_SIGNAL: &str = "HBB deletion signal";
const HBB_UNRESOLVED: &str = "these rows overlap, so read depth does not say which deletion this is or whether there is more than one";

/// The present HBB rows of a partner, by name with their depth call, when
/// two or more are present (one deletion signal, its allele not resolved).
fn hbb_rows(iv: &Intervals) -> Option<Vec<(&'static str, String)>> {
    let names: HashMap<&str, &str> = CN_ALLELES.iter().copied().collect();
    let rows: Vec<(&'static str, String)> = HBB_LOCI
        .iter()
        .filter_map(|x| {
            let (st, text) = state(iv.get(*x));
            (st == State::Present).then(|| (names[x], text))
        })
        .collect();
    (rows.len() >= 2).then_some(rows)
}

/// Named as deletions, so present reads as "the deletion is there".
const CN_AZF: [(&str, &str); 3] = [
    ("AZFa", "AZFa deletion"),
    ("AZFb", "AZFb deletion"),
    (
        "AZFc_DAZ",
        "AZFc (DAZ copies; a complete AZFc deletion leaves none, gr/gr and b2/b3 leave two of four)",
    ),
];
/// What a DAZ count under four means, as the sample report reads it
/// (`og_render::sections::cn_intervals::azfc_reading`): no copy is the
/// pattern of a complete AZFc deletion; one to three is a reduced count,
/// possibly a partial deletion, a modest risk factor whose effect differs
/// between populations (Krausz 2024, PMID 37674303).
const AZFC_NONE: &str = "no DAZ copy: the pattern of a complete AZFc deletion, a known cause of azoospermia or severe oligozoospermia; read depth does not give the breakpoints; unconfirmed";
const AZFC_REDUCED: &str = "a reduced DAZ count: possibly a partial AZFc deletion (gr/gr or b2/b3), which read depth cannot tell apart; such a partial deletion is a modest risk factor whose effect differs between populations and Y lineages, not a cause of infertility by itself, and DAZ copy number also varies between Y lineages";
/// Step 18 calls on 1 kb bins, so a deletion shorter than two bins is one
/// it cannot see: its silence there is no evidence. A CNVpytor deletion
/// counts for a row when it covers half of the row's span or more.
const CNV_MIN_SPAN: i64 = 2000;

/// One row of the interval table, by column name.
pub type Row = HashMap<String, String>;
/// The interval table: rows by locus, a later row over an earlier one.
pub type Intervals = HashMap<String, Row>;
/// Whether a CNVpytor deletion passes the quality screen step 05 and step
/// 22 apply (`og_steps::sv::add_callers`): FILTER PASS, e-value
/// (`pytorP1`) under [`MAX_EVAL`] and MAPQ 0 share (`pytorQ0`) under
/// [`MAX_Q0`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CnvQuality {
    Pass,
    Fail,
    /// `pytorP1` or `pytorQ0` is missing, or `pytorQ0` is negative
    /// (CNVpytor's -1 when it cannot compute it): the call cannot be judged.
    Unknown,
}

/// Step 18's deletions: (chrom, 0-based start, end, quality).
pub type Deletions = Vec<(String, i64, i64, CnvQuality)>;

/// Reads step 35's interval table.
pub fn read_intervals(path: &str) -> Result<Intervals, Die> {
    let mut head: Option<Vec<String>> = None;
    let mut out = Intervals::new();
    each_line(path, Utf8::Replace, |line| {
        if pycompat::text::strip(line, None).is_empty() {
            return Ok(());
        }
        let c: Vec<&str> = line.split('\t').collect();
        let Some(h) = &head else {
            let want = ["locus", "name", "chrom", "start", "end", "status"];
            let has = |k: &str| c.contains(&k);
            if c.len() < want.len()
                || c[..want.len()] != want
                || !["copies", "expected", "change", "reason"]
                    .iter()
                    .all(|k| has(k))
            {
                return Err(Die::one(format!(
                    "{path}: not step 35's interval table (og cn intervals)"
                )));
            }
            head = Some(c.iter().map(|s| (*s).to_owned()).collect());
            return Ok(());
        };
        if c.len() == h.len() {
            let row: Row = h
                .iter()
                .cloned()
                .zip(c.iter().map(|s| (*s).to_owned()))
                .collect();
            out.insert(c[0].to_owned(), row);
        }
        Ok(())
    })?;
    if head.is_none() {
        return Err(Die::one(format!(
            "{path}: not step 35's interval table (og cn intervals)"
        )));
    }
    Ok(out)
}

/// The deletions in step 18's CNVpytor VCF, each with its quality.
pub fn cnvpytor_deletions(path: &str) -> Result<Deletions, Die> {
    let mut out = Vec::new();
    each_record(path, |r| {
        if r.len() < 8 {
            return Ok(());
        }
        let kind = info_get(r[7], "SVTYPE")
            .filter(|k| !k.is_empty())
            .unwrap_or_else(|| r[4].trim_matches(['<', '>']));
        let end = info_get(r[7], "END").unwrap_or("");
        if kind != "DEL" || !is_digits(end) {
            return Ok(());
        }
        // CNVpytor writes a q0 of -1 when it cannot compute the share of
        // MAPQ 0 reads (`root.py`, `get_q0`), so a negative one is missing.
        let number = |k: &str| info_get(r[7], k).and_then(|v| v.parse::<f64>().ok());
        let q0 = number("pytorQ0").filter(|q| *q >= 0.0);
        let quality = if !matches!(r[6], "PASS" | "." | "") {
            CnvQuality::Fail
        } else {
            match (number("pytorP1"), q0) {
                (Some(e), Some(q0)) if e < MAX_EVAL && q0 < MAX_Q0 => CnvQuality::Pass,
                (Some(_), Some(_)) => CnvQuality::Fail,
                _ => CnvQuality::Unknown,
            }
        };
        out.push((
            r[0].to_owned(),
            int(r[1], path)? - 1,
            int(end, path)?,
            quality,
        ));
        Ok(())
    })?;
    Ok(out)
}

/// What a row says about its deletion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum State {
    Present,
    Absent,
    NotAssessable,
}

impl State {
    fn word(self) -> &'static str {
        match self {
            State::Present => "present",
            State::Absent => "absent",
            State::NotAssessable => "not assessable",
        }
    }
}

fn cell<'a>(row: &'a Row, k: &str) -> &'a str {
    row.get(k).map_or("", String::as_str)
}

/// The state of a row and its depth call in words.
fn state(row: Option<&Row>) -> (State, String) {
    let Some(row) = row else {
        return (
            State::NotAssessable,
            "no row in step 35's interval table".to_owned(),
        );
    };
    if cell(row, "status") != "called" {
        return (
            State::NotAssessable,
            format!("{} ({})", cell(row, "status"), cell(row, "reason")),
        );
    }
    let text = format!(
        "{} of {} copies",
        cell(row, "copies"),
        cell(row, "expected")
    );
    match cell(row, "change") {
        "deletion" => (State::Present, text),
        "no change" => (State::Absent, text),
        other => (State::NotAssessable, format!("{text}, {other}")),
    }
}

/// The CNVpytor cross-check of a row when it disagrees with the depth call.
/// Only a deletion that passes CNVpytor's quality screen counts; one that
/// cannot be judged (no `pytorP1` or `pytorQ0`) leaves the cross-check
/// unavailable.
fn cnv_note(row: Option<&Row>, dels: Option<&Deletions>) -> Result<&'static str, Die> {
    let (Some(row), Some(dels)) = (row, dels) else {
        return Ok("");
    };
    let what = "step 35's interval table";
    let (s, e) = (int(cell(row, "start"), what)?, int(cell(row, "end"), what)?);
    let chrom = cell(row, "chrom");
    let over = |q: CnvQuality| {
        dels.iter()
            .any(|(c, ds, de, dq)| *dq == q && c == chrom && 2 * (e.min(*de) - s.max(*ds)) >= e - s)
    };
    let (hit, unknown) = (over(CnvQuality::Pass), over(CnvQuality::Unknown));
    Ok(match state(Some(row)).0 {
        State::Present | State::Absent if !hit && unknown => {
            "CNVpytor (step 18) cross-check unavailable here: its deletion call has no pytorP1 or pytorQ0 to judge it by"
        }
        State::Present if !hit && e - s >= CNV_MIN_SPAN && over(CnvQuality::Fail) => {
            "CNVpytor (step 18) calls no deletion here that passes its quality screen"
        }
        State::Present if !hit && e - s >= CNV_MIN_SPAN => {
            "CNVpytor (step 18) calls no deletion here"
        }
        State::Absent if hit => "CNVpytor (step 18) calls a deletion here",
        _ => "",
    })
}

/// What a present AZF deletion means for the couple's children (EAA/EMQN
/// 2023 best practice guidelines on Y-chromosomal microdeletions).
pub const AZF_SONS: &str = "a Y chromosome deletion passes from a father to every son, also to sons \
conceived with assisted reproduction (ICSI), and the sons are expected to have the same deletion and \
impaired sperm production; daughters do not inherit it. Talk to a genetic counsellor about this before \
fertility treatment.";

/// The report lines of a partner's carrier deletion alleles and AZF regions.
/// `conflict` says why the genetic sex is unresolved, when it is.
pub fn lines(
    s: &str,
    sex: Option<&str>,
    conflict: Option<&str>,
    intervals: &Intervals,
    dels: Option<&Deletions>,
) -> Result<Vec<String>, Die> {
    let mut out = Vec::new();
    let azf: &[(&str, &str)] = if sex == Some("male") { &CN_AZF } else { &[] };
    let hbb = hbb_rows(intervals);
    let mut hbb_done = false;
    let mut azf_present = false;
    for (locus, name) in CN_ALLELES.iter().chain(azf) {
        let r = intervals.get(*locus);
        if let Some(rows) = &hbb
            && HBB_LOCI.contains(locus)
            && state(r).0 == State::Present
        {
            if !hbb_done {
                hbb_done = true;
                let mut notes = String::new();
                for x in HBB_LOCI {
                    let note = cnv_note(intervals.get(x), dels)?;
                    if state(intervals.get(x)).0 == State::Present && !note.is_empty() {
                        let n = CN_ALLELES
                            .iter()
                            .find(|(l, _)| *l == x)
                            .map_or(x, |(_, n)| *n);
                        notes += &format!("; {n}: {note}");
                    }
                }
                let calls: Vec<String> =
                    rows.iter().map(|(n, t)| format!("{n} row, {t}")).collect();
                out.push(format!(
                    "- {s}, {HBB_SIGNAL}: **present** (read depth, step 35: {}; {HBB_UNRESOLVED}){notes}",
                    calls.join("; ")
                ));
            }
            continue;
        }
        let (st, text) = state(r);
        let note = cnv_note(r, dels)?;
        let note = if note.is_empty() {
            String::new()
        } else {
            format!("; {note}")
        };
        // A DAZ count of one to three is not an AZFc deletion: only none is
        // its pattern.
        let (word, reading) = match (st, *locus) {
            (State::Present, "AZFc_DAZ") if r.is_some_and(|r| cell(r, "copies") == "0") => {
                ("present", format!("; {AZFC_NONE}"))
            }
            (State::Present, "AZFc_DAZ") => ("reduced", format!("; {AZFC_REDUCED}")),
            _ => (st.word(), String::new()),
        };
        // A reduced DAZ count is not said to pass impaired sperm production
        // on: it is not a cause of infertility by itself.
        azf_present |= word == State::Present.word() && CN_AZF.iter().any(|(l, _)| l == locus);
        out.push(format!(
            "- {s}, {name}: **{word}** (read depth, step 35: {text}){reading}{note}"
        ));
    }
    if azf_present {
        out.push(format!("- {s}, AZF: {AZF_SONS}"));
    }
    // A partner of unknown sex may be a man whose AZF regions were skipped:
    // not assessed, not "not applicable".
    match sex {
        _ if conflict.is_some() => out.push(format!(
            "- {s}, AZF regions: not assessed (the genetic sex is unresolved: {})",
            conflict.unwrap_or_default()
        )),
        Some("male") => {}
        Some("female") => out.push(format!(
            "- {s}, AZF regions: not applicable (no Y chromosome)"
        )),
        _ => out.push(format!(
            "- {s}, AZF regions: not assessed (sex unknown: set it in the pedigree or samplesheet \
             to read the AZF rows)"
        )),
    }
    Ok(out)
}

/// A gene where both partners carry a change once the read-depth alleles count.
pub struct SharedCn {
    pub label: &'static str,
    /// Held for a clinical review: not said to be a possible shared risk.
    pub held: bool,
    /// What each partner carries, and what has to come next.
    pub text: String,
}

/// The genes where both partners carry a change once the read-depth alleles
/// count: one has a present allele and the other a present allele or a
/// finding in the same gene. The gene table leaves these alleles out, so
/// without this a couple who both carry CFTRdele2,3 would read as sharing
/// nothing. A gene the list leaves out is no shared risk here either. A pair
/// is held for review when every finding of the partner without the deletion
/// is a [`dominant_skin`] one, which does not add to the recessive allele, or
/// an allele that always needs a review ([`Finding::review_allele`]). What one
/// changed copy of such an allele can do is said beside every pair that has
/// one, also when another finding makes the pair a possible shared risk.
pub fn shared(
    a: &str,
    b: &str,
    intervals: &HashMap<String, Intervals>,
    found: &HashMap<String, Vec<Finding>>,
    list: &CarrierList,
) -> Vec<SharedCn> {
    let names: HashMap<&str, &str> = CN_ALLELES.iter().copied().collect();
    let mut out = Vec::new();
    let empty = Intervals::new();
    for (label, genes, loci) in CN_ALLELE_GENES {
        if !genes.iter().any(|g| list.contains(g)) {
            continue;
        }
        let mut have: HashMap<&str, String> = HashMap::new();
        let mut by_depth = false;
        let mut held = None;
        let mut reviewed = Vec::new();
        for s in [a, b] {
            let iv = intervals.get(s).unwrap_or(&empty);
            let mut parts: Vec<String> = match hbb_rows(iv).filter(|_| label == "HBB") {
                Some(rows) => {
                    let calls: Vec<String> =
                        rows.iter().map(|(n, t)| format!("{n} row, {t}")).collect();
                    vec![format!(
                        "{HBB_SIGNAL} present (read depth, step 35: {}; {HBB_UNRESOLVED})",
                        calls.join("; ")
                    )]
                }
                None => loci
                    .iter()
                    .filter_map(|x| {
                        let (st, text) = state(iv.get(*x));
                        (st == State::Present)
                            .then(|| format!("{} present (read depth, step 35: {text})", names[x]))
                    })
                    .collect(),
            };
            by_depth |= !parts.is_empty();
            let hits: Vec<&Finding> = found
                .get(s)
                .into_iter()
                .flatten()
                .filter(|f| genes.contains(&f.gene.as_str()))
                .collect();
            if hits.iter().any(|f| f.review_allele) {
                reviewed.push(format!(
                    "{s} has GJB2 p.Arg75Trp, which ClinVar lists for dominant and recessive conditions: one \
                     changed copy of it can cause hearing loss with a skin condition"
                ));
            }
            if parts.is_empty()
                && !hits.is_empty()
                && hits.iter().all(|f| f.review_allele || dominant_skin(f))
            {
                held = Some(s);
            }
            parts.extend(hits.iter().map(|f| f.text.clone()));
            if !parts.is_empty() {
                have.insert(s, parts.join("; "));
            }
        }
        if have.len() < 2 || !by_depth {
            continue;
        }
        let reviewed = reviewed.join("; ");
        let text = if let Some(who) = held {
            let why = if reviewed.is_empty() {
                format!(
                    "ClinVar lists the finding of {who} for a dominant condition, which one changed copy can \
                     cause, and not for the recessive hearing loss of the read-depth allele"
                )
            } else {
                reviewed
            };
            format!(
                "**{label}**: {a}: {}; {b}: {}. Condition-specific review: {why}. This screen cannot tell whether the two together also cause hearing loss in a \
                 child. A clinical review of the finding and a clinical test of the read-depth allele have to come \
                 before the chance for a child can be given.",
                have[a], have[b]
            )
        } else {
            format!(
                "**{label}**: {a}: {}; {b}: {}. Both partners may carry a change in {label}: the gene table does not \
                 count read-depth alleles, so a clinical test has to confirm them before the chance for a child can \
                 be given.{}",
                have[a],
                have[b],
                if reviewed.is_empty() {
                    String::new()
                } else {
                    format!(
                        " Separately, {reviewed}, so that change needs a clinical review of its own."
                    )
                }
            )
        };
        out.push(SharedCn {
            label,
            held: held.is_some(),
            text,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(locus: &str, status: &str, copies: &str, expected: &str, change: &str) -> (String, Row) {
        let cells = [
            ("locus", locus),
            ("name", locus),
            ("chrom", "chrY"),
            ("start", "100"),
            ("end", "200000"),
            ("status", status),
            ("copies", copies),
            ("expected", expected),
            ("change", change),
            ("reason", "."),
        ];
        (
            locus.to_owned(),
            cells
                .iter()
                .map(|(k, v)| ((*k).to_owned(), (*v).to_owned()))
                .collect(),
        )
    }

    #[test]
    fn only_a_present_azf_deletion_says_every_son_inherits_it() {
        let normal: Intervals = [
            row("AZFa", "called", "1", "1", "no change"),
            row("AZFb", "called", "1", "1", "no change"),
            row("AZFc_DAZ", "called", "4", "4", "no change"),
        ]
        .into_iter()
        .collect();
        let out = lines("M", Some("male"), None, &normal, None).unwrap();
        assert!(!out.iter().any(|l| l.contains("every son")), "{out:?}");

        // One to three DAZ copies: possibly a partial deletion, not a cause of
        // infertility by itself.
        let mut reduced = normal.clone();
        reduced.extend([row("AZFc_DAZ", "called", "2", "4", "deletion")]);
        let out = lines("M", Some("male"), None, &reduced, None).unwrap();
        assert!(out.iter().any(|l| l.contains("**reduced**")), "{out:?}");
        assert!(!out.iter().any(|l| l.contains("every son")), "{out:?}");

        let mut deleted = normal.clone();
        deleted.extend([row("AZFc_DAZ", "called", "0", "4", "deletion")]);
        let out = lines("M", Some("male"), None, &deleted, None).unwrap();
        assert_eq!(
            out.iter().filter(|l| l.contains("every son")).count(),
            1,
            "{out:?}"
        );
        assert!(out.contains(&format!("- M, AZF: {AZF_SONS}")), "{out:?}");
        assert!(AZF_SONS.contains("daughters do not inherit it"));
    }
}
