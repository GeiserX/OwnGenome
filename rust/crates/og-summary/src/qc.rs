//! `og qc sample`: step 33's verdict for one sample, `qc/<id>_sample_qc.tsv`.
//!
//! Is this sample the person it is said to be, and is anyone else's DNA in
//! it (docs/33-sample-qc.md)? It reads somalier relate's `samples.tsv` (the
//! sex it infers from chrX and chrY) and `pairs.tsv` (relatedness to the
//! other samples of the run), and VerifyBamID2's `.selfSM` (FREEMIX, the
//! share of reads that look like another person's).
//!
//! - somalier's own chrX rule is applied again ([`x_sex`]): more than 10
//!   chrX sites, heterozygous over homozygous-ALT under 0.05 is male, over
//!   0.4 female, and under 6% of sites with a middling allele balance.
//! - With the declared sex as its pedigree, somalier starts its sex column
//!   from that sex; a pedigree sex the reads did not confirm is not a call.
//! - `-2` (chrX looks female and chrY depth is above 0.4 copies, somalier's
//!   rule: `2 * Y_depth_mean / gt_depth_mean > 0.4`, the `y_depth_ratio` row
//!   over 0.2) is reported even with no declared sex. Less chrY than that
//!   leaves somalier's sex at 2, so a little chrY signal is not flagged.
//! - FREEMIX above `--freemix-warn` (default 0.03) warns.
//! - A relatedness of 0.9 or more is the same person (a duplicate or a swap),
//!   listed in `same_person_as`. A pair that shares fewer than
//!   [`MIN_IDENTITY_SITES`] genotyped sites (or an unknown number) is only a
//!   possible match. With identity `uncertain` that holds for every match;
//!   with identity `checked` through another pair, such a match is named
//!   again in `possible_same_person_as`, and the reports show it as one.
//! - FREEMIX is `uncertain` when VerifyBamID2 skipped its marker check or
//!   kept fewer than [`MIN_CONTAMINATION_MARKERS`] markers.
//! - Identity is `uncertain` below [`MIN_IDENTITY_SITES`] informative sites,
//!   and `not_checked` when no other sample was there to compare with.
//!
//! The table is `key\tvalue` with 25 rows in a fixed order, plus
//! `possible_same_person_as` right after `same_person_as` when identity is
//! `checked` and it has a name; `og qc sex-loss` appends its `mosaic_*`
//! rows afterwards. Each row is echoed on stdout as `  key: value`.

use crate::args::{self, Kind, Opt};
use crate::{basename, finish, float, text_lines, trunc, write_file};
use pycompat::fmt::{fixed, general};
use pycompat::text::lower;
use std::collections::HashMap;
use std::io::Write;

/// VerifyBamID2's FREEMIX above this is reported as possible contamination.
pub const FREEMIX_WARN: f64 = 0.03;
/// somalier relatedness at or above this: the same person.
pub const SAME_PERSON: f64 = 0.9;
/// Informative sites (genotyped by somalier, or shared by a pair) below
/// which identity is `uncertain`: about one in 18 of somalier's 17,766
/// sites. A whole genome at 30x genotypes most of them; a sliced, targeted
/// or very shallow BAM falls below the floor.
pub const MIN_IDENTITY_SITES: i128 = 1000;
/// Markers VerifyBamID2 kept below which FREEMIX is `uncertain`: five times
/// the 1,000 its own marker check asks for, and half of the 10% of the
/// 100,000-marker panel that check also asks for.
pub const MIN_CONTAMINATION_MARKERS: u64 = 5000;
/// Mean depth (step 16b) under which the reports warn that small-variant
/// calls lose accuracy (docs/16b-mosdepth.md). A warning, not a pass or
/// fail cutoff: clinical genomes aim for 30x. An exome's mean in the
/// summary is already the mean over its capture regions, never the
/// genome-wide mean ([`crate::collect::sections::Coverage::read`]).
pub const LOW_DEPTH_WARN: f64 = 15.0;

/// The mean depth when it is under [`LOW_DEPTH_WARN`].
pub fn low_depth(mean_depth: Option<f64>) -> Option<f64> {
    mean_depth.filter(|d| *d < LOW_DEPTH_WARN)
}

/// Mean depth under which no gene counts as read by it (og facts), when the
/// summary names no other floor.
pub const GENE_DEPTH: f64 = 10.0;

/// The mean depth with one decimal. One under [`GENE_DEPTH`] or
/// [`LOW_DEPTH_WARN`] never reads as that limit: 9.96 reads 9.9, not 10.0,
/// and 14.96 reads 14.9, not 15.0.
pub fn depth_text(depth: f64) -> String {
    let limit = if depth < GENE_DEPTH {
        GENE_DEPTH
    } else {
        LOW_DEPTH_WARN
    };
    pycompat::fmt::fixed_below(depth, 1, limit)
}

const USAGE: &str =
    "usage: og qc sample --sample S --somalier-samples F [--somalier-pairs F] [--somalier-id ID]
                    [--selfsm F] [--declared-sex {male,female,}] [--freemix-warn X]
                    [--marker-check {passed,skipped,}] [--verifybamid2-markers N]
                    --out F
";

const OPTS: &[Opt] = &[
    Opt("--sample", Kind::Value, true),
    Opt("--somalier-samples", Kind::Value, true),
    Opt("--somalier-pairs", Kind::Value, false),
    Opt("--somalier-id", Kind::Value, false),
    Opt("--selfsm", Kind::Value, false),
    Opt(
        "--declared-sex",
        Kind::Choice(&["male", "female", ""]),
        false,
    ),
    Opt("--freemix-warn", Kind::Value, false),
    Opt(
        "--marker-check",
        Kind::Choice(&["passed", "skipped", ""]),
        false,
    ),
    Opt("--verifybamid2-markers", Kind::Value, false),
    Opt("--out", Kind::Value, true),
];

/// A sex somalier or the declaration names.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sex {
    Male,
    Female,
}

impl Sex {
    fn word(self) -> &'static str {
        match self {
            Sex::Male => "male",
            Sex::Female => "female",
        }
    }

    fn from_word(s: &str) -> Option<Sex> {
        match s {
            "male" => Some(Sex::Male),
            "female" => Some(Sex::Female),
            _ => None,
        }
    }
}

/// One row of a somalier or VerifyBamID2 table: column to cell. A header
/// that starts with `#` loses it on its first column only.
pub type Row = HashMap<String, String>;

/// The rows of a tab-separated file whose header may start with `#`. Blank
/// lines are skipped; a row shorter than the header lacks the last columns.
pub fn read_rows(path: &str) -> Result<Vec<Row>, String> {
    let mut lines = text_lines(path)?;
    let mut head: Option<Vec<String>> = None;
    let mut rows = Vec::new();
    for line in &mut lines {
        let line = line.map_err(|e| format!("{path}: {e}"))?;
        if pycompat::text::strip(&line, None).is_empty() {
            continue;
        }
        let cells: Vec<&str> = line.split('\t').collect();
        match &head {
            None => {
                let mut h: Vec<String> = cells.iter().map(|c| (*c).to_owned()).collect();
                h[0] = h[0].trim_start_matches('#').to_owned();
                head = Some(h);
            }
            Some(h) => rows.push(
                h.iter()
                    .zip(&cells)
                    .map(|(k, v)| (k.clone(), (*v).to_owned()))
                    .collect(),
            ),
        }
    }
    Ok(rows)
}

/// `num(x)`: a number, or nothing for a missing cell, text that is not a
/// number, and NaN.
fn num(x: Option<&str>) -> Option<f64> {
    x.and_then(|s| float(s).ok()).filter(|v| !v.is_nan())
}

fn cell<'a>(r: &'a Row, k: &str) -> Option<&'a str> {
    r.get(k).map(String::as_str)
}

/// The sex somalier's own rule calls from chrX (relate --infer,
/// `add_parents_and_check_sex`), or nothing when it cannot tell.
pub fn x_sex(row: &Row) -> Option<Sex> {
    let (n, het, hom) = (
        num(cell(row, "X_n"))?,
        num(cell(row, "X_het"))?,
        num(cell(row, "X_hom_alt"))?,
    );
    // A missing column passes (older somalier); a value that is not a
    // number (nan from 0/0) fails, as somalier's own `< 0.06` does. The
    // rule is shared with `og family check`'s sex check.
    let middling = cell(row, "p_middling_ab").map(|raw| num(Some(raw)));
    og_steps::family::chrx_sex(n, het, hom, middling).and_then(Sex::from_word)
}

/// somalier's chrY depth: its mean depth at the chrY sites it genotyped,
/// over the mean depth at all its sites, and the count of those sites.
struct ChrY {
    ratio: Option<f64>,
    sites: Option<f64>,
}

impl ChrY {
    /// The chrY sites somalier needs, as for chrX (more than 10).
    const SITES: f64 = 10.0;
    /// A full chrY dosage: somalier's own "apparent Y" line is 2 x the
    /// ratio above 0.4. One copy of chrY gives about 0.5.
    const PRESENT: f64 = 0.2;
    /// Little or no chrY depth.
    const ABSENT: f64 = 0.05;

    fn of(gt: Option<f64>, y_depth: Option<f64>, sites: Option<f64>) -> ChrY {
        let ratio = match (gt, y_depth) {
            (Some(g), Some(d)) if g != 0.0 => Some(d / g),
            _ => None,
        };
        ChrY { ratio, sites }
    }

    fn present(&self) -> bool {
        self.sites.is_some_and(|n| n > Self::SITES) && self.ratio.is_some_and(|r| r > Self::PRESENT)
    }

    fn depth(&self) -> String {
        format!(
            "{} of the depth at {} chrY sites",
            self.ratio
                .map_or_else(|| "no depth".to_owned(), |r| fixed(r, 2)),
            self.sites.map_or(0, |n| n as i64)
        )
    }

    /// What the chrY depth adds to a chrX that could not tell, when it goes
    /// against the declared sex: never a call of its own.
    fn against(&self, declared: Sex) -> String {
        let (Some(ratio), Some(sites)) = (self.ratio, self.sites) else {
            return String::new();
        };
        match declared {
            Sex::Male if sites == 0.0 || ratio < Self::ABSENT => format!(
                "; chrY has little or no depth ({}) although declared male: on a genome this can mean 45,X, X/XY mosaicism, an extreme loss of Y or a sample swap, and an exome may not capture chrY, so chrY depth alone is not a call",
                self.depth()
            ),
            Sex::Female if ratio > Self::PRESENT => format!(
                "; chrY has reads ({}) although declared female, on too few sites to call the sex from",
                self.depth()
            ),
            _ => String::new(),
        }
    }
}

/// The inputs of the verdict.
#[derive(Debug, Default)]
pub struct Inputs<'a> {
    pub sample: &'a str,
    pub samples_tsv: &'a str,
    pub selfsm: Option<&'a str>,
    pub pairs_tsv: Option<&'a str>,
    pub declared: Option<Sex>,
    pub freemix_warn: f64,
    pub somalier_id: Option<&'a str>,
    pub marker_check: &'a str,
    /// The markers VerifyBamID2 kept (its log's "N SNP markers remained
    /// after sanity check"), when known.
    pub markers: Option<u64>,
}

/// The sex check: its word in the table and the reason.
#[derive(Debug, PartialEq, Eq)]
enum SexCheck {
    Ok,
    Mismatch,
    NotChecked,
}

impl SexCheck {
    fn word(&self) -> &'static str {
        match self {
            SexCheck::Ok => "ok",
            SexCheck::Mismatch => "mismatch",
            SexCheck::NotChecked => "not_checked",
        }
    }
}

/// FREEMIX at four decimals, or at more when four would put it on the
/// other side of the cutoff than the contamination verdict, so the number
/// shown never contradicts the flag next to it.
fn freemix_digits(f: f64, warn: f64) -> String {
    (4..=12)
        .map(|p| fixed(f, p))
        .find(|s| s.parse::<f64>().map_or(true, |r| (r > warn) == (f > warn)))
        .unwrap_or_else(|| f.to_string())
}

/// The verdict for one sample, as ordered (key, value) rows.
pub fn table(i: &Inputs) -> Result<Vec<(&'static str, String)>, String> {
    let sid = i.somalier_id.filter(|s| !s.is_empty()).unwrap_or(i.sample);
    let rows = read_rows(i.samples_tsv)?;
    let Some(row) = rows.iter().find(|r| cell(r, "sample_id") == Some(sid)) else {
        let names: Vec<&str> = rows
            .iter()
            .map(|r| cell(r, "sample_id").unwrap_or("?"))
            .collect();
        let names = if names.is_empty() {
            "none".to_owned()
        } else {
            names.join(", ")
        };
        return Err(format!(
            "{} has no row for sample '{sid}' (it has: {names})",
            basename(i.samples_tsv)
        ));
    };
    let sex_col = cell(row, "sex").unwrap_or("");
    let mut inferred = match sex_col {
        "1" => Some(Sex::Male),
        "2" => Some(Sex::Female),
        _ => None,
    };
    // With the declared sex as its pedigree (--ped), somalier starts its sex
    // column from that sex and overwrites it only when the reads tell, so
    // the pedigree's sex left standing is not a call.
    let ped = Sex::from_word(&lower(cell(row, "original_pedigree_sex").unwrap_or("")));
    let x_says = ped.and_then(|_| x_sex(row));
    if ped.is_some() && inferred == ped && x_says != ped {
        inferred = None;
    }
    let x_and_y = sex_col == "-2" && (ped.is_none() || x_says == Some(Sex::Female));
    // chrY depth is the other half of the check: when chrX cannot tell, a
    // full chrY dosage over enough sites still calls a male.
    let gt = num(cell(row, "gt_depth_mean"));
    let y = ChrY::of(gt, num(cell(row, "Y_depth_mean")), num(cell(row, "Y_n")));
    let from_y = !x_and_y && inferred.is_none() && i.declared.is_some() && y.present();
    if from_y {
        inferred = Some(Sex::Male);
    }
    let inferred_word = inferred.map_or("unknown", Sex::word);
    let (check, why) = if x_and_y {
        (
            SexCheck::NotChecked,
            "chrX is heterozygous like a female sample and chrY depth is above 0.4 copies, somalier's rule: a sex-chromosome aneuploidy or a mixed sample".to_owned(),
        )
    } else if let Some(declared) = i.declared {
        match inferred {
            None => (
                SexCheck::NotChecked,
                format!(
                    "somalier could not tell the sex from {} chrX sites (it needs more than 10 with reads, and allele balances that look like one person){}",
                    cell(row, "X_n").unwrap_or("0"),
                    y.against(declared)
                ),
            ),
            Some(s) => (
                if s == declared {
                    SexCheck::Ok
                } else {
                    SexCheck::Mismatch
                },
                if from_y {
                    format!(
                        "declared {}, the reads say male from chrY depth only ({}): chrX could not tell",
                        declared.word(),
                        y.depth()
                    )
                } else {
                    format!("declared {}, somalier infers {}", declared.word(), s.word())
                },
            ),
        }
    } else {
        (SexCheck::NotChecked, "no declared sex".to_owned())
    };
    let ratio = |k: &str| match (gt, num(cell(row, k))) {
        (Some(g), Some(d)) if g != 0.0 => fixed(d / g, 2),
        _ => String::new(),
    };
    let mut sites: i128 = 0;
    for k in ["n_hom_ref", "n_het", "n_hom_alt"] {
        if let Some(v) = num(cell(row, k)) {
            sites += trunc(v).map_err(|e| {
                format!(
                    "{}: {k} of '{sid}' is not a count: {e}",
                    basename(i.samples_tsv)
                )
            })?;
        }
    }
    let raw = |k: &str| cell(row, k).unwrap_or("").to_owned();
    let mut out = vec![
        ("sample", i.sample.to_owned()),
        ("somalier_id", sid.to_owned()),
        ("declared_sex", i.declared.map_or("", Sex::word).to_owned()),
        ("inferred_sex", inferred_word.to_owned()),
        ("sex_check", check.word().to_owned()),
        ("sex_check_reason", why),
        ("sites_genotyped", sites.to_string()),
        ("depth_at_sites", raw("gt_depth_mean")),
        ("x_sites", raw("X_n")),
        ("x_het", raw("X_het")),
        ("x_hom_alt", raw("X_hom_alt")),
        ("x_depth_ratio", ratio("X_depth_mean")),
        ("y_sites", raw("Y_n")),
        ("y_depth_ratio", ratio("Y_depth_mean")),
    ];
    let (mut freemix, mut status, mut markers) = (None, "not_run", String::new());
    if let Some(selfsm) = i.selfsm.filter(|s| !s.is_empty()) {
        let sm = read_rows(selfsm)?;
        freemix = sm.first().and_then(|r| num(cell(r, "FREEMIX")));
        let Some(f) = freemix else {
            return Err(format!("{} has no FREEMIX value", basename(selfsm)));
        };
        status = if f > i.freemix_warn { "warn" } else { "ok" };
        // #SNPS of the selfSM is the size of the panel, not the markers with reads.
        markers = sm
            .first()
            .and_then(|r| cell(r, "#SNPS"))
            .unwrap_or("")
            .to_owned();
    }
    out.extend([
        (
            "freemix",
            freemix.map_or_else(String::new, |f| freemix_digits(f, i.freemix_warn)),
        ),
        ("freemix_warn_above", general(i.freemix_warn, 6)),
        ("contamination", status.to_owned()),
        ("panel_markers", markers),
        ("verifybamid2_marker_check", i.marker_check.to_owned()),
    ]);
    // Every other sample at the same-person relatedness, and those of them
    // that share too few sites for that to be more than a possible match.
    let (mut same, mut possible) = (Vec::new(), Vec::new());
    // Other samples compared on enough shared sites, and on too few.
    let (mut compared, mut thin) = (0usize, 0usize);
    // Of the thin ones, those with no heterozygous call at the shared sites.
    let mut no_het_pairs = 0usize;
    if let Some(pairs) = i.pairs_tsv.filter(|s| !s.is_empty()) {
        for r in read_rows(pairs)? {
            let (a, b) = (cell(&r, "sample_a"), cell(&r, "sample_b"));
            let rel = num(cell(&r, "relatedness"));
            if (a == Some(sid) || b == Some(sid)) && a != b {
                // `n`: the sites both samples have a genotype at. A pair
                // with fewer, with no `n` column, or with no relatedness
                // (nan: they share no site) is no comparison. Nor is one
                // with no heterozygous call in either sample at those sites
                // (`hets_ab` 0): somalier divides by that count, raised to
                // 1, and writes a relatedness from no information.
                let no_hets = num(cell(&r, "hets_ab")).is_some_and(|h| h <= 0.0);
                let enough = match (rel, num(cell(&r, "n"))) {
                    (Some(_), Some(n)) => n >= MIN_IDENTITY_SITES as f64 && !no_hets,
                    _ => false,
                };
                if enough {
                    compared += 1;
                } else {
                    thin += 1;
                    no_het_pairs += usize::from(no_hets);
                }
                if let Some(rel) = rel.filter(|&x| x >= SAME_PERSON) {
                    let other = if a == Some(sid) { b } else { a };
                    let named = format!("{} ({})", other.unwrap_or("None"), fixed(rel, 2));
                    if !enough {
                        possible.push(named.clone());
                    }
                    same.push(named);
                }
            }
        }
    }
    let (identity, identity_why) = identity(sites, compared, thin, no_het_pairs);
    out.push(("same_person_as", same.join(", ")));
    // With identity uncertain its row already says every match rests on
    // too few sites. With identity checked through another pair, this row
    // names the matches that do; only then and only when there is one, so
    // the table of any other run keeps its 25 rows.
    if identity == "checked" && !possible.is_empty() {
        out.push(("possible_same_person_as", possible.join(", ")));
    }
    let (confidence, confidence_why) = contamination_confidence(freemix, i.marker_check, i.markers);
    out.extend([
        (
            "verifybamid2_markers",
            i.markers.map_or_else(String::new, |m| m.to_string()),
        ),
        ("contamination_confidence", confidence.to_owned()),
        ("contamination_confidence_reason", confidence_why),
        ("identity", identity.to_owned()),
        ("identity_reason", identity_why),
    ]);
    Ok(out)
}

/// How far FREEMIX can be trusted: `ok`, `uncertain`, or nothing when
/// VerifyBamID2 did not run; and why.
fn contamination_confidence(
    freemix: Option<f64>,
    marker_check: &str,
    markers: Option<u64>,
) -> (&'static str, String) {
    let floor = MIN_CONTAMINATION_MARKERS;
    if freemix.is_none() {
        return ("", String::new());
    }
    match (marker_check, markers) {
        // VerifyBamID2 keeps its check only for more than 1,000 markers
        // that are also more than a tenth of the panel, so on the
        // 100,000-marker panel a skipped check can follow a count above
        // the floor: the reason names the check's rule, not the floor.
        ("skipped", Some(m)) => (
            "uncertain",
            format!(
                "VerifyBamID2 skipped its marker check: its first run kept {m} markers, too few for that check (more than 1,000 and more than a tenth of the panel), so FREEMIX is a rough estimate"
            ),
        ),
        ("skipped", None) => (
            "uncertain",
            "VerifyBamID2 skipped its marker check: too few markers had reads (it needs more than 1,000 and more than a tenth of the panel)".to_owned(),
        ),
        (_, Some(m)) if m < floor => (
            "uncertain",
            format!(
                "FREEMIX rests on {m} markers; a firm estimate needs {}",
                thousands(floor)
            ),
        ),
        (_, Some(m)) => ("ok", format!("FREEMIX rests on {m} markers")),
        ("passed", None) => ("ok", "VerifyBamID2's marker check passed".to_owned()),
        (_, None) => (
            "uncertain",
            "the number of markers FREEMIX rests on is not known".to_owned(),
        ),
    }
}

/// Whether the reads were checked against another sample: `checked`,
/// `uncertain` (too few informative sites) or `not_checked` (nothing to
/// compare with); and why. `compared` counts the other samples of the
/// run with at least [`MIN_IDENTITY_SITES`] shared sites, `thin` the
/// others (fewer, unknown, or no relatedness), `no_hets` those of the thin
/// ones with no heterozygous call in either sample at the shared sites.
fn identity(sites: i128, compared: usize, thin: usize, no_hets: usize) -> (&'static str, String) {
    let floor = thousands(MIN_IDENTITY_SITES as u64);
    if sites < MIN_IDENTITY_SITES {
        return (
            "uncertain",
            format!(
                "somalier genotyped {sites} sites; telling one person from another needs {floor}"
            ),
        );
    }
    if compared > 0 {
        let s = if compared == 1 { "" } else { "s" };
        return (
            "checked",
            format!(
                "compared with {compared} other sample{s} of the run on {floor} or more shared sites"
            ),
        );
    }
    if thin > 0 {
        let hets = if no_hets > 0 {
            " with a heterozygous call among them"
        } else {
            ""
        };
        return (
            "uncertain",
            format!(
                "no other sample of the run is known to share {floor} or more genotyped sites with this one{hets}"
            ),
        );
    }
    (
        "not_checked",
        "no other sample in the somalier run to compare with: the sex check is the only identity check".to_owned(),
    )
}

/// `n` with a comma between thousands: 5000 is `5,000`.
fn thousands(n: u64) -> String {
    let d = n.to_string();
    let mut out = String::new();
    for (k, c) in d.chars().enumerate() {
        if k > 0 && (d.len() - k).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// `og qc sample ARGS`: the exit code.
pub fn cli(argv: &[String], out: &mut impl Write, err: &mut impl Write) -> u8 {
    let a = match args::parse(argv, OPTS) {
        Ok(a) => a,
        Err(e) => {
            let _ = write!(err, "{USAGE}");
            let _ = writeln!(err, "og qc sample: error: {e}");
            return 2;
        }
    };
    let freemix_warn = match a.get("--freemix-warn") {
        None => FREEMIX_WARN,
        Some(s) => match float(s) {
            Ok(v) => v,
            Err(_) => {
                let _ = write!(err, "{USAGE}");
                let _ = writeln!(
                    err,
                    "og qc sample: error: argument --freemix-warn: invalid float value: {}",
                    crate::repr(s)
                );
                return 2;
            }
        },
    };
    let markers = match a.get("--verifybamid2-markers").filter(|s| !s.is_empty()) {
        None => None,
        Some(s) => match s.parse::<u64>() {
            Ok(v) => Some(v),
            Err(_) => {
                let _ = write!(err, "{USAGE}");
                let _ = writeln!(
                    err,
                    "og qc sample: error: argument --verifybamid2-markers: invalid int value: {}",
                    crate::repr(s)
                );
                return 2;
            }
        },
    };
    let inputs = Inputs {
        sample: a.text("--sample"),
        samples_tsv: a.text("--somalier-samples"),
        selfsm: a.get("--selfsm"),
        pairs_tsv: a.get("--somalier-pairs"),
        declared: Sex::from_word(a.text("--declared-sex")),
        freemix_warn,
        somalier_id: a.get("--somalier-id"),
        marker_check: a.text("--marker-check"),
        markers,
    };
    let mut run = || -> Result<(), String> {
        let rows = table(&inputs)?;
        let mut body = String::from("key\tvalue\n");
        for (k, v) in &rows {
            body.push_str(&format!("{k}\t{v}\n"));
        }
        write_file(a.text("--out"), body.as_bytes())?;
        for (k, v) in &rows {
            writeln!(out, "  {k}: {v}").map_err(|e| e.to_string())?;
        }
        Ok(())
    };
    finish(run(), err)
}

#[cfg(test)]
mod tests;
