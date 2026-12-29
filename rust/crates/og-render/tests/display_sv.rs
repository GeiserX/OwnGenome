//! The reports show what the structural-variant, repeat, insertion,
//! Locityper and LPA steps now say (#411: sv-23, sv-24, sv-29, sv-33,
//! sv-34, sv-36, sv-37, sv-39, D14).
//!
//! Each of those steps learned to say something new in its own table, and
//! summary.json carries it, but the reports still printed the old line:
//!
//! - AnnotSV (step 05) writes "no frequency data" when it gave no
//!   benign-set AF, and per-record evidence (`benign_match`,
//!   `clinical_common`). The reports printed nothing for a missing AF, so it
//!   read as rare, and showed the aggregate AF as if it were the SV's own.
//! - Locityper (step 53) reads "uncalibrated" outside HLA and KIR, with
//!   what the rule alone would say; the reports hid that reason.
//! - The HTT range of reduced penetrance (36-39) reached the summary but no
//!   line: a reader saw Stranger's plain "full_mutation".
//! - LPA (step 46) says its 95% interval covers read sampling only; the
//!   headline still said a bare "95% interval".
//! - MEI (step 50) "call filtered out (LC)" and "not assessed" reach both
//!   reports with the call and the note that explains them.
//!
//! A summary without the new keys keeps its old lines (the control of each
//! test), so the report-render parity goldens do not move.

use og_render::escape::e;
use og_render::model::Summary;
use og_render::{html, text};

/// The head of a summary, then `sections`, then the tail.
fn summary(sections: &str) -> Summary {
    summary_as("female", sections)
}

/// [`summary`] for a person of declared `sex`.
fn summary_as(sex: &str, sections: &str) -> Summary {
    Summary::parse(&format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-24 12:00 UTC",
 "run": {{"started_utc": "2026-11-24 10:00 UTC", "declared_sex": "{sex}"}},
 "databases": {{"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{ {sections} }},
 "cyp2d6": null, "not_run": [], "not_assessed": []
}}"#
    ))
    .expect("a summary")
}

/// A section of state ok from `step`, with `data`.
fn section(key: &str, title: &str, step: &str, data: &str) -> String {
    format!(
        r#""{key}": {{"title": "{title}", "state": "ok", "step": "{step}", "source": "{key}/S1.tsv",
           "file_date": "2026-11-24 11:00:00", "note": null, "data": {data}}}"#
    )
}

/// What the reports print for an SV whose benign-set AF AnnotSV left blank.
const NO_FREQUENCY: &str = "benign-set AF: no frequency data (unknown, not the same as rare)";

/// The start of the caveat that tells the aggregate AF from the per-record check.
const EVIDENCE_NOTE: &str = "The benign-set AF is AnnotSV's aggregate: the highest AF of every \
    benign record of the call's type it lists, larger SVs around the call included";

/// Both reports, text and HTML.
fn reports(s: &Summary) -> (String, String) {
    (
        text::report(s).expect("the text report"),
        html::report(s).expect("the HTML report"),
    )
}

/// The block of section `sid` in the HTML report.
fn frame<'a>(page: &'a str, sid: &str) -> &'a str {
    page.split_once(&format!("id=\"{sid}\">"))
        .map_or("", |(_, rest)| {
            rest.split("</section>").next().unwrap_or("")
        })
}

// --- AnnotSV: unknown frequency, aggregate AF and per-record evidence ---------------

/// An AnnotSV section with `rows` (JSON objects) as its class 4-5 rows.
fn annotsv(rows: &[&str]) -> Summary {
    summary(&section(
        "annotsv",
        "Structural Variants, Class 4 and 5 (AnnotSV)",
        "05",
        &format!(
            r#"{{"count": {}, "consensus": null, "consensus_note": null, "single_caller": {},
               "exon_edge": 0, "exon_edge_checked": true, "common": 1, "downgraded": [], "rows": [{}]}}"#,
            rows.len(),
            rows.len(),
            rows.join(", ")
        ),
    ))
}

/// A class 4 deletion over G1 from Manta, with `extra` fields.
fn sv_row(sv: &str, extra: &str) -> String {
    format!(
        r#"{{"type": "DEL", "sv": "{sv}", "acmg_class": "4", "genes": ["G1"], "caller": "manta",
            "support": 1, "support_callers": ["manta"], "exon_edge": "no", {extra}}}"#
    )
}

/// The rows of step 05 since #601: one with no frequency data, one whose
/// only benign record is a larger common SV around it, one with a same-size
/// common record.
fn evidence_rows() -> [String; 3] {
    [
        sv_row(
            "chr1:1000-5000",
            r#""population_af": null, "population_source": "no frequency data", "common": false,
               "benign_match": "none", "clinical_common": "no""#,
        ),
        sv_row(
            "chr2:2000-2500",
            r#""population_af": 0.05, "population_source": "gnomAD-SV_v4.1", "common": true,
               "benign_match": "contained", "clinical_common": "no""#,
        ),
        sv_row(
            "chr3:1000-9000",
            r#""population_af": 0.05, "population_source": "gnomAD-SV_v4.1", "common": true,
               "benign_match": "same", "clinical_common": "yes""#,
        ),
    ]
}

#[test]
fn an_sv_without_frequency_data_says_so_instead_of_reading_as_rare() {
    let [blank, ..] = evidence_rows();
    let s = annotsv(&[&blank]);
    let (txt, page) = reports(&s);
    assert!(txt.contains(&format!("         {NO_FREQUENCY}\n")), "{txt}");
    let card = frame(&page, "structural-variants");
    assert!(card.contains(NO_FREQUENCY), "{card}");
    assert!(card.contains(&*e(EVIDENCE_NOTE)), "{card}");

    // Control: a row from before step 05 wrote the marker (a blank source)
    // keeps its old lines, with no frequency line and no new note.
    let old = sv_row(
        "chr1:1000-5000",
        r#""population_af": null, "population_source": """#,
    );
    let (txt, page) = reports(&annotsv(&[&old]));
    assert!(!txt.contains("no frequency data"), "{txt}");
    assert!(!txt.contains(EVIDENCE_NOTE), "{txt}");
    assert!(!page.contains("no frequency data"), "{page}");
}

#[test]
fn the_aggregate_af_is_told_apart_from_a_same_size_record() {
    let rows = evidence_rows();
    let s = annotsv(&rows.iter().map(String::as_str).collect::<Vec<_>>());
    let (txt, page) = reports(&s);
    for want in [
        "    DEL  chr2:2000-2500  class 4  G1  support: single caller (manta)\n         \
         benign-set AF 0.05 (gnomAD-SV_v4.1; the highest AF of the benign records listed, larger \
         SVs around it included), common\n         \
         benign records: only larger SVs around it, same-size record at 1% or more: no\n",
        "    DEL  chr3:1000-9000  class 4  G1  support: single caller (manta)\n         \
         benign-set AF 0.05 (gnomAD-SV_v4.1; the highest AF of the benign records listed, larger \
         SVs around it included), common\n         \
         benign records: one of about the same size, same-size record at 1% or more: yes\n",
        "  Calls with a confirmed same-size benign record at 1% or more: 1 (the common count \
         above uses the benign-set AF, AnnotSV's aggregate)\n",
        EVIDENCE_NOTE,
    ] {
        assert!(txt.contains(want), "the text report lacks {want:?}:\n{txt}");
    }
    // The head keeps its words, which e2e cases read.
    assert!(
        txt.contains(
            "Class 4-5 SVs: 3 (single caller: not known; deletions on exon edges: 0; common: 1)"
        ),
        "{txt}"
    );
    let card = frame(&page, "structural-variants");
    assert!(
        card.contains(
            "<td>benign-set AF 0.05 (gnomAD-SV_v4.1; the highest AF of the benign records listed, \
             larger SVs around it included), common; benign records: one of about the same size, \
             same-size record at 1% or more: yes</td>"
        ),
        "{card}"
    );
    assert!(
        card.contains(&*e(
            "Calls with a confirmed same-size benign record at 1% or more: 1 (the common count \
             above uses the benign-set AF, AnnotSV's aggregate)"
        )),
        "{card}"
    );

    // Control: the same AF on a row without the evidence keys reads as before.
    let old = sv_row(
        "chr2:2000-2500",
        r#""population_af": 0.05, "population_source": "gnomAD-SV_v4.1", "common": true"#,
    );
    let (txt, _) = reports(&annotsv(&[&old]));
    assert!(
        txt.contains("         benign-set AF 0.05 (gnomAD-SV_v4.1), common\n"),
        "{txt}"
    );
    assert!(!txt.contains("same-size"), "{txt}");
}

/// When every row's same-size check is unknown, the count says 0 confirmed
/// and how many were not assessed, never a bare 0; the caveat, which the live
/// card shares, names no count.
#[test]
fn an_unknown_same_size_check_is_counted_as_not_assessed() {
    let unknown = |sv: &str| {
        sv_row(
            sv,
            r#""population_af": 0.05, "population_source": "gnomAD-SV_v4.1", "common": true,
               "benign_match": "same", "clinical_common": "unknown""#,
        )
    };
    let s = annotsv(&[&unknown("chr1:1000-5000"), &unknown("chr3:1000-9000")]);
    let (txt, page) = reports(&s);
    let want = "Calls with a confirmed same-size benign record at 1% or more: 0, not assessed: 2 \
                (the common count above uses the benign-set AF, AnnotSV's aggregate)";
    assert!(txt.contains(&format!("  {want}\n")), "{txt}");
    assert!(
        frame(&page, "structural-variants").contains(&*e(want)),
        "{page}"
    );
    let note = txt
        .lines()
        .find(|l| l.contains(EVIDENCE_NOTE))
        .expect("the caveat");
    assert!(!note.contains("count"), "{note}");
}

// --- AnnotSV: the genotype of each class 4-5 SV ----------------------------------

/// The start of the caveat under the genotypes.
const GENOTYPE_NOTE: &str = "Genotype: the SV caller's call from short reads";

/// An AnnotSV section with `rows` as its class 4-5 rows and `moved` as the
/// rows step 05's rules set aside, for a person of `sex`.
fn annotsv_as(sex: &str, rows: &[&str], moved: &[&str]) -> Summary {
    summary_as(
        sex,
        &section(
            "annotsv",
            "Structural Variants, Class 4 and 5 (AnnotSV)",
            "05",
            &format!(
                r#"{{"count": {}, "consensus": null, "consensus_note": null, "single_caller": {},
                   "exon_edge": 0, "exon_edge_checked": true, "common": 0, "downgraded": [{}],
                   "rows": [{}]}}"#,
                rows.len(),
                rows.len(),
                moved.join(", "),
                rows.join(", ")
            ),
        ),
    )
}

/// A class 4 deletion over G1 at `sv` with genotype `gt` (JSON).
fn gt_row(sv: &str, gt: &str) -> String {
    sv_row(sv, &format!(r#""population_af": null, "gt": {gt}"#))
}

#[test]
fn each_class_4_5_sv_shows_its_genotype() {
    let moved = r#"{"type": "DEL", "sv": "chr6:1000-5000", "gt": "0/1", "acmg_class": "3",
        "annotsv_class": "4", "genes": ["G2"], "rule": "mhc", "rule_detail": "in the MHC"}"#;
    let s = annotsv_as(
        "female",
        &[
            &gt_row("chr1:1000-5000", r#""0/1""#),
            &gt_row("chr2:1000-5000", r#""1/1""#),
            &gt_row("chrX:50000000-50010000", r#""1""#),
            &gt_row("chr3:1000-5000", r#""./.""#),
            &gt_row("chr4:1000-5000", "null"),
            &gt_row("chr5:1000-5000", r#""1|.""#),
        ],
        &[moved],
    );
    let (txt, page) = reports(&s);
    for want in [
        "    DEL  chr1:1000-5000  class 4  genotype: heterozygous (0/1)  G1  support:",
        "    DEL  chr2:1000-5000  class 4  genotype: homozygous (1/1)  G1  support:",
        "    DEL  chrX:50000000-50010000  class 4  genotype: one allele called (1)  G1  support:",
        "    DEL  chr3:1000-5000  class 4  genotype: not called  G1  support:",
        "    DEL  chr4:1000-5000  class 4  genotype: not called  G1  support:",
        "    DEL  chr5:1000-5000  class 4  genotype: one alt allele, the other not called (1|.)  G1",
        "(mhc: in the MHC)  genotype: heterozygous (0/1)\n",
        GENOTYPE_NOTE,
    ] {
        assert!(txt.contains(want), "the text report lacks {want:?}:\n{txt}");
    }
    let card = frame(&page, "structural-variants");
    assert_eq!(card.matches("<th>Genotype</th>").count(), 2, "{card}");
    for want in [
        "<td>heterozygous (0/1)</td>",
        "<td>homozygous (1/1)</td>",
        "<td>one allele called (1)</td>",
        "<td>not called</td>",
        &*e(GENOTYPE_NOTE),
    ] {
        assert!(card.contains(want), "the card lacks {want:?}:\n{card}");
    }

    // For a man, a diploid call on X wholly outside the PARs is one copy;
    // inside PAR1 it stays homozygous; across PAR2's first base, and with two
    // different alt alleles on one copy, the copies are not resolved; and a
    // haploid call on an autosome is not hemizygous.
    let (txt, _) = reports(&annotsv_as(
        "male",
        &[
            &gt_row("chrX:50000000-50010000", r#""1/1""#),
            &gt_row("chrX:1000000-1005000", r#""1/1""#),
            &gt_row("chrX:155700000-155800000", r#""1/1""#),
            &gt_row("chrX:60000000-60010000", r#""1/2""#),
            &gt_row("chr7:1000-5000", r#""1""#),
        ],
        &[],
    ));
    for want in [
        "chrX:50000000-50010000  class 4  genotype: hemizygous (1/1)  G1",
        "chrX:1000000-1005000  class 4  genotype: homozygous (1/1)  G1",
        "chrX:155700000-155800000  class 4  genotype: alt allele called, copy number unresolved (1/1)  G1",
        "chrX:60000000-60010000  class 4  genotype: alt allele called, copy number unresolved (1/2)  G1",
        "chr7:1000-5000  class 4  genotype: one allele called (1)  G1",
    ] {
        assert!(txt.contains(want), "the text report lacks {want:?}:\n{txt}");
    }

    // Control: a row from before summary.json carried the genotype keeps its line.
    let old = sv_row("chr1:1000-5000", r#""population_af": null"#);
    let (txt, page) = reports(&annotsv(&[&old]));
    assert!(
        txt.contains("    DEL  chr1:1000-5000  class 4  G1  support:"),
        "{txt}"
    );
    assert!(!txt.contains(GENOTYPE_NOTE) && !page.contains("<th>Genotype</th>"));
}

/// A haploid call is "hemizygous" only for a declared man on X or Y outside
/// the PARs; a woman's X, a PAR or a person of no declared sex gets "one
/// allele called", in both reports.
#[test]
fn a_haploid_sv_call_is_hemizygous_only_for_a_man_outside_the_pars() {
    let rows = [
        gt_row("chrX:50000000-50010000", r#""1""#),
        gt_row("chrX:1000000-1005000", r#""1""#),
        gt_row("chrY:20000000-20010000", r#""1""#),
    ];
    let rows: Vec<&str> = rows.iter().map(String::as_str).collect();
    for (sex, words) in [
        (
            "male",
            ["hemizygous (1)", "one allele called (1)", "hemizygous (1)"],
        ),
        ("female", ["one allele called (1)"; 3]),
        ("unknown", ["one allele called (1)"; 3]),
    ] {
        let (txt, page) = reports(&annotsv_as(sex, &rows, &[]));
        let card = frame(&page, "structural-variants");
        for (sv, word) in [
            "chrX:50000000-50010000",
            "chrX:1000000-1005000",
            "chrY:20000000-20010000",
        ]
        .into_iter()
        .zip(words)
        {
            let want = format!("{sv}  class 4  genotype: {word}  G1");
            assert!(
                txt.contains(&want),
                "{sex}: the text report lacks {want:?}:\n{txt}"
            );
        }
        assert_eq!(
            card.matches("<td>hemizygous (1)</td>").count(),
            words.iter().filter(|w| w.starts_with("hemi")).count(),
            "{sex}: {card}"
        );
        assert_eq!(
            card.matches("<td>one allele called (1)</td>").count(),
            words.iter().filter(|w| w.starts_with("one")).count(),
            "{sex}: {card}"
        );
    }
}

/// The copies behind "hemizygous" are read over the SV's whole span, which
/// starts on the base after SV_start (the VCF POS, the base before the
/// event): a man's deletion that enters PAR2 at 155701383 is neither
/// hemizygous nor homozygous, and neither is a 1/1 off the PARs for a
/// person of no declared sex. Spans next to a PAR boundary that do not
/// cross it keep their words, in both reports.
#[test]
fn an_sv_genotype_reads_by_the_copies_over_its_whole_span() {
    let unresolved = "alt allele called, copy number unresolved (1/1)";
    for (sex, sv, gt, word) in [
        (
            "male",
            "chrX:50000000-50010000",
            "0/1",
            "alt allele called, copy number unresolved (0/1)",
        ),
        (
            "male",
            "chrX:50000000-50010000",
            "1/2",
            "alt allele called, copy number unresolved (1/2)",
        ),
        (
            "male",
            "chrX:155700000-155703000",
            "1|0",
            "alt allele called, copy number unresolved (1|0)",
        ),
        (
            "unknown",
            "chrX:50000000-50010000",
            "0/2",
            "alt allele called, copy number unresolved (0/2)",
        ),
        ("male", "chrX:1000000-1005000", "0/1", "heterozygous (0/1)"),
        (
            "male",
            "chrX:155701382-155703000",
            "1|0",
            "heterozygous (1|0)",
        ),
        (
            "female",
            "chrX:50000000-50010000",
            "1/2",
            "two different alt alleles (1/2)",
        ),
        ("male", "chrX:155700000-155703000", "1/1", unresolved),
        (
            "male",
            "chrX:155700000-155703000",
            "1",
            "one allele called (1)",
        ),
        (
            "male",
            "chrX:155700000-155701382",
            "1/1",
            "hemizygous (1/1)",
        ),
        ("male", "chrX:2781479-2790000", "1/1", "hemizygous (1/1)"),
        (
            "male",
            "chrX:155701382-155703000",
            "1/1",
            "homozygous (1/1)",
        ),
        ("male", "chrX:x-155703000", "1/1", unresolved),
        ("male", "chr7:x-5000", "1/1", "homozygous (1/1)"),
        ("unknown", "chrX:50000000-50010000", "1/1", unresolved),
        ("unknown", "chrX:1000000-1005000", "1/1", "homozygous (1/1)"),
        (
            "female",
            "chrX:50000000-50010000",
            "1/1",
            "homozygous (1/1)",
        ),
    ] {
        let row = gt_row(sv, &format!("\"{gt}\""));
        let (txt, page) = reports(&annotsv_as(sex, &[&row], &[]));
        let want = format!("{sv}  class 4  genotype: {word}  G1");
        assert!(
            txt.contains(&want),
            "{sex}: the text report lacks {want:?}:\n{txt}"
        );
        let card = frame(&page, "structural-variants");
        assert!(
            card.contains(&format!("<td>{word}</td>")),
            "{sex} {sv}: the card lacks {word:?}:\n{card}"
        );
    }
}

// --- MEI: a filtered call and a site with too few reads ---------------------------

#[test]
fn both_reports_show_a_filtered_call_and_a_site_not_assessed() {
    let s = summary(&section(
        "mei",
        "Mobile element insertions (MEGAnE)",
        "50",
        r#"{"calls": 1, "by_element": {"SVA": 1}, "sites": [
            {"gene": "FKTN", "element": "SVA", "condition": "Fukuyama congenital muscular dystrophy",
             "inheritance": "autosomal recessive", "status": "call filtered out (LC)", "mean_depth": "30.0",
             "call": "chr9:105639660 SVA_F 1 copy LC"},
            {"gene": "TAF1", "element": "SVA", "condition": "X-linked dystonia-parkinsonism",
             "inheritance": "X-linked", "status": "not assessed", "mean_depth": "4.0", "call": "."}]}"#,
    ));
    let (txt, page) = reports(&s);
    assert!(
        txt.contains(
            "  FKTN SVA (Fukuyama congenital muscular dystrophy; autosomal recessive): call filtered \
             out (LC) (depth 30.0, chr9:105639660 SVA_F 1 copy LC)\n"
        ),
        "{txt}"
    );
    assert!(
        txt.contains(
            "  TAF1 SVA (X-linked dystonia-parkinsonism; X-linked): not assessed (depth 4.0)\n"
        ),
        "{txt}"
    );
    let card = frame(&page, "mei");
    assert!(card.contains("<td>call filtered out (LC)</td>"), "{card}");
    assert!(card.contains("<td>not assessed</td>"), "{card}");
    assert!(card.contains("Not assessed: too few reads"), "{card}");
}

// --- HTT: reduced penetrance ---------------------------------------------------------

/// An expansions section whose HTT locus has `count` repeats, flagged by
/// Stranger as a full mutation, with `extra` keys on the locus.
fn htt(count: &str, extra: &str) -> Summary {
    htt_sized(count, "sized/sized", extra)
}

/// [`htt`] with each allele's sizing given (`allele_sizing`).
fn htt_sized(count: &str, allele_sizing: &str, extra: &str) -> Summary {
    let locus = format!(
        r#"{{"locus": "HTT", "repeat_count": "{count}", "status": "full_mutation", "normal_max": "26",
            "pathologic_min": "36", "support": "SPANNING/SPANNING", "adsp": "12/9", "ci": "17-17/{count}-{count}",
            "sizing": "sized", "allele_sizing": "{allele_sizing}", "zone": "", "zone_label": "",
            "zone_citation": ""{extra}}}"#
    );
    summary(&section(
        "expansions",
        "Repeat expansions (ExpansionHunter)",
        "09",
        &format!(
            r#"{{"records": 1, "key_loci": [], "loci": [{locus}], "stranger": true,
                "stranger_outdated": false, "unsized": [], "intermediate": [], "readings": [],
                "flagged": [{locus}], "no_status": 0}}"#
        ),
    ))
}

const HTT_PENETRANCE: &str = r#", "penetrance": "36-39",
    "penetrance_label": "reduced penetrance (may or may not cause Huntington disease; full penetrance from 40)",
    "penetrance_citation": "GeneReviews: Huntington Disease, https://www.ncbi.nlm.nih.gov/books/NBK1305/""#;

const HTT_LINE: &str = "38 repeats in 36-39: reduced penetrance (may or may not cause Huntington \
     disease; full penetrance from 40)";

/// The invented HTT count of the row below. It is kept apart from the gene name,
/// because the personal-data scan reads a gene name followed by two counts on
/// one line as a genotype.
const HTT_ROW: &str = "17/38  full_mutation";

#[test]
fn an_htt_count_of_reduced_penetrance_says_so() {
    let (txt, page) = reports(&htt("17/38", HTT_PENETRANCE));
    assert!(
        txt.contains(&format!("    HTT      {HTT_ROW}\n      {HTT_LINE}\n")),
        "{txt}"
    );
    assert!(
        txt.contains(&format!(
            "normal max 26; {HTT_LINE}; GeneReviews: Huntington Disease, \
             https://www.ncbi.nlm.nih.gov/books/NBK1305/"
        )),
        "{txt}"
    );
    let card = frame(&page, "expansions");
    assert!(
        card.contains(&format!("<p class=\"note\">HTT {}</p>", e(HTT_LINE))),
        "{card}"
    );

    // Control: a count of 40 carries no penetrance keys and reads as before.
    let (txt, page) = reports(&htt("17/40", ""));
    assert!(!txt.contains("reduced penetrance"), "{txt}");
    assert!(!page.contains("reduced penetrance"), "{page}");
}

/// The invented counts of a mixed HTT pair: one allele in the range of
/// reduced penetrance, the other above it, a full mutation.
const MIXED: &str = "38/42";

/// Stranger's row of the mixed pair, kept apart from the gene name for the
/// personal-data scan.
const MIXED_ROW: &str = "38/42  full_mutation";

/// Each sized allele is read on its own: in a mixed pair the reports keep
/// Stranger's full-mutation reading and name only the allele of 38 as
/// reduced penetrance, never the whole locus.
#[test]
fn a_mixed_htt_pair_names_only_the_allele_of_reduced_penetrance() {
    let (txt, page) = reports(&htt(MIXED, HTT_PENETRANCE));
    assert!(
        txt.contains(&format!("    HTT      {MIXED_ROW}\n      {HTT_LINE}\n")),
        "{txt}"
    );
    let card = frame(&page, "expansions");
    assert!(
        card.contains(&format!("<p class=\"note\">HTT {}</p>", e(HTT_LINE))),
        "{card}"
    );
    assert!(
        !txt.contains("\n      36-39: reduced penetrance"),
        "the whole locus reads as reduced penetrance:\n{txt}"
    );
}

/// Invented HTT pairs for the per-allele rules below, kept apart from the
/// gene name for the personal-data scan.
const UNSIZED_IN_RANGE: &str = "37/42";
const AT_RANGE_END: &str = "39/40";
const BOTH_IN_RANGE: &str = "37/38";

/// Only a sized allele is read against the range: an allele of 37 that
/// ExpansionHunter could not size (flanking reads only, a lower bound) is
/// never named as reduced penetrance.
#[test]
fn an_unsized_htt_allele_is_not_named_as_reduced_penetrance() {
    let (txt, page) = reports(&htt_sized(
        UNSIZED_IN_RANGE,
        "flanking_only/sized",
        HTT_PENETRANCE,
    ));
    assert!(!txt.contains("37 repeats in 36-39"), "{txt}");
    assert!(!page.contains("37 repeats in 36-39"), "{page}");
}

/// The range is inclusive: 39 is named, and its partner of 40 keeps
/// Stranger's full-mutation reading.
#[test]
fn an_htt_allele_of_39_is_inside_the_range() {
    let (txt, page) = reports(&htt(AT_RANGE_END, HTT_PENETRANCE));
    assert!(
        txt.contains("39 repeats in 36-39: reduced penetrance"),
        "{txt}"
    );
    assert!(!txt.contains("40 repeats in 36-39"), "{txt}");
    assert!(
        frame(&page, "expansions").contains("39 repeats in 36-39: reduced penetrance"),
        "{page}"
    );
}

/// Both alleles inside the range are both named.
#[test]
fn both_htt_alleles_in_the_range_are_named() {
    let (txt, page) = reports(&htt(BOTH_IN_RANGE, HTT_PENETRANCE));
    assert!(
        txt.contains("37 and 38 repeats in 36-39: reduced penetrance"),
        "{txt}"
    );
    assert!(
        frame(&page, "expansions").contains("37 and 38 repeats in 36-39: reduced penetrance"),
        "{page}"
    );
}

// --- Locityper: uncalibrated outside HLA and KIR -------------------------------------

/// A Locityper section with one HLA locus that passes and one CYP2D6
/// locus with `filter` and `reason`.
fn locityper(filter: &str, reason: &str) -> Summary {
    locityper_hla("pass", ".", filter, reason)
}

/// [`locityper`] whose HLA locus reads `uncalibrated` with `why`.
fn locityper_hla_uncalibrated(why: &str) -> Summary {
    locityper_hla("uncalibrated", why, "uncalibrated", UNCALIBRATED_WHY)
}

/// [`locityper`] with the HLA locus's filter and reason given too.
fn locityper_hla(hla_filter: &str, hla_reason: &str, filter: &str, reason: &str) -> Summary {
    let locus = |name: &str, filter: &str, reason: &str| {
        format!(
            r#"{{"locus": "{name}", "region": "chr22:1-2", "status": "called", "genotype": "a.1,b.2",
                "haplotype_1": "a.1", "haplotype_2": "b.2", "quality": "40", "total_reads": "900",
                "unexplained_reads": "10", "weighted_distance": "4", "warnings": ".", "filter": "{filter}",
                "reason": "{reason}", "primary": "*1/*2"}}"#
        )
    };
    let passed = usize::from(filter == "pass") + usize::from(hla_filter == "pass");
    summary(&section(
        "locityper",
        "Locityper second opinion at hard loci",
        "53",
        &format!(
            r#"{{"called": 2, "passed": {passed}, "loci": [{}, {}]}}"#,
            locus("HLA-DRB1", hla_filter, hla_reason),
            locus("CYP2D6", filter, reason)
        ),
    ))
}

/// An HLA locus on an edit distance reads uncalibrated too, and is not
/// counted as outside HLA and KIR.
#[test]
fn an_hla_locus_on_another_distance_is_not_counted_as_outside_hla() {
    let why = "the authors set this filter on a minimizer distance, and this weighted distance \
        is an edit distance (dist_type edit); by its rule alone it passes";
    let (txt, page) = reports(&locityper_hla_uncalibrated(why));
    assert!(
        txt.contains(
            "uncalibrated (outside HLA and KIR, so neither pass nor fail): 1; uncalibrated at HLA \
             and KIR (a distance the filter was not set on): 1\n"
        ),
        "{txt}"
    );
    let card = frame(&page, "locityper");
    assert!(
        card.contains(
            "1 uncalibrated outside HLA and KIR, 1 uncalibrated at HLA and KIR (another distance)"
        ),
        "{card}"
    );
    assert!(!card.contains("badge-green\">pass<"), "{card}");
}

const UNCALIBRATED_WHY: &str = "the authors calibrated this filter on HLA and KIR loci only; by its \
    rule alone it passes";

#[test]
fn an_uncalibrated_locus_shows_why_and_never_a_green_pass() {
    let (txt, page) = reports(&locityper("uncalibrated", UNCALIBRATED_WHY));
    assert!(
        txt.contains(
            "  Loci called: 2 of 2; passing the authors' filter: 1; uncalibrated (outside HLA and \
             KIR, so neither pass nor fail): 1\n"
        ),
        "{txt}"
    );
    assert!(
        txt.contains(&format!(
            "weighted distance 4; filter uncalibrated: {UNCALIBRATED_WHY})"
        )),
        "{txt}"
    );
    let card = frame(&page, "locityper");
    assert!(
        card.contains("<td><span class=\"badge badge-gray\">uncalibrated</span></td>"),
        "{card}"
    );
    assert_eq!(
        card.matches("<span class=\"badge badge-green\">pass</span>")
            .count(),
        1,
        "only HLA-DRB1 passes:\n{card}"
    );
    assert!(card.contains(&*e(UNCALIBRATED_WHY)), "{card}");
    assert!(
        card.contains("2 of 2 (1 pass the filter, 1 uncalibrated outside HLA and KIR)"),
        "{card}"
    );

    // Control: a table from before reads pass at CYP2D6, with no new words.
    let (txt, _) = reports(&locityper("pass", "."));
    assert!(
        txt.contains("  Loci called: 2 of 2; passing the authors' filter: 2\n"),
        "{txt}"
    );
    assert!(!txt.contains("uncalibrated"), "{txt}");
}

// --- LPA: the interval covers read sampling only ---------------------------------------

/// An LPA section estimated at 29 repeats, with step 46's `message`.
fn lpa_summary(message: &str) -> Summary {
    summary(&section(
        "lpa",
        "Lp(a): LPA KIV-2 repeat count and risk variants",
        "46",
        &format!(
            r#"{{"status": "estimated", "kiv2_copies": "29.4", "ci95_low": "23.8", "ci95_high": "35.8",
                "class": "typical", "kiv2_depth": "65.36", "flank_depth": "29.28", "mapq0_share": "0.900",
                "message": "{message}", "advice": "a blood test measures Lp(a)", "null_allele": null,
                "variants": [], "flag": "", "flag_text": "no genetic sign of a high Lp(a)"}}"#
        ),
    ))
}

#[test]
fn kiv2_4925_is_named_a_splice_variant_not_a_null_allele() {
    let s = summary(&section(
        "lpa",
        "Lp(a): LPA KIV-2 repeat count and risk variants",
        "46",
        r#"{"status": "estimated", "kiv2_copies": "29.4", "ci95_low": "23.8", "ci95_high": "35.8",
            "class": "typical", "message": "ok", "advice": "a blood test measures Lp(a)",
            "null_allele": {"status": "present", "alt_reads": "4", "depth": "200", "copies": ".",
                            "rsid": "rs1484919544", "message": "m"},
            "variants": [], "flag": "", "flag_text": "no genetic sign of a high Lp(a)"}"#,
    ));
    let (txt, page) = reports(&s);
    for rendered in [txt.as_str(), frame(&page, "lpa")] {
        assert!(
            rendered.contains("KIV-2 4925G&gt;A splice variant (rs1484919544): present")
                || rendered.contains("KIV-2 4925G>A splice variant (rs1484919544): present"),
            "{rendered}"
        );
        assert!(
            rendered.contains(
                "lowers, but does not abolish, the Lp(a) made from the copies that carry it"
            ),
            "{rendered}"
        );
        assert!(!rendered.contains("null allele"), "{rendered}");
    }
}

#[test]
fn a_saved_c_only_lpa_marker_appears_without_a_high_result() {
    let s = summary(&section(
        "lpa",
        "Lp(a): LPA KIV-2 repeat count and markers",
        "46",
        r#"{"status":"not assessed","class":".","flag":"high",
            "flag_text":"Genetic signs of a high Lp(a).","risk_alleles":2,
            "variants":[{"rsid":"rs3798220","genotype":"C/C","status":"called","risk_alleles":2}]}"#,
    ));
    let (txt, page) = reports(&s);
    for rendered in [&txt, frame(&page, "lpa")] {
        assert!(rendered.contains("rs3798220: C/C"), "{rendered}");
        assert!(
            rendered.contains("differs across study populations"),
            "{rendered}"
        );
        assert!(
            rendered.contains("A blood test measures your Lp(a) level."),
            "{rendered}"
        );
        assert!(!rendered.contains("risk allele"), "{rendered}");
        assert!(
            !rendered.contains("associated with higher Lp(a)"),
            "{rendered}"
        );
        assert!(
            !rendered.contains("Genetic signs of a high Lp(a)"),
            "{rendered}"
        );
    }
}

#[test]
fn a_low_quality_rs10455872_call_shows_no_genotype() {
    let marker = "rs10455872";
    let s = summary(&section(
        "lpa",
        "Lp(a): LPA KIV-2 repeat count and markers",
        "46",
        r#"{"status":"not assessed","class":".","flag":"","flag_text":"",
            "variants":[{"rsid":"rs10455872","genotype":"G/G","status":"low_gq","risk_alleles":null},
                        {"rsid":"rs3798220","genotype":"C/T","status":"low_gq","risk_alleles":null}]}"#,
    ));
    let (txt, page) = reports(&s);
    for rendered in [&txt, frame(&page, "lpa")] {
        assert!(
            rendered.contains(&format!("{marker}: not read (low genotype quality)")),
            "{rendered}"
        );
        assert!(rendered.contains("rs3798220: not read."), "{rendered}");
        assert!(!rendered.contains("G/G"), "{rendered}");
        assert!(!rendered.contains("C/T"), "{rendered}");
    }
    // Control: the same marker called keeps its genotype and count.
    let s = summary(&section(
        "lpa",
        "Lp(a): LPA KIV-2 repeat count and markers",
        "46",
        r#"{"status":"not assessed","class":".","flag":"","flag_text":"",
            "variants":[{"rsid":"rs10455872","genotype":"A/G","status":"called","risk_alleles":1}]}"#,
    ));
    let (txt, _) = reports(&s);
    assert!(
        txt.contains(&format!("{marker}: A/G (1 risk allele)")),
        "{txt}"
    );
}

const SAMPLING: &str = "about 29 KIV-2 repeats in total over both copies (95% interval for read \
    sampling, 23.8 to 35.8; aligner or library bias not included): within or overlapping the range \
    most people have";

const CALIBRATED: &str = "about 29 KIV-2 repeats in total over both copies (95% interval 23.8 to \
    35.8, read sampling plus the error measured against assembled genomes): within or overlapping \
    the range most people have";

const CALIBRATED_BWA: &str = "about 29 KIV-2 repeats in total over both copies (95% interval 23.8 \
    to 35.8, read sampling plus the error measured against assembled genomes, measured on BWA-MEM \
    alignments of 30x PCR-free reads, not on this pipeline's minimap2 alignments; on those genomes \
    the estimate ran high by about 11% (4.6 repeats) on average, uncorrected): within or \
    overlapping the range most people have";

const CUSTOM: &str = "about 29 KIV-2 repeats in total over both copies (95% interval 23.8 to 35.8, \
    read sampling plus the locus catalog's systematic error of 10%): within or overlapping the range \
    most people have";

#[test]
fn the_kiv2_headline_says_the_interval_is_read_sampling() {
    let head = "KIV-2 repeats (both chromosomes): 29.4 (95% interval for read sampling only, 23.8 \
                to 35.8), typical";
    let (txt, page) = reports(&lpa_summary(SAMPLING));
    assert!(txt.contains(&format!("  {head}\n")), "{txt}");
    assert!(
        frame(&page, "lpa").contains(&format!("<p>{head}</p>")),
        "{page}"
    );

    let (txt, _) = reports(&lpa_summary(CALIBRATED));
    assert!(
        txt.contains(
            "KIV-2 repeats (both chromosomes): 29.4 (95% interval for read sampling and the error \
             measured against assembled genomes, 23.8 to 35.8), typical"
        ),
        "{txt}"
    );

    let (txt, _) = reports(&lpa_summary(CALIBRATED_BWA));
    assert!(
        txt.contains(
            "KIV-2 repeats (both chromosomes): 29.4 (95% interval for read sampling and the error \
             measured against assembled genomes on BWA-MEM alignments of 30x PCR-free reads, not on \
             minimap2 alignments, 23.8 to 35.8), typical"
        ),
        "{txt}"
    );

    // A custom catalog's own term: named, and credited to no benchmark.
    let (txt, _) = reports(&lpa_summary(CUSTOM));
    assert!(
        txt.contains(
            "KIV-2 repeats (both chromosomes): 29.4 (95% interval for read sampling and the locus \
             catalog's systematic error, 23.8 to 35.8), typical"
        ) && !txt.contains("BWA-MEM"),
        "{txt}"
    );

    // Control: a message from before step 46 said what it covers.
    let (txt, _) = reports(&lpa_summary("ok"));
    assert!(
        txt.contains("KIV-2 repeats (both chromosomes): 29.4 (95% interval 23.8 to 35.8), typical"),
        "{txt}"
    );
}

/// A step 09 summary with the given saved repeat rows.
fn repeat_loci(rows: &[&str]) -> Summary {
    summary(&section(
        "expansions",
        "Repeat expansions (ExpansionHunter)",
        "09",
        &format!(
            r#"{{"records": {}, "loci": [{}], "stranger": true}}"#,
            rows.len(),
            rows.join(", ")
        ),
    ))
}

/// chrX repeats sized for the wrong number of X chromosomes: both reports
/// give the reason once, before the list, and the held row shows neither
/// "normal" nor a normal maximum. Without the hold neither says so (control).
#[test]
fn chrx_repeats_under_a_contradicted_sex_are_not_assessed_in_both_reports() {
    const WHY: &str = "Not assessed: ExpansionHunter was told to look for one copy of each repeat on the X chromosome, but the sample's sex check reads female (2 X chromosomes).";
    const NOTE: &str = "Not assessed: the number of X chromosomes used for this count does not match the sample's sex check.";
    let held = format!(
        r#"{{"locus": "FMR1", "repeat_count": "30", "status": "", "normal_max": "", "sizing": "sized", "allele_sizing": "sized", "ci": "30-30", "zone": "", "clinical_status": "not_graded", "clinical_note": "{NOTE}", "clinical_citation": ""}}"#
    );
    let data = |hold: &str| {
        summary(&section(
            "expansions",
            "Repeat expansions (ExpansionHunter)",
            "09",
            &format!(
                r#"{{"records": 1, "loci": [{held}], "stranger": true, "flagged": []{hold}}}"#
            ),
        ))
    };
    let (txt, page) = reports(&data(&format!(r#", "chrx_not_assessed": "{WHY}""#)));
    let card = frame(&page, "expansions");
    assert_eq!(txt.matches(WHY).count(), 1, "{txt}");
    assert_eq!(card.matches(&*e(WHY)).count(), 1, "{card}");
    let line = txt
        .lines()
        .find(|l| l.trim_start().starts_with("FMR1"))
        .unwrap_or_default();
    assert!(line.contains(NOTE), "{line}");
    assert!(!line.contains("normal"), "{line}");
    let (txt, page) = reports(&data(""));
    assert!(!txt.contains("told to look for"), "{txt}");
    assert!(!page.contains("told to look for"));
}

/// Loci whose expansion short reads can miss: both reports give the reason
/// once, and the held row does not read as normal.
#[test]
fn loci_that_short_reads_can_miss_are_not_assessed_in_both_reports() {
    const WHY: &str = "Not assessed at CSTB: the reason.";
    const NOTE: &str = "Not assessed: short reads can miss an expansion of this repeat.";
    let (usual, ci) = ("3/3", "3-3/3-3");
    let held = format!(
        r#"{{"locus": "CSTB", "repeat_count": "{usual}", "status": "", "normal_max": "", "sizing": "sized", "allele_sizing": "sized/sized", "ci": "{ci}", "zone": "", "clinical_status": "not_graded", "clinical_note": "{NOTE}", "clinical_citation": ""}}"#
    );
    let data = |why: &str| {
        summary(&section(
            "expansions",
            "Repeat expansions (ExpansionHunter)",
            "09",
            &format!(r#"{{"records": 1, "loci": [{held}], "stranger": true, "flagged": []{why}}}"#),
        ))
    };
    let (txt, page) = reports(&data(&format!(r#", "short_read_not_assessed": "{WHY}""#)));
    assert_eq!(txt.matches(WHY).count(), 1, "{txt}");
    let card = frame(&page, "expansions");
    assert_eq!(card.matches(&*e(WHY)).count(), 1, "{card}");
    let line = txt
        .lines()
        .find(|l| l.trim_start().starts_with("CSTB"))
        .unwrap_or_default();
    assert!(line.contains(NOTE) && !line.contains("normal"), "{line}");
    let (txt, page) = reports(&data(""));
    assert!(!txt.contains("Not assessed at") && !page.contains("Not assessed at"));
}

#[test]
fn repeat_status_shows_a_no_call_without_a_stranger_grade() {
    let (txt, page) = reports(&repeat_loci(&[
        r#"{"locus": "HTT", "sizing": "no_call", "repeat_count": ".", "status": ""}"#,
        r#"{"locus": "MUC1", "sizing": "no_call", "repeat_count": ".", "not_graded": "reference >300 bp"}"#,
        r#"{"locus": "ATXN2", "sizing": "no_call", "repeat_count": ".", "status": "normal"}"#,
    ]));
    let card = frame(&page, "expansions");
    for locus in ["HTT", "MUC1", "ATXN2"] {
        assert!(
            txt.lines().any(|line| line
                .split_whitespace()
                .take(4)
                .eq([locus, ".", "no", "call"])),
            "{locus}: {txt}"
        );
        assert!(
            card.contains(&format!("<td>{locus}</td><td>.</td><td>no call</td>")),
            "{locus}: {card}"
        );
    }
}

#[test]
fn an_unsized_pair_of_normal_alleles_reads_as_not_sized() {
    // Two ALT alleles give one Stranger status each, joined with a comma.
    // The counts are invented and kept apart from the gene names.
    // Synthetic repeat counts; listed in ALLOW in scripts/ci/check-personal-data.sh.
    let (htt, fmr1) = (["HTT", "17/20"], ["FMR1", "29/31"]);
    let rows: Vec<String> = [htt, fmr1]
        .iter()
        .map(|[l, c]| {
            format!(
                r#"{{"locus": "{l}", "repeat_count": "{c}", "status": "normal,normal",
                    "sizing": "flanking_only", "allele_sizing": "sized/flanking_only"}}"#
            )
        })
        .collect();
    let rows: Vec<&str> = rows.iter().map(String::as_str).collect();
    let (txt, page) = reports(&repeat_loci(&rows));
    let card = frame(&page, "expansions");
    assert!(!txt.contains("normal,normal"), "{txt}");
    assert!(!card.contains("normal,normal"), "{card}");
    for [locus, _] in [htt, fmr1] {
        assert!(
            txt.lines()
                .any(|line| line.trim_start().starts_with(locus) && line.contains(" not sized ")),
            "{locus}: {txt}"
        );
        assert!(
            card.contains(&format!("<td>{locus}</td>"))
                && card.matches("<td>not sized</td>").count() == 2,
            "{locus}: {card}"
        );
    }
}

#[test]
fn repeat_status_reserves_combined_normal_size_for_atxn8os() {
    let (txt, page) = reports(&repeat_loci(&[
        r#"{"locus": "ATXN8OS", "sizing": "sized", "repeat_count": "19", "clinical_status": "normal"}"#,
        r#"{"locus": "ATXN2", "sizing": "sized", "repeat_count": "22", "clinical_status": "normal", "status": "normal"}"#,
        r#"{"locus": "PABPN1", "sizing": "sized", "repeat_count": "10/11", "clinical_status": "review", "status": "pre_mutation"}"#,
    ]));
    let card = frame(&page, "expansions");
    for (locus, count, status) in [
        ("ATXN8OS", "19", "within the usual combined size range"),
        (
            "PABPN1",
            "10/11",
            "clinical follow-up (Stranger: pre_mutation)",
        ),
        (
            "ATXN2",
            "22",
            "within the usual size range (Stranger: normal)",
        ),
    ] {
        assert!(
            txt.lines().any(|line| {
                line.trim_start().starts_with(locus) && line.trim_end().ends_with(status)
            }),
            "{locus}: {txt}"
        );
        assert!(
            card.contains(&format!(
                "<td>{locus}</td><td>{count}</td><td>{status}</td>"
            )),
            "{locus}: {card}"
        );
    }
}

fn check_sca8_without_stranger_grades(stranger_outdated: bool, warning: &str, badge: &str) {
    let (txt, page) = reports(&summary(&section(
        "expansions",
        "Repeat expansions (ExpansionHunter)",
        "09",
        &format!(
            r#"{{"records": 2, "stranger": false, "stranger_outdated": {stranger_outdated},
                "loci": [{{"locus": "ATXN8OS_CTA", "repeat_count": "10/10", "sizing": "sized"}},
                         {{"locus": "ATXN8OS", "repeat_count": "15/20", "sizing": "sized",
                           "clinical_status": "normal", "status": ""}}]}}"#
        ),
    )));
    assert!(txt.contains(warning), "{txt}");
    assert!(txt.contains("repeat count, interpretation, notes"), "{txt}");
    let usual = "within the usual combined size range";
    assert!(
        txt.lines()
            .any(|l| l.trim_start().starts_with("ATXN8OS ") && l.ends_with(usual)),
        "{txt}"
    );
    let card = frame(&page, "expansions");
    assert!(
        card.contains("<span class=\"label\">Stranger grades</span>"),
        "{card}"
    );
    assert!(card.contains(&format!(">{}</span>", e(badge))), "{card}");
    assert!(card.contains("<th>Interpretation</th>"), "{card}");
    assert!(
        card.contains(&format!("<td>ATXN8OS</td><td>15/20</td><td>{usual}</td>")),
        "{card}"
    );
}

#[test]
fn repeat_sca8_interpretation_is_visible_when_stranger_did_not_run() {
    check_sca8_without_stranger_grades(
        false,
        "Stranger (step 9b) did not run. No Stranger grades are available.",
        "not run",
    );
}

#[test]
fn repeat_sca8_interpretation_is_visible_when_stranger_is_stale() {
    check_sca8_without_stranger_grades(
        true,
        "Stranger's result is older than ExpansionHunter's. Stranger grades are omitted. Rerun step 9b.",
        "older than ExpansionHunter's result: rerun step 9b",
    );
}

// --- STRchive associations without a clinical grade -----------------------------------

/// An expansions section whose one locus, `locus`, Stranger flags as a
/// premutation, with `extra` keys added to the section data.
fn graded_by_stranger(locus: &str, extra: &str) -> Summary {
    saved_stranger_row(locus, extra, "")
}

fn saved_stranger_row(locus: &str, extra: &str, row_extra: &str) -> Summary {
    let row = format!(
        r#"{{"locus": "{locus}", "repeat_count": "30", "status": "pre_mutation", "normal_max": "24",
            "pathologic_min": "270", "support": "SPANNING", "adsp": "8", "ci": "30-30",
            "sizing": "sized", "allele_sizing": "sized", "zone": "", "zone_label": "",
            "zone_citation": ""{row_extra}}}"#
    );
    summary(&section(
        "expansions",
        "Repeat expansions (ExpansionHunter)",
        "09",
        &format!(
            r#"{{"records": 1, "key_loci": [], "loci": [{row}], "stranger": true,
                "stranger_outdated": false, "unsized": [], "intermediate": [], "readings": [],
                "flagged": [{row}], "no_status": 0{extra}}}"#
        ),
    ))
}

const WITHHELD: &str = "not clinically graded (Stranger: pre_mutation)";

#[test]
fn a_saved_summary_withholds_the_grade_in_every_row() {
    // An older collector left the grade in place: the flagged list and the
    // table both withhold it.
    // Only a boolean true marks a current summary: false or a string reads
    // as an older one.
    for marker in [
        "",
        r#", "withheld_by_source": false"#,
        r#", "withheld_by_source": "false""#,
    ] {
        let (txt, page) = reports(&graded_by_stranger("DIP2B", marker));
        assert_eq!(txt.matches(WITHHELD).count(), 2, "{marker} {txt}");
        assert!(
            frame(&page, "expansions").contains(&format!("<td>{WITHHELD}</td>")),
            "{marker} {page}"
        );
    }
}

#[test]
fn a_current_summary_keeps_another_catalogs_grade() {
    // The current collector withholds by STRchive source ID, so a grade it
    // kept comes from another catalog and reads as Stranger gave it.
    let (txt, page) = reports(&graded_by_stranger(
        "DIP2B",
        r#", "withheld_by_source": true"#,
    ));
    assert!(!txt.contains("not clinically graded"), "{txt}");
    assert!(txt.contains("    DIP2B    30  pre_mutation\n"), "{txt}");
    assert!(!page.contains("not clinically graded"), "{page}");
    assert!(
        frame(&page, "expansions").contains("<td>pre_mutation</td>"),
        "{page}"
    );
    // Control: a locus outside the four reads the same either way.
    let (old, _) = reports(&graded_by_stranger("ATXN2", ""));
    assert!(!old.contains("not clinically graded"), "{old}");
}

#[test]
fn legacy_withholding_takes_precedence_over_a_saved_clinical_grade() {
    let grade =
        r#", "clinical_status": "action", "clinical_note": "Confirm the saved clinical grade""#;
    let (txt, page) = reports(&saved_stranger_row("DIP2B", "", grade));
    let card = frame(&page, "expansions");
    for output in [&txt, card] {
        assert!(output.contains(WITHHELD), "{output}");
        assert!(
            !output.contains("expanded repeat for clinical confirmation"),
            "{output}"
        );
        assert!(
            !output.contains("Confirm the saved clinical grade"),
            "{output}"
        );
    }
    let (txt, page) = reports(&saved_stranger_row(
        "DIP2B",
        r#", "withheld_by_source": true"#,
        grade,
    ));
    for output in [&txt, frame(&page, "expansions")] {
        assert!(
            output.contains("expanded repeat for clinical confirmation"),
            "{output}"
        );
        assert!(
            output.contains("Confirm the saved clinical grade"),
            "{output}"
        );
    }
}

/// A custom HLA/KIR locus or a shipped HLA locus on another region reads
/// uncalibrated for target mismatch, not for another distance, in both text
/// and HTML.
#[test]
fn custom_hla_or_moved_region_is_not_counted_as_another_distance() {
    let locus = |name: &str, region: &str, reason: &str| {
        format!(
            r#"{{"locus": "{name}", "region": "{region}", "status": "called", "genotype": "a.1,b.2",
                "haplotype_1": "a.1", "haplotype_2": "b.2", "quality": "40", "total_reads": "900",
                "unexplained_reads": "10", "weighted_distance": "4", "warnings": ".", "filter": "uncalibrated",
                "reason": "{reason}", "primary": "."}}"#
        )
    };
    let dist_why = "the authors set this filter on a minimizer distance, and this weighted distance \
        is an edit distance (dist_type edit); by its rule alone it passes";
    let s = summary(&section(
        "locityper",
        "Locityper second opinion at hard loci",
        "53",
        &format!(
            r#"{{"called": 3, "passed": 0, "loci": [{}, {}, {}]}}"#,
            locus("HLA-DRB1", "chr6:32484348-32593538", dist_why),
            locus("HLA-X", "chr6:1-2", UNCALIBRATED_WHY),
            locus("HLA-DQB1", "chr6:100-200", UNCALIBRATED_WHY),
        ),
    ));
    let (txt, page) = reports(&s);
    assert!(
        txt.contains(
            "uncalibrated (outside HLA and KIR, so neither pass nor fail): 2; uncalibrated at HLA \
             and KIR (a distance the filter was not set on): 1\n"
        ),
        "{txt}"
    );
    let card = frame(&page, "locityper");
    assert!(
        card.contains(
            "2 uncalibrated outside HLA and KIR, 1 uncalibrated at HLA and KIR (another distance)"
        ),
        "{card}"
    );
    // Per-row reason stays unchanged.
    assert!(txt.contains(UNCALIBRATED_WHY), "{txt}");
    assert!(txt.contains(dist_why), "{txt}");
}

/// An HTT count of 35 with the zone keys `og summary collect` puts on a
/// count of 34 or 35: both reports name the unchecked CAA interruption.
#[test]
fn both_reports_name_the_unchecked_htt_caa_interruption() {
    let locus = r#"{"locus": "HTT",
        "repeat_count": "17/35", "status": "normal,pre_mutation", "normal_max": "26",
        "pathologic_min": "36", "support": "SPANNING/SPANNING", "adsp": "12/9", "ci": "17-17/35-35",
        "sizing": "sized", "allele_sizing": "sized/sized", "zone": "27-35",
        "zone_label": "intermediate for the usual CAA-interrupted sequence (not disease-causing; may expand in offspring)",
        "zone_citation": "GeneReviews: Huntington Disease, https://www.ncbi.nlm.nih.gov/books/NBK1305/",
        "zone_note": "the screen does not check the CAA interruption after the CAG run"}"#;
    let s = summary(&section(
        "expansions",
        "Repeat expansions (ExpansionHunter)",
        "09",
        &format!(
            r#"{{"records": 1, "key_loci": [], "loci": [{locus}], "stranger": true,
                "stranger_outdated": false, "unsized": [], "intermediate": ["HTT"], "readings": [],
                "flagged": [{locus}], "no_status": 0}}"#
        ),
    ));
    let (txt, page) = reports(&s);
    let note = "the screen does not check the CAA interruption after the CAG run";
    assert!(txt.contains(note), "{txt}");
    assert!(frame(&page, "expansions").contains(note), "{page}");
}
