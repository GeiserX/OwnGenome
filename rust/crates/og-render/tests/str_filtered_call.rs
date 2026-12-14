//! A repeat call ExpansionHunter did not pass (`LowDepth`) is not assessed
//! in either report, whatever Stranger graded from its count; the raw grade
//! stays beside it as evidence.
//!
//! The same synthetic DMPK record goes through `og summary collect` and both
//! reports, once `PASS` and once `LowDepth`, with a normal grade and with a
//! full-mutation grade.

use std::path::{Path, PathBuf};

use og_render::model::Summary;
use og_render::{html, text};
use pycompat::json::{Dump, dumps};

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

/// Both reports of a sample whose only repeat record is `record`.
fn reports(name: &str, record: &str) -> (String, String) {
    let d = std::env::temp_dir().join(format!("og-str-filtered-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(d.join("expansion_hunter")).unwrap();
    std::fs::write(d.join("expansion_hunter/S_eh_stranger.vcf"), record).unwrap();
    let input = og_summary::collect::Input {
        sample: "S".to_owned(),
        sample_dir: d.display().to_string(),
        declared_sex: None,
        assets: repo().join("assets").display().to_string(),
        group: og_summary::collect::Group::All,
        tables: repo().join("bin").display().to_string(),
    };
    let summary = dumps(
        &og_summary::collect::post::collect(&input).unwrap(),
        &Dump::default(),
    )
    .unwrap();
    let _ = std::fs::remove_dir_all(&d);
    let s = Summary::parse(&summary).unwrap();
    (text::report(&s).unwrap(), html::report(&s).unwrap())
}

/// A DMPK record with two spanning reads per allele.
fn dmpk(filter: &str, status: &str, counts: &str, ci: &str) -> String {
    format!(
        "chr19\t45770204\t.\tC\t<STR12>\t.\t{filter}\tREPID=DMPK;STR_STATUS={status};STR_NORMAL_MAX=34;STR_PATHOLOGIC_MIN=50\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t1/2:{counts}:{ci}:SPANNING/SPANNING:2/2:3/3:0/0\n"
    )
}

#[test]
fn a_filtered_normal_repeat_reads_not_assessed_in_both_reports() {
    let (txt, page) = reports(
        "pass-normal",
        &dmpk("PASS", "normal,normal", "5/12", "5-5/12-12"),
    );
    for doc in [&txt, &page] {
        assert!(
            !doc.contains("not assessed (ExpansionHunter filter"),
            "{doc}"
        );
    }
    let (txt, page) = reports(
        "lowdepth-normal",
        &dmpk("LowDepth", "normal,normal", "5/12", "5-5/12-12"),
    );
    for doc in [&txt, &page] {
        assert!(
            doc.contains("not assessed (ExpansionHunter filter LowDepth; Stranger: normal,normal)"),
            "{doc}"
        );
    }
}

#[test]
fn a_filtered_expansion_flag_reads_not_assessed_in_both_reports() {
    let (txt, page) = reports(
        "lowdepth-full",
        &dmpk("LowDepth", "normal,full_mutation", "5/80", "5-5/78-82"),
    );
    for doc in [&txt, &page] {
        assert!(
            doc.contains(
                "not assessed (ExpansionHunter filter LowDepth; Stranger: normal,full_mutation)"
            ),
            "{doc}"
        );
    }
    // The flagged line of the text report says it too, not the bare grade.
    let flagged = txt
        .lines()
        .find(|l| l.trim_start().starts_with("DMPK") && l.contains("5/80"))
        .unwrap_or_else(|| panic!("no DMPK line: {txt}"));
    assert!(flagged.contains("not assessed"), "{flagged}");
}

/// An FMR1 record with two spanning reads per allele.
fn fmr1(filter: &str) -> String {
    format!(
        "chrX\t147912050\t.\tG\t<STR95>\t.\t{filter}\tREPID=FMR1;STR_STATUS=normal,pre_mutation;STR_NORMAL_MAX=44;STR_PATHOLOGIC_MIN=201\tGT:REPCN:REPCI:SO:ADSP:ADFL:ADIR\t1/2:30/95:30-30/93-97:SPANNING/SPANNING:2/2:3/3:0/0\n"
    )
}

#[test]
fn a_filtered_call_under_a_locus_policy_reads_not_assessed_and_keeps_its_note() {
    let (txt, page) = reports("lowdepth-fmr1", &fmr1("LowDepth"));
    for doc in [&txt, &page] {
        assert!(
            doc.contains(
                "not assessed (ExpansionHunter filter LowDepth; Stranger: normal,pre_mutation)"
            ),
            "{doc}"
        );
        assert!(!doc.contains("uncertain (Stranger"), "{doc}");
        assert!(!doc.contains("follow-up (Stranger"), "{doc}");
    }
    let flagged = txt
        .lines()
        .find(|l| l.trim_start().starts_with("FMR1") && l.contains("30/95"))
        .unwrap_or_else(|| panic!("no FMR1 line: {txt}"));
    assert!(flagged.contains("not assessed"), "{flagged}");
    // The locus note stays beside the filtered reading.
    for doc in [&txt, &page] {
        assert!(
            doc.contains("does not resolve a clinical size range"),
            "{doc}"
        );
    }
}

#[test]
fn a_call_with_no_filter_result_is_not_graded_as_passed() {
    let (txt, page) = reports(
        "dot-normal",
        &dmpk(".", "normal,normal", "5/12", "5-5/12-12"),
    );
    for doc in [&txt, &page] {
        assert!(
            doc.contains(
                "not assessed (no ExpansionHunter filter result, FILTER .; Stranger: normal,normal)"
            ),
            "{doc}"
        );
        assert!(!doc.contains("within the usual size range"), "{doc}");
    }
}

/// A flagged call ExpansionHunter did not pass is not assessed, so the
/// flagged count is not "Outside the normal range (Stranger)" in either
/// report; the same call passed still is.
#[test]
fn a_filtered_flag_is_not_counted_outside_the_normal_range() {
    let passed = reports(
        "pass-full-badge",
        &dmpk("PASS", "normal,full_mutation", "5/80", "5-5/78-82"),
    );
    for doc in [&passed.0, &passed.1] {
        assert!(doc.contains("Outside the normal range (Stranger)"), "{doc}");
    }
    for (name, filter) in [("lowdepth-full-badge", "LowDepth"), ("dot-full-badge", ".")] {
        let (txt, page) = reports(
            name,
            &dmpk(filter, "normal,full_mutation", "5/80", "5-5/78-82"),
        );
        for doc in [&txt, &page] {
            assert!(
                !doc.contains("Outside the normal range (Stranger)"),
                "{doc}"
            );
            assert!(doc.contains("Repeat results to review"), "{doc}");
        }
    }
}
