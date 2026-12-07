//! The Alzheimer's disease score PGS000334 is driven mostly by the two APOE
//! sites, so its percentile can reveal the APOE result. Both reports keep it
//! behind the APOE warning: last in the text report, after the warning, and
//! folded away in the HTML report. The other scores stay in the open table.

use og_render::model::Summary;
use og_render::{html, text};

fn summary() -> Summary {
    Summary::parse(
        r#"{
        "schema_version": 2, "sample": "S1", "generated_utc": "2026-01-02 03:04 UTC",
        "run": {"started_utc": "2026-01-02 02:00 UTC", "declared_sex": "male"},
        "databases": {"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null},
        "cyp2d6": null, "manifest": [], "not_run": [], "not_assessed": [],
        "sections": {"prs": {"title": "prs", "step": "25", "state": "ok",
            "source": "prs/S1_prs_summary.tsv", "file_date": null, "note": null,
            "data": {"adjusted": true, "ancestry": {"population": "EUR", "panel": "HGDP+1kGP"},
            "scores": [
            {"condition": "Late-onset Alzheimer's disease", "pgs_id": "PGS000334", "score": "1.5",
             "matched": "22", "total": "22", "percentile": "97.5", "group": "EUR"},
            {"condition": "Coronary artery disease", "pgs_id": "PGS000018", "score": "0.2",
             "matched": "1000", "total": "1100", "percentile": "41", "group": "EUR"}
            ]}}}
    }"#,
    )
    .unwrap()
}

#[test]
fn the_alzheimer_score_stays_behind_the_apoe_warning() {
    let s = summary();
    let txt = text::report(&s).unwrap();
    let warn = txt
        .find("The Alzheimer's disease score (PGS000334) is driven mostly by the two APOE sites");
    let row = txt.find("Late-onset Alzheimer's disease");
    let other = txt.find("Coronary artery disease").unwrap();
    assert!(warn.is_some(), "{txt}");
    assert!(warn < row && other < warn.unwrap(), "{txt}");

    let page = html::report(&s).unwrap();
    // The open table holds the other score; the Alzheimer row is inside the
    // fold that carries the warning.
    let cad = page.find("Coronary artery disease").unwrap();
    let fold = cad
        + page[cad..]
            .find("<details")
            .expect("a fold after the open table");
    let alz = page.rfind("Late-onset Alzheimer").unwrap();
    assert!(fold < alz, "{page}");
    // The PRS card's open table (from its title to the fold) has no
    // Alzheimer row. The percentile chart is outside this interim.
    let table = page[..cad].rfind("<table").unwrap();
    assert!(
        !page[table..fold].contains("Late-onset Alzheimer"),
        "{page}"
    );
    let summary_line = &page[fold..alz];
    assert!(
        summary_line.contains("can reveal the APOE result"),
        "{summary_line}"
    );
}
