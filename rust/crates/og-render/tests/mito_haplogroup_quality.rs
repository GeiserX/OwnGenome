//! Both reports showed the mitochondrial haplogroup with a green Complete
//! badge and no word of how well it fit the tree, so a weak fit read like a
//! strong one. They now show HaploGrep's Quality with the tree, and call the
//! haplogroup tentative at HaploGrep's moderate (0.80 to 0.90) and low
//! (0.80 or less) bands.

use og_render::model::Summary;
use og_render::sections::haplogroups::MT_TREE;
use og_render::{html, text};

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

fn both(quality: &str) -> (String, String) {
    let data = if quality.is_empty() {
        r#"{"haplogroup": "H1a", "explore": []}"#.to_owned()
    } else {
        format!(r#"{{"haplogroup": "H1a", "quality": "{quality}", "explore": []}}"#)
    };
    let json = format!(
        r#"{{
 "schema_version": 2, "sample": "S1", "generated_utc": "2026-11-06 12:00 UTC",
 "run": {{"started_utc": "2026-11-06 10:00 UTC", "declared_sex": "male"}},
 "databases": {{"clinvar_release": "2026-10-01", "cpsr_clinvar_release": null, "hla_database": null}},
 "manifest": [],
 "sections": {{
  "coverage": {{"title": "Coverage (mosdepth)", "state": "ok", "step": "16b", "source": "qc/S1.mosdepth.summary.txt",
               "file_date": "2026-11-06 11:00:00", "note": null, "data": {{"mean_depth": 31.25}}}},
  "haplogroup": {{"title": "Mitochondrial haplogroup", "state": "ok", "step": "12", "source": "mito/S1_haplogroup.txt",
               "file_date": "2026-11-06 11:00:00", "note": null, "data": {data}}}
 }},
 "cyp2d6": null, "not_run": [], "not_assessed": []
}}"#
    );
    let s = Summary::parse(&json).expect("a summary");
    (
        text::report(&s).expect("the text report"),
        html::report(&s).expect("the HTML report"),
    )
}

#[test]
fn red_first_both_reports_show_the_fit_and_its_band() {
    for (q, want) in [
        ("0.9712", "0.9712 on phylotree-fu-rcrs@1.2"),
        (
            "0.8512",
            "0.8512 on phylotree-fu-rcrs@1.2: moderate, so the haplogroup is tentative",
        ),
        (
            "0.7400",
            "0.7400 on phylotree-fu-rcrs@1.2: low, so the haplogroup is tentative",
        ),
        ("", "not recorded (tree phylotree-fu-rcrs@1.2)"),
    ] {
        let (txt, page) = both(q);
        assert!(
            txt.contains(&format!("  Fit to the tree (HaploGrep quality): {want}\n")),
            "{q}: {txt}"
        );
        assert!(page.contains("Fit to the tree (HaploGrep quality)"), "{q}");
        assert!(page.contains(want), "{q}: the HTML report lacks {want}");
    }
    let (txt, _) = both("0.9712");
    assert!(!txt.contains("tentative"), "{txt}");
}

#[test]
fn the_tree_named_is_the_one_both_step_12_paths_use() {
    for f in [
        "scripts/12-mito-haplogroup.sh",
        "modules/local/mito_haplogroup/main.nf",
    ] {
        let src = std::fs::read_to_string(format!("{REPO}/{f}")).unwrap();
        assert!(
            src.contains(&format!("--tree {MT_TREE}")),
            "{f} does not classify on {MT_TREE}"
        );
    }
}
