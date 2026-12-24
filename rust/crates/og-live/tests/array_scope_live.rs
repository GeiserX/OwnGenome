//! A run on a genotyping array's calls: the live page says that positions
//! the array does not type were not tested, so an empty screen is not read
//! as a negative result. Synthetic summary.

use pycompat::json::{self, Value};

const UNTYPED: &str = "Variants at positions the genotyping array does not type: only the array's \
preselected sites were tested, so a missing finding is not a negative result";

#[test]
fn the_live_page_lists_the_positions_an_array_does_not_type() {
    let summary = format!(
        r#"{{"databases": {{}}, "not_assessed": ["{UNTYPED}"], "sections": {{
        "clinvar": {{"state": "ok", "title": "ClinVar screen",
          "partial": "partial: genotyping array, only its preselected sites were typed",
          "data": {{"hits": []}}}}}}}}"#
    );
    let v = json::loads(&summary).unwrap();
    let out = og_live::results::build("S", &v, None).unwrap();
    let Value::Object(root) = &out else {
        panic!("{out:?}")
    };
    let Some(Value::Array(lines)) = root.get("not_assessed") else {
        panic!("no not_assessed in {out:?}")
    };
    assert!(
        lines.iter().any(|l| l == &Value::Str(UNTYPED.into())),
        "{lines:?}"
    );
}

/// An exome's ClinVar screen covers only the capture targets: the live page
/// carries the summary's mark, so its count is not read as a whole-genome
/// screen. A whole genome has no mark.
#[test]
fn the_live_page_shows_the_capture_limit_of_an_exome_clinvar_screen() {
    let mark = "partial: exome, limited to the capture targets";
    let page = |partial: &str| {
        let summary = format!(
            r#"{{"databases": {{}}, "sections": {{"clinvar": {{"state": "ok",
            "title": "ClinVar screen", {partial} "data": {{"hits": []}}}}}}}}"#
        );
        let v = json::loads(&summary).unwrap();
        let out = og_live::results::build("S", &v, None).unwrap();
        json::dumps(&out, &json::Dump::default()).unwrap()
    };
    let line = format!("ClinVar screen: {mark}");
    let exome = page(&format!(r#""partial": "{mark}","#));
    assert!(exome.contains(&line), "{exome}");
    assert!(!page("").contains(mark));
}
