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
