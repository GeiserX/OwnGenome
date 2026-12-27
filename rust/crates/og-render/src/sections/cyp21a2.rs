//! Step 35's CYP21A2 call (congenital adrenal hyperplasia carriers): the
//! copies from depth and the six sites where CYP21A2 differs from its
//! pseudogene CYP21A1P, one line in both reports.

use pycompat::json::Value;

use crate::model::{Malformed, get, is_str, py, truthy};

const LABEL: &str = "CYP21A2 (RCCX module, from depth and six PSV sites)";

/// The CYP21A2 line; not assessed only when the table says so or is not
/// there.
pub fn cyp21a2_line(c: Option<&Value>) -> Result<String, Malformed> {
    let Some(c) = c.filter(|c| truthy(c)) else {
        return Ok(format!(
            "{LABEL}: not assessed (step 35's <id>_cyp21a2_psv.tsv is not in this run's output)"
        ));
    };
    let at = |k: &str| get(c, k, "sections.parascopy.data.cyp21a2");
    let or = |k: &str| at(k).and_then(|v| v.map_or(Ok(".".to_owned()), py));
    if !is_str(at("status")?, "called") {
        let why = match at("message")?
            .filter(|v| truthy(v))
            .or(at("reason")?.filter(|v| truthy(v)))
        {
            Some(v) => py(v)?,
            None => ".".to_owned(),
        };
        let why = why.strip_prefix("not assessed: ").unwrap_or(&why);
        return Ok(format!("{LABEL}: not assessed ({why})"));
    }
    // A saved summary from before the screen held this back: fewer copies
    // than the usual two beside the finding `none` contradict each other,
    // so neither is printed.
    if let Some(why) =
        og_summary::collect::group_c::cyp21a2_contradiction(&or("cyp21a2_copies")?, &or("finding")?)
    {
        return Ok(format!("{LABEL}: not assessed ({why})"));
    }
    let mut value = format!(
        "{} CYP21A2 copies, module total {} of {}, finding {}",
        or("cyp21a2_copies")?,
        or("module_total")?,
        or("expected_total")?,
        or("finding")?
    );
    if let Some(v) = at("conversion_sites")?.filter(|v| !is_str(Some(v), ".")) {
        value += &format!(" at {}", py(v)?);
    }
    if let Some(v) = at("reading")?.filter(|v| !is_str(Some(v), ".")) {
        value += &format!(". Reading: {}", py(v)?);
    }
    Ok(format!("{LABEL}: {value}"))
}

#[cfg(test)]
mod tests {
    use super::{LABEL, cyp21a2_line};
    use pycompat::json::loads;

    /// A summary saved before the screen held this result back can give one
    /// gene copy beside the finding `none`. The line prints neither.
    #[test]
    fn a_saved_result_with_one_copy_and_no_finding_is_not_printed() {
        let line = |copies: &str, finding: &str| {
            let c = loads(&format!(
                r#"{{"status":"called","cyp21a2_copies":"{copies}","module_total":"3",
                "expected_total":"4","finding":"{finding}","reading":"."}}"#
            ))
            .unwrap();
            cyp21a2_line(Some(&c)).unwrap()
        };
        assert_eq!(
            line("1", "none"),
            format!(
                "{LABEL}: not assessed (the saved result gives 1 CYP21A2 copy beside the finding none, which contradict each other: run step 35 again)"
            )
        );
        assert!(
            line("0", "none").contains("not assessed (the saved result gives 0 CYP21A2 copies")
        );
        // The controls: two copies without a finding, and one copy with one.
        assert_eq!(
            line("2", "none"),
            format!("{LABEL}: 2 CYP21A2 copies, module total 3 of 4, finding none")
        );
        assert_eq!(
            line("1", "deletion"),
            format!("{LABEL}: 1 CYP21A2 copies, module total 3 of 4, finding deletion")
        );
    }
}
