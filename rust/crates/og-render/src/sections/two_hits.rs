//! The genes a called deletion and a small variant both reach (og summary
//! collect's two-hit rule), shown under the carrier list: each gene with
//! its verdict, then which deletion callers were read.

use crate::model::Malformed;
use crate::sections::clinvar::D;

/// `"; ".join(items)` of a list of strings.
fn joined(v: &D<'_>) -> Result<String, Malformed> {
    let items = v.items()?;
    let parts: Vec<&str> = items.iter().map(D::string).collect::<Result<_, _>>()?;
    Ok(parts.join("; "))
}

/// Source and file diagnostics saved alongside a provisional assessment.
pub fn evidence_notes(row: &D<'_>) -> Result<String, Malformed> {
    row.opt("evidence_notes")?
        .as_ref()
        .map_or_else(|| Ok(String::new()), joined)
}

/// What an empty list of genes means: the pairing did not run.
pub const NOT_CHECKED: &str = "not checked: a called deletion is not paired with a small variant of the same gene, so read the deletion findings beside this list";

/// The lines, none for a summary written before the rule.
pub fn lines(t: Option<&D<'_>>) -> Result<Vec<String>, Malformed> {
    let Some(t) = t.filter(|t| t.truthy()) else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    let genes = t.at("genes")?;
    for x in genes.items()? {
        // This legacy combination has no qualifying pair of sequence calls.
        let meaning = og_summary::collect::phase::UNCLEAR;
        out.push(format!(
            "{} ({}); {meaning}",
            x.s("gene")?,
            x.s("condition")?
        ));
    }
    // og summary collect no longer pairs a called deletion with a small
    // variant of the same gene, so an empty list is no negative result.
    let found = if genes.truthy() {
        format!("{} gene(s); ", genes.len()?)
    } else {
        format!("{NOT_CHECKED}; ")
    };
    let read = joined(&t.at("deletions_read")?)?;
    let read = if read.is_empty() {
        "no caller".to_owned()
    } else {
        read
    };
    let not_read = t.at("deletions_not_read")?;
    let not_read = if not_read.truthy() {
        format!("; not read: {}", joined(&not_read)?)
    } else {
        String::new()
    };
    let title = "Deletion and sequence findings across callers";
    out.push(format!(
        "{title}: {found}deletions read from {read}{not_read}"
    ));
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_empty_list_says_the_pairing_was_not_checked() {
        let v = pycompat::json::loads(
            r#"{"genes": [], "deletions_read": ["AnnotSV class 4 and 5 deletions (step 05)"],
                "deletions_not_read": []}"#,
        )
        .unwrap();
        let lines = lines(Some(&D::new(&v, "carrier.two_hits"))).unwrap();
        assert_eq!(lines.len(), 1, "{lines:?}");
        assert!(!lines[0].contains("none found"), "{}", lines[0]);
        assert!(lines[0].contains("not checked"), "{}", lines[0]);
        assert!(lines[0].contains("AnnotSV"), "{}", lines[0]);
    }
}
