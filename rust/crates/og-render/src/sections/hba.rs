//! Step 35's HBA1 and HBA2 count from read depth (alpha-thalassaemia), one
//! line in both reports.

use pycompat::json::Value;

use crate::model::{Malformed, get, is_str, py};

/// Step 35's readings of four and of three genes, as `bin/cn_loci.tsv`
/// words them: the count is a total and says nothing of the genes on each
/// chromosome.
pub const FOUR_GENES: &str = "four alpha-globin genes in total: no net loss; a deletion balanced by a triplication on the other chromosome, and point variants such as Hb Constant Spring, are not excluded; a deletion that also takes in both control flanks (about 130 kb or more over chr16:100,001-230,000, as some 16p13.3 deletions do) lowers the flanks as much as the genes and is not seen by this count";
pub const THREE_GENES: &str = "three alpha-globin genes in total, one fewer than four (phase not read: most often one gene lost on one chromosome, as -a3.7 or -a4.2, a silent carrier; but two genes lost on one chromosome with a triplication on the other, --/aaa, also total three, and that carrier can pass on the double deletion)";
pub const MORE_GENES_SUFFIX: &str = " alpha-globin genes: an estimated copy gain, compatible with a triplication (as aaa/aa) or another configuration; no effect alone, but with a beta-thalassaemia variant it can make the anaemia worse (variable); the configuration and which chromosome carries it need a clinical test";
const LEGACY_MORE_GENES_SUFFIX: &str =
    " alpha-globin genes: more than four, a triplication (as aaa/aa)";

/// What older step 35 tables say for four and for three genes. They name a
/// genotype (aa/aa, -a/aa) that a depth total cannot give, so a record
/// saved by an older run is read as the total it is.
const LEGACY: [(&str, &str); 2] = [
    (
        "four alpha-globin genes (aa/aa): no deletion seen",
        FOUR_GENES,
    ),
    (
        "three alpha-globin genes: one gene lost on one chromosome (-a/aa, as -a3.7 or -a4.2), a silent carrier",
        THREE_GENES,
    ),
];

/// The stored message, with an older reading of four or three genes
/// replaced by today's; the rest (the "unconfirmed" note) stays.
fn current(message: String) -> String {
    if let Some(updated) = LEGACY
        .iter()
        .find_map(|(old, new)| message.strip_prefix(old).map(|rest| format!("{new}{rest}")))
    {
        return updated;
    }
    if let Some((count, rest)) = message.split_once(LEGACY_MORE_GENES_SUFFIX)
        && !count.is_empty()
        && count.bytes().all(|b| b.is_ascii_digit())
    {
        return format!("{count}{MORE_GENES_SUFFIX}{rest}");
    }
    message
}

/// `HBA1 and HBA2 together (alpha-globin genes, from depth): ...`.
pub fn hba_line(h: &Value) -> Result<String, Malformed> {
    let at = |k: &str| get(h, k, "sections.parascopy.data.hba");
    let or = |k: &str, d: &str| at(k).and_then(|v| v.map_or(Ok(d.to_owned()), py));
    let value = if is_str(at("status")?, "called") {
        format!(
            "{} ({}; estimate {})",
            or("alpha_globin_genes", ".")?,
            current(or("message", ".")?),
            or("estimate", ".")?
        )
    } else {
        or("message", "not assessed")?
    };
    Ok(format!(
        "HBA1 and HBA2 together (alpha-globin genes, from depth): {value}"
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_readings_here_are_the_catalogs() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin/cn_loci.tsv");
        let catalog = std::fs::read_to_string(path).unwrap();
        assert!(catalog.contains(&format!("|4={FOUR_GENES}|")));
        assert!(catalog.contains(&format!("|3={THREE_GENES}; unconfirmed: ")));
        assert!(catalog.contains(&format!("|more={{n}}{MORE_GENES_SUFFIX}\t")));
    }

    #[test]
    fn legacy_gain_message_updates_and_preserves_copy_count() {
        let saved = pycompat::json::loads(
            r#"{"status":"called","alpha_globin_genes":"5","estimate":"5.1","message":"5 alpha-globin genes: more than four, a triplication (as aaa/aa)"}"#,
        )
        .unwrap();
        let line = hba_line(&saved).unwrap();
        assert!(
            line.contains("5 alpha-globin genes: an estimated copy gain"),
            "{line}"
        );
        assert!(line.contains("beta-thalassaemia"), "{line}");
        assert!(line.contains("need a clinical test"), "{line}");
        assert!(!line.contains("more than four"), "{line}");

        let six = pycompat::json::loads(
            r#"{"status":"called","alpha_globin_genes":"6","estimate":"6.0","message":"6 alpha-globin genes: more than four, a triplication (as aaa/aa)"}"#,
        )
        .unwrap();
        let line6 = hba_line(&six).unwrap();
        assert!(
            line6.contains("6 alpha-globin genes: an estimated copy gain"),
            "{line6}"
        );
    }
}
