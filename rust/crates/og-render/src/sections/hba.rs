//! Step 35's HBA1 and HBA2 count from read depth (alpha-thalassaemia), one
//! line in both reports.

use pycompat::json::Value;

use crate::model::{Malformed, get, is_str, py};

/// Step 35's readings of four and of three genes, as `bin/cn_loci.tsv`
/// words them: the count is a total and says nothing of the genes on each
/// chromosome.
pub const FOUR_GENES: &str = "four alpha-globin genes in total: no net loss; a deletion balanced by a triplication on the other chromosome, and point variants such as Hb Constant Spring, are not excluded";
pub const THREE_GENES: &str = "three alpha-globin genes in total, one fewer than four (phase not read: most often one gene lost on one chromosome, as -a3.7 or -a4.2, a silent carrier; but two genes lost on one chromosome with a triplication on the other, --/aaa, also total three, and that carrier can pass on the double deletion)";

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
    LEGACY
        .iter()
        .find_map(|(old, new)| message.strip_prefix(old).map(|rest| format!("{new}{rest}")))
        .unwrap_or(message)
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
    }
}
