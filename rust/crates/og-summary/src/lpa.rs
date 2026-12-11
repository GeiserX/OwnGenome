//! Interpret the Lp(a) markers without assigning an ancestry-specific effect
//! to the person. Reuse these rules when reading older saved summaries.

use pycompat::json::Value;

pub const G_MARKER: &str = "rs10455872";
pub const C_MARKER: &str = "rs3798220";
pub const C_MARKER_CAVEAT: &str =
    "The association of rs3798220 C with Lp(a) differs across study populations (PMID 27831500).";
/// rs10455872's association was found in people of European descent
/// (assets/traits.tsv, PMIDs 20032323 and 27831500).
pub const G_MARKER_CAVEAT: &str = "The rs10455872 association comes from studies of people of \
European descent, and its size may differ in other populations.";
pub const G_MARKER_ABSENT: &str =
    "Not carrying the rs10455872 G allele does not rule out a raised Lp(a).";

pub fn allele_copies(status: &str, genotype: &str, allele: &str) -> Option<i128> {
    if status != "called" {
        return None;
    }
    let mut bases = genotype.split(['/', '|']);
    let (a, b) = (bases.next()?, bases.next()?);
    if bases.next().is_some()
        || ![a, b]
            .iter()
            .all(|base| matches!(*base, "A" | "C" | "G" | "T"))
    {
        return None;
    }
    Some(i128::from(a == allele) + i128::from(b == allele))
}

fn field<'a>(v: &'a Value, key: &str) -> Option<&'a Value> {
    let Value::Object(o) = v else { return None };
    o.get(key)
}

fn text<'a>(v: &'a Value, key: &str) -> &'a str {
    match field(v, key) {
        Some(Value::Str(s)) => s,
        _ => "",
    }
}

pub struct Evidence {
    pub g_copies: Option<i128>,
    pub low_kiv2: bool,
}

impl Evidence {
    pub fn has_signal(&self) -> bool {
        self.g_copies.is_some_and(|n| n > 0) || self.low_kiv2
    }

    pub fn message(&self) -> String {
        let mut reasons = Vec::new();
        if let Some(n) = self.g_copies.filter(|n| *n > 0) {
            reasons.push(format!(
                "{n} G {} at {G_MARKER}",
                if n == 1 { "copy" } else { "copies" }
            ));
        }
        if self.low_kiv2 {
            reasons.push("a low total KIV-2 repeat count".to_owned());
        }
        const MEASURE: &str = "A blood test measures your Lp(a) level.";
        let mut out = if reasons.is_empty() {
            String::new()
        } else {
            format!(
                "Associated with higher Lp(a) in studies: {}. ",
                reasons.join(" and ")
            )
        };
        match self.g_copies {
            Some(n) if n > 0 => out += &format!("{G_MARKER_CAVEAT} "),
            Some(0) => out += &format!("{G_MARKER_ABSENT} "),
            _ => {}
        }
        out + MEASURE
    }
}

pub fn evidence(data: &Value) -> Evidence {
    let g_copies = match field(data, "variants") {
        Some(Value::Array(rows)) => rows
            .iter()
            .find(|row| text(row, "rsid") == G_MARKER)
            .and_then(|row| allele_copies(text(row, "status"), text(row, "genotype"), "G")),
        _ => None,
    };
    Evidence {
        g_copies,
        low_kiv2: text(data, "status") == "estimated" && text(data, "class") == "low",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rs10455872_carries_its_study_population_either_way() {
        let msg = |g_copies, low_kiv2| Evidence { g_copies, low_kiv2 }.message();
        assert_eq!(
            msg(Some(1), false),
            format!(
                "Associated with higher Lp(a) in studies: 1 G copy at rs10455872. {G_MARKER_CAVEAT} \
                 A blood test measures your Lp(a) level."
            )
        );
        assert!(msg(Some(2), true).contains(G_MARKER_CAVEAT));
        assert_eq!(
            msg(Some(0), false),
            format!("{G_MARKER_ABSENT} A blood test measures your Lp(a) level.")
        );
        assert_eq!(
            msg(Some(0), true),
            format!(
                "Associated with higher Lp(a) in studies: a low total KIV-2 repeat count. {G_MARKER_ABSENT} \
                 A blood test measures your Lp(a) level."
            )
        );
        // Not called: nothing is said about the marker.
        assert_eq!(msg(None, false), "A blood test measures your Lp(a) level.");
        assert!(G_MARKER_CAVEAT.contains("European descent"));
    }

    #[test]
    fn ancestry_dependent_marker_never_triggers_the_signal() {
        let cases = [
            (r#""rs3798220","genotype":"T/C""#, "not assessed", false),
            (r#""rs3798220","genotype":"C/C""#, "not assessed", false),
            (r#""rs10455872","genotype":"A|G""#, "not assessed", true),
            (r#""rs3798220","genotype":"C/C""#, "estimated", true),
        ];
        for (marker, status, signal) in cases {
            let input = pycompat::json::loads(&format!(
                r#"{{"status":"{status}","class":"low","flag":"high","risk_alleles":2,"variants":[{{"rsid":{marker},"status":"called"}}]}}"#
            )).unwrap();
            let checked = evidence(&input);
            assert_eq!(checked.has_signal(), signal);
            assert!(!checked.message().contains(C_MARKER));
        }
    }
}
