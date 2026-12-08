//! Interpret the Lp(a) markers without assigning an ancestry-specific effect
//! to the person. Reuse these rules when reading older saved summaries.

use pycompat::json::Value;

pub const G_MARKER: &str = "rs10455872";
pub const C_MARKER: &str = "rs3798220";
pub const C_MARKER_CAVEAT: &str =
    "The association of rs3798220 C with Lp(a) differs across study populations (PMID 27831500).";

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

/// What step 46 read of the KIV-2 4925G>A variant, when it read the base:
/// `present` or `uncertain` (`not seen`, too little depth and not assessed
/// say nothing either way and add nothing to the message).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NullAllele {
    Present,
    Uncertain,
}

pub struct Evidence {
    pub g_copies: Option<i128>,
    pub low_kiv2: bool,
    pub null_allele: Option<NullAllele>,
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
        // The variant points the other way: it goes with a lower Lp(a) and is
        // commonest with small isoforms, the ones a low KIV-2 count goes with
        // (Coassin 2017, PMID 28444229). The flag stays; the message says so.
        let against = match self.null_allele {
            Some(NullAllele::Present) => {
                " The KIV-2 4925G>A variant was also detected: in studies it lowers Lp(a) and \
                 is commonest with small isoforms (PMID 28444229), so these findings point both \
                 ways and a measured Lp(a) is the way to know."
            }
            Some(NullAllele::Uncertain) => {
                " The KIV-2 4925G>A variant may also be there (its reading is uncertain): in \
                 studies it lowers Lp(a) and is commonest with small isoforms (PMID 28444229), \
                 so a measured Lp(a) is the way to know."
            }
            None => "",
        };
        if reasons.is_empty() {
            MEASURE.to_owned()
        } else {
            format!(
                "Associated with higher Lp(a) in studies: {}.{against} {MEASURE}",
                reasons.join(" and ")
            )
        }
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
    let null_allele = field(data, "null_allele").and_then(|m| match text(m, "status") {
        "present" => Some(NullAllele::Present),
        "uncertain" => Some(NullAllele::Uncertain),
        _ => None,
    });
    Evidence {
        g_copies,
        low_kiv2: text(data, "status") == "estimated" && text(data, "class") == "low",
        null_allele,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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

    /// A low KIV-2 count raises the flag; a 4925G>A variant read beside it
    /// keeps the flag but is named in the message, present and uncertain in
    /// their own words, and a variant not seen adds nothing.
    #[test]
    fn a_4925_variant_beside_a_low_kiv2_count_is_named_in_the_message() {
        let with = |null: &str| {
            evidence(
                &pycompat::json::loads(&format!(
                    r#"{{"status":"estimated","class":"low","null_allele":{{"marker":"LPA_KIV2_4925","status":"{null}"}},"variants":[]}}"#
                ))
                .unwrap(),
            )
        };
        let present = with("present");
        assert!(present.has_signal());
        let m = present.message();
        assert!(
            m.starts_with("Associated with higher Lp(a) in studies: a low total KIV-2 repeat count. The KIV-2 4925G>A variant was also detected: in studies it lowers Lp(a)"),
            "{m}"
        );
        assert!(m.contains("a measured Lp(a) is the way to know"), "{m}");
        assert!(
            m.ends_with("A blood test measures your Lp(a) level."),
            "{m}"
        );
        let uncertain = with("uncertain");
        assert!(uncertain.has_signal());
        let m = uncertain.message();
        assert!(
            m.contains("The KIV-2 4925G>A variant may also be there (its reading is uncertain)"),
            "{m}"
        );
        assert!(!m.contains("was also detected"), "{m}");
        for quiet in ["not seen", "too little depth", "not assessed"] {
            let e = with(quiet);
            assert!(e.has_signal());
            assert_eq!(
                e.message(),
                "Associated with higher Lp(a) in studies: a low total KIV-2 repeat count. A blood test measures your Lp(a) level.",
                "{quiet}"
            );
        }
        // No signal, no counterweight: the message stays the bare advice.
        let typical = evidence(
            &pycompat::json::loads(
                r#"{"status":"estimated","class":"typical","null_allele":{"status":"present"},"variants":[]}"#,
            )
            .unwrap(),
        );
        assert!(!typical.has_signal());
        assert_eq!(typical.message(), "A blood test measures your Lp(a) level.");
    }
}
