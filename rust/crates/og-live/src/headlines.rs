//! The journal lead and the home page's open and closed versions.

use crate::results::{Finding, Level, data, list, str_val, string, text, val};
use crate::state::{get, obj, s};
use og_render::model::{Summary, num, truthy};
use og_summary::qc::{LOW_DEPTH_WARN, depth_text, low_depth};
use pycompat::{
    fmt::{fixed, general},
    json::Value,
};
use std::collections::BTreeSet;

pub(crate) struct LeadPart {
    pub text: String,
    bold: bool,
    pub names_act: bool,
}

impl LeadPart {
    fn new(text: impl Into<String>, bold: bool) -> Self {
        Self {
            text: text.into(),
            bold,
            names_act: false,
        }
    }

    pub(crate) fn json(self) -> Value {
        let mut part = vec![s(&self.text), Value::Bool(self.bold)];
        if self.names_act {
            part.push(s("act"));
        }
        Value::Array(part)
    }
}

fn screened(summary: &Summary) -> bool {
    ["clinvar", "clinical", "cpsr"]
        .iter()
        .any(|key| summary.section(key).state == og_render::model::State::Ok)
}

/// Whether a finding's text asks the reader to see a clinician: to confirm
/// it with a clinical test (or clinical testing), or for a follow-up such as
/// a cardiac check.
fn asks_a_clinician(text: &str) -> bool {
    let text = text.to_ascii_lowercase();
    [
        "clinician",
        "doctor",
        "genetic counsellor",
        "genetic counselor",
        "clinical test",
        "clinical confirmation",
    ]
    .iter()
    .any(|words| text.contains(words))
}

fn names(found: &[&Finding], limit: usize) -> String {
    let mut titles = found
        .iter()
        .take(limit)
        .map(|f| f.title.as_str())
        .collect::<Vec<_>>();
    let Some(last) = titles.pop() else {
        return String::new();
    };
    let mut names = if titles.is_empty() {
        last.to_owned()
    } else {
        format!("{} and {last}", titles.join(", "))
    };
    if found.len() > limit {
        names.push_str(&format!(", and {} more", found.len() - limit));
    }
    names
}

fn count(n: usize, one: &str, many: &str, capitalize: bool) -> String {
    let word = [
        "zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine",
    ]
    .get(n)
    .map_or_else(|| n.to_string(), |word| (*word).to_owned());
    let mut text = format!("{word} {}", if n == 1 { one } else { many });
    if capitalize {
        text[..1].make_ascii_uppercase();
    }
    text
}

pub(crate) fn lead(summary: &Summary, found: &[Finding]) -> Vec<LeadPart> {
    let by = |lv| found.iter().filter(|f| f.level == lv).collect::<Vec<_>>();
    let mut lead = Vec::new();
    let trust = by(Level::Trust);
    if !trust.is_empty() {
        lead.push(LeadPart::new("Read the data-quality section first: ", true));
        lead.push(LeadPart::new(format!("{}. ", names(&trust, 3)), false));
    }
    let act = by(Level::Act);
    if !act.is_empty() {
        lead.push(LeadPart::new(
            "Of everything this genome was screened for, ",
            false,
        ));
        lead.push(LeadPart::new(
            format!(
                "{} go to a doctor",
                count(act.len(), "finding should", "findings should", false)
            ),
            true,
        ));
        lead.push(LeadPart {
            text: format!(": {}. ", names(&act, 3)),
            bold: false,
            names_act: true,
        });
    } else if screened(summary) {
        // Only the Act level is empty: a result worth a look can still ask
        // for a clinician (a confirmation, a cardiac check).
        let clinician = by(Level::Review)
            .iter()
            .filter(|f| asks_a_clinician(&f.text))
            .count();
        lead.push(LeadPart::new(
            if clinician == 0 {
                "No finding in what these steps assessed is marked to act on; ".to_owned()
            } else {
                format!(
                    "No finding in what these steps assessed is marked to act on, but {} worth a \
                     look {} a clinician to confirm or follow up; ",
                    count(clinician, "result", "results", false),
                    if clinician == 1 { "asks" } else { "ask" }
                )
            },
            true,
        ));
        lead.push(LeadPart::new(
            "sections 8 and 9 say what they do not see. ",
            false,
        ));
    } else {
        lead.push(LeadPart::new(
            "The clinical screens have no result yet; ",
            true,
        ));
        lead.push(LeadPart::new(
            "section 9 lists the steps that did not run. ",
            false,
        ));
    }
    // A shallow genome: every negative above is weaker, whether or not a
    // finding goes to a doctor.
    let coverage = data(summary, "coverage");
    if let Some(depth) = low_depth(num(get(coverage, "mean_depth"))) {
        let on_target = matches!(get(coverage, "on_target"), Some(Value::Bool(true)));
        let callable = og_render::sections::coverage::callable_coverage(summary)
            .unwrap_or_else(|_| "Callable coverage was not measured".to_owned());
        lead.push(LeadPart::new(
            format!(
                "At a mean {}depth of {}×, under {}×, small-variant calls are less accurate, so a negative small-variant result is weaker. {callable}. ",
                if on_target { "on-target " } else { "" },
                depth_text(depth),
                general(LOW_DEPTH_WARN, 6)
            ),
            true,
        ));
    }
    let medicine = by(Level::Medicine);
    if !medicine.is_empty() {
        let genes = medicine
            .iter()
            .filter(|f| truthy(&f.gene))
            .map(|f| text(&f.gene))
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let verb = if medicine.len() == 1 { "bears" } else { "bear" };
        lead.push(LeadPart::new(
            count(medicine.len(), "medicine result", "medicine results", true),
            true,
        ));
        lead.push(LeadPart::new(
            format!(
                " {verb} on how drugs work ({}): tell whoever prescribes. ",
                genes.join(", ")
            ),
            false,
        ));
    }
    let carrier = by(Level::Carrier);
    if !carrier.is_empty() {
        lead.push(LeadPart::new(
            format!("A carrier of {}", names(&carrier, 2)),
            true,
        ));
        lead.push(LeadPart::new(
            ": carriers are not affected; it matters when a partner carries the same gene. ",
            false,
        ));
    }
    let review = by(Level::Review);
    if !review.is_empty() {
        lead.push(LeadPart::new(
            format!(
                "{} worth a look",
                count(review.len(), "result is", "results are", true)
            ),
            true,
        ));
        lead.push(LeadPart::new(format!(": {}. ", names(&review, 3)), false));
    }
    let coverage = data(summary, "coverage");
    let qc = data(summary, "sample_qc");
    if trust.is_empty() {
        let checked = string(qc, "contamination") == "ok" && string(qc, "sex_check") == "ok";
        let note = if checked {
            "the identity and contamination checks raised no flag."
        } else {
            "the identity and contamination checks have no result here: section 5 says why."
        };
        if let Some(depth) = match val(coverage, "mean_depth") {
            Value::Int(n) => Some(*n as f64),
            Value::Float(n) => Some(*n),
            Value::Bool(n) => Some(f64::from(u8::from(*n))),
            _ => None,
        } {
            let label =
                og_render::sections::coverage::depth_label_of(Some(val(coverage, "on_target")));
            lead.push(LeadPart::new(
                format!("{label} {}×; {note}", fixed(depth, 1)),
                false,
            ));
        } else {
            lead.push(LeadPart::new(
                format!("Read depth was not measured; {note}"),
                false,
            ));
        }
    }
    if let Some(last) = lead.last_mut() {
        last.text.truncate(last.text.trim_end().len());
    }
    lead
}

fn closed_segment(t: &str) -> String {
    const CLOSED: &str = "closed until opened on purpose";
    if t.trim_start().starts_with(':') {
        return format!(": {CLOSED}. ");
    }
    if let Some((start, end)) = t.find('(').zip(t.rfind(')')).filter(|(a, b)| a < b) {
        return format!("{}({CLOSED}){}", &t[..start], &t[end + 1..]);
    }
    if let Some((start, _)) = t.split_once(" of ") {
        return format!("{start} result, {CLOSED}");
    }
    format!("{CLOSED}. ")
}

pub(crate) fn overview(summary: &Summary, doc: &Value) -> Value {
    let veil = val(doc, "veil");
    let named = val(veil, "findings");
    let mut top: Vec<_> = list(val(doc, "findings"))
        .iter()
        .filter(|f| string(f, "level") != "info" && get(named, string(f, "id")).is_none())
        .collect();
    top.sort_by_key(|f| match string(f, "level") {
        "trust" => 0,
        "act" => 1,
        "medicine" => 2,
        "review" => 3,
        _ => 4,
    });
    let tags = list(val(veil, "lead"));
    let mut lead = String::new();
    let mut closed = String::new();
    for (i, part) in list(val(doc, "lead")).iter().map(list).enumerate() {
        let text = part.first().map_or("", str_val);
        lead.push_str(text);
        if part.get(2).is_some_and(|x| str_val(x) == "act") {
            closed.push_str(": closed until opened on purpose. ");
        } else if tags.get(i).is_some_and(truthy) {
            closed.push_str(&closed_segment(text));
        } else {
            closed.push_str(text);
        }
    }
    // The findings worth a look that ask a clinician to confirm or follow up,
    // as the lead counts them: the home headline says how many, never which.
    let follow_up = list(val(doc, "findings"))
        .iter()
        .filter(|f| string(f, "level") == "review" && asks_a_clinician(string(f, "text")))
        .count();
    let mut overview = obj([
        ("attention", val(doc, "attention").clone()),
        ("levels", val(doc, "levels").clone()),
        ("screened", Value::Bool(screened(summary))),
        ("follow_up", Value::Int(follow_up as i128)),
        (
            "top",
            Value::Array(
                top.into_iter()
                    .take(4)
                    .map(|f| obj(["id", "level", "title"].map(|key| (key, val(f, key).clone()))))
                    .collect(),
            ),
        ),
        ("lead", s(&lead)),
        ("lead_closed", s(&closed)),
    ]);
    let findings = list(val(doc, "findings"));
    if findings
        .iter()
        .any(|f| val(f, "close_with_act") == &Value::Bool(true))
        && let Value::Object(fields) = &mut overview
    {
        let total = findings
            .iter()
            .filter(|f| {
                string(f, "level") == "act" || val(f, "close_with_act") == &Value::Bool(true)
            })
            .count();
        fields.insert("act_gate_count".into(), Value::Int(total as i128));
    }
    overview
}

#[cfg(test)]
mod asks_a_clinician_tests {
    use super::asks_a_clinician;

    #[test]
    fn a_request_for_a_clinical_test_counts_as_asking_a_clinician() {
        // The texts the producers write (results/pgx.rs, results/sv.rs, and the
        // array-call evidence), each a request the reader takes to a clinician.
        for text in [
            "Before a drug CYP2D6 bears on is prescribed, ask for a clinical test of the gene.",
            "No drug guidance is given for CYP2C19; a clinical test can settle it.",
            "Its allele fraction is low for an inherited heterozygous variant. The fraction alone cannot establish origin. Confirmation still needs a clinical test.",
            "Genotyping array call. Confirm with clinical testing",
            "Discuss it with a clinician.",
        ] {
            assert!(asks_a_clinician(text), "{text}");
        }
        assert!(!asks_a_clinician("Read the evidence and its caveat below."));
    }

    #[test]
    fn lead_warns_when_depth_unmeasured_and_stale_screen_does_not_claim_clear() {
        use super::{lead, screened};
        use og_render::model::Summary;

        // VCF-only / unmeasured depth with no sample_qc must not stay silent on quality.
        let no_qc = Summary::parse(r#"{"sections":{"clinvar":{"state":"ok","data":{"hits":[]}}}}"#)
            .unwrap();
        let parts: String = lead(&no_qc, &[]).into_iter().map(|p| p.text).collect();
        assert!(
            parts.to_ascii_lowercase().contains("depth")
                || parts.to_ascii_lowercase().contains("quality"),
            "lead must emit a quality caveat when depth was never measured: {parts:?}"
        );

        // Failed ClinVar + stale CPSR must NOT count as a fresh screen.
        let stale = Summary::parse(
            r#"{"sections":{"clinvar":{"state":"failed","data":{}},"cpsr":{"state":"stale","data":{}}}}"#,
        )
        .unwrap();
        assert!(!screened(&stale), "stale CPSR must not satisfy screened()");
    }
}
