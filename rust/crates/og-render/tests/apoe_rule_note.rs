//! The APOE genotype rule's line reads odds ratios. Its note says they are
//! odds ratios of case-control studies of people of European descent, not a
//! lifetime risk. The HTML table shows it under the reading; the text report
//! and the live results (which take these lines) show it on the line.

use og_render::sections::apoe::text_lines;

const NOTE: &str = "Odds ratios of Alzheimer's disease against e3/e3 from a meta-analysis of studies of people of European descent: odds ratios of those case-control studies, not a lifetime risk.";

fn rows(note: &str) -> Vec<pycompat::json::Value> {
    let v = pycompat::json::loads(&format!(
        r#"[{{"trait": "APOE allele (rs429358, Cys112Arg)", "rsid": "rs429358", "genotype": "T/C",
             "reading": "Arg112 on one copy, the e4 change.", "note": "A site note."}},
            {{"trait": "APOE alleles (e2, e3, e4, and the rare e1)", "rsid": "rs429358+rs7412",
             "genotype": "e3/e4", "reading": "One e4 copy: odds ratio about 3 against e3/e3.",
             "note": "{note}"}}]"#
    ))
    .unwrap();
    match v {
        pycompat::json::Value::Array(a) => a,
        _ => unreachable!(),
    }
}

#[test]
fn the_apoe_rule_line_carries_its_studies_and_limits() {
    let out = text_lines(&rows(NOTE)).unwrap();
    let rule = out
        .iter()
        .find(|l| l.contains("rs429358+rs7412"))
        .expect("the rule's line");
    assert!(
        rule.ends_with(&format!("odds ratio about 3 against e3/e3. {NOTE}")),
        "the odds ratio without its studies and limits: {rule}"
    );
    // A site line keeps its reading alone, as before.
    let site = out
        .iter()
        .find(|l| l.contains("(rs429358):"))
        .expect("the site's line");
    assert!(!site.contains("A site note."), "{site}");
}

#[test]
fn a_rule_without_a_note_reads_as_before() {
    let out = text_lines(&rows("")).unwrap();
    let rule = out.iter().find(|l| l.contains("rs429358+rs7412")).unwrap();
    assert!(
        rule.ends_with("odds ratio about 3 against e3/e3."),
        "{rule}"
    );
}
