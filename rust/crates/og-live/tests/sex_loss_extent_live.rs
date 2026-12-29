//! The live page's mosaic sex-chromosome loss card for the two chrX calls
//! that are not a whole-X loss (step 33): `regional`, a change in part of
//! chrX, shows its reason and no share of the cells; `extent_unresolved`
//! keeps the pooled shares only as "if it is a loss of one X", with the
//! stretches in its reason. Both are flagged, as the reports colour them. A
//! detected whole-X loss is the control. Synthetic summaries.

use pycompat::json::{self, Value};

const REGIONAL: &str = "chrX allele fractions moved in part of the chromosome, not along all \
                        of it (each stretch's shift as the share of the cells it would be if \
                        one X were lost there, and 95% range: Xp 0% (0% to 6%), proximal Xq 0% \
                        (0% to 5%), distal Xq 30% (24% to 35%)): a change in part of chrX, \
                        such as a deletion); the data do not show a loss along the whole X above 10% of the \
                        cells; the share of the cells is not estimated";

const UNRESOLVED: &str = "chrX depth, pooled, read a loss above 10%, but its stretches do not \
                          show that it runs along all of chrX (each stretch's shift as the \
                          share of the cells it would be if one X were lost there, and 95% \
                          range: Xp too little data, proximal Xq too little data, distal Xq 30% \
                          (26% to 34%)): a loss of one X in a share of the cells or a change \
                          in part of chrX, such as a deletion; the pooled shares are what the \
                          shift would be if it were a loss of a whole X";

/// A woman's chrX section with `call` and `reason`; `shares` adds the pooled
/// depth and allele-fraction shares.
fn summary(call: &str, reason: &str, shares: bool) -> String {
    let shares = if shares {
        r#", "loss_depth": 0.3, "loss_depth_low": 0.26, "loss_depth_high": 0.34,
          "x_het_sites": 600, "loss_af": 0.28, "loss_af_low": 0.22, "loss_af_high": 0.34"#
    } else {
        ""
    };
    format!(
        r#"{{"databases": {{}}, "sections": {{"mosaic_sex_loss": {{"state": "ok",
        "title": "Mosaic loss of chromosome Y or X", "data": {{
          "call": "{call}", "chrom": "chrX", "reason": "{reason}",
          "depth_ratio": 0.85, "depth_ratio_expected": 1.0{shares}}}}}}}}}"#
    )
}

fn strs(v: Option<&Value>) -> Vec<String> {
    match v {
        Some(Value::Array(a)) => a
            .iter()
            .map(|x| match x {
                Value::Str(s) => s.clone(),
                other => panic!("{other:?}"),
            })
            .collect(),
        other => panic!("{other:?}"),
    }
}

struct Card {
    facts: Vec<(String, String)>,
    lines: Vec<String>,
    attention: bool,
}

/// The "mosaic" card of the results page.
fn card(summary: &str) -> Card {
    let v = json::loads(summary).unwrap();
    let out = og_live::results::build("S", &v, None).unwrap();
    let Value::Object(root) = &out else {
        panic!("{out:?}")
    };
    let Some(Value::Array(chapters)) = root.get("chapters") else {
        panic!("no chapters")
    };
    for ch in chapters {
        let Value::Object(ch) = ch else { continue };
        let Some(Value::Array(cards)) = ch.get("sections") else {
            continue;
        };
        for c in cards {
            let Value::Object(c) = c else { continue };
            if c.get("id") != Some(&Value::Str("mosaic".into())) {
                continue;
            }
            let Some(Value::Array(facts)) = c.get("facts") else {
                panic!("{c:?}")
            };
            return Card {
                facts: facts
                    .iter()
                    .map(|f| {
                        let f = strs(Some(f));
                        (f[0].clone(), f[1].clone())
                    })
                    .collect(),
                lines: strs(c.get("lines")),
                attention: c.get("attention") == Some(&Value::Bool(true)),
            };
        }
    }
    panic!("no mosaic card in {out:?}")
}

fn has(lines: &[String], text: &str) -> bool {
    lines.iter().any(|l| l.contains(text))
}

#[test]
fn a_change_in_part_of_chrx_shows_its_reason_and_no_share_of_the_cells() {
    let c = card(&summary("regional", REGIONAL, false));
    assert_eq!(
        c.facts,
        vec![(
            "chrX".to_owned(),
            "regional shift in chrX (does not show a whole-X loss)".to_owned()
        )]
    );
    assert!(
        has(&c.lines, "do not show a loss along the whole X"),
        "{:?}",
        c.lines
    );
    assert!(has(&c.lines, "distal Xq 30% (24% to 35%)"), "{:?}", c.lines);
    assert!(
        !c.lines.iter().any(|l| l.starts_with("From ")),
        "{:?}",
        c.lines
    );
    assert!(c.attention);
}

#[test]
fn a_chrx_change_of_unknown_extent_keeps_its_shares_only_as_a_whole_x_loss() {
    let c = card(&summary("extent_unresolved", UNRESOLVED, true));
    assert_eq!(
        c.facts,
        vec![(
            "chrX".to_owned(),
            "a chrX change whose extent is not known".to_owned()
        )]
    );
    assert!(
        has(&c.lines, "do not show that it runs along all of chrX"),
        "{:?}",
        c.lines
    );
    assert!(has(&c.lines, "Xp too little data"), "{:?}", c.lines);
    assert!(
        c.lines.iter().any(|l| l.starts_with(
            "From depth, if it is a loss of one X: share of the cells 30.0% (95% range 26.0% to 34.0% from the spread within this sample)"
        )),
        "{:?}",
        c.lines
    );
    assert!(
        c.lines.iter().any(|l| l.starts_with(
            "From chrX allele fractions at 600 heterozygous sites, if it is a loss of one X: 28.0%"
        )),
        "{:?}",
        c.lines
    );
    assert!(
        !has(&c.lines, "share of the cells that lost"),
        "{:?}",
        c.lines
    );
    assert!(c.attention);
}

#[test]
fn a_whole_x_loss_keeps_its_estimate() {
    let c = card(&summary("detected", "lost one X in 30% of the cells", true));
    assert_eq!(c.facts, vec![("chrX".to_owned(), "detected".to_owned())]);
    assert!(
        has(
            &c.lines,
            "From depth: estimated share of the cells that lost one X 30.0%"
        ),
        "{:?}",
        c.lines
    );
    assert!(!has(&c.lines, "if it is a loss"), "{:?}", c.lines);
    assert!(c.attention);
}
