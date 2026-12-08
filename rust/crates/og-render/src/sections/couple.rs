//! Step 39's couple carrier screen: the counts, then each shared and
//! X-linked gene with the chance for a child and both partners' findings.

use crate::model::{Card, HtmlPart, Line, Malformed, State, Summary};
use crate::notes::COUPLE_NOTE;
use crate::sections::clinvar::D;
use crate::{html, text};

/// What follows a count of rows of which `m` rest on such a change.
fn rest_on(m: &str) -> String {
    match m {
        "0" => String::new(),
        m => format!(" ({m} of these rest on a change that was flagged or not checked)"),
    }
}

/// How many rows of the list `key` rest on a change that step 06's cDNA read
/// check flagged or did not check, each row once. A table without the check's
/// columns says nothing of it, so each of its rows counts.
fn doubtful(d: &D<'_>, key: &str) -> Result<usize, Malformed> {
    let Some(list) = d.get(key)? else {
        return Ok(0);
    };
    let mut n = 0;
    for x in list.items()? {
        let mut sure = true;
        for side in ["own_cdna_check", "partner_cdna_check"] {
            sure &= match x.opt(side)? {
                Some(v) => matches!(v.text()?.as_str(), "clear" | "."),
                None => false,
            };
        }
        n += usize::from(!sure);
    }
    Ok(n)
}

/// The lines, the same in both reports; the last is [`COUPLE_NOTE`].
pub fn lines(d: &D<'_>) -> Result<Vec<String>, Malformed> {
    let partner = match d.opt("partner")? {
        Some(p) => p.text()?,
        None => "the partner".to_owned(),
    };
    let count = |k: &str| -> Result<usize, Malformed> { d.get(k)?.map_or(Ok(0), |v| v.len()) };
    let one = d.s_or("one_partner", "0")?;
    // Null or missing, but not 0: the table does not say.
    let one_doubtful = match d.s_or_none("one_partner_unconfirmed")? {
        m if m == "None" => one.clone(),
        m => m,
    };
    let mut out = vec![format!(
        "Partner: {partner}. Genes where both carry a change: {}{}; X-linked findings: {}{}; genes where only \
         one partner carries a change: {one}{}",
        count("shared")?,
        rest_on(&doubtful(d, "shared")?.to_string()),
        count("x_linked")?,
        rest_on(&doubtful(d, "x_linked")?.to_string()),
        rest_on(&one_doubtful)
    )];
    for (label, key) in [("Shared", "shared"), ("X-linked", "x_linked")] {
        let Some(list) = d.get(key)? else { continue };
        for x in list.items()? {
            let current = !x.s_or("genotype_model", "")?.is_empty();
            let risk = if current {
                x.s("risk")?
            } else {
                "assessment needs update".to_owned()
            };
            let mut line = format!(
                "{label}: {} ({}): {}. This sample: {}. {partner}: {}",
                x.s("gene")?,
                x.s("condition")?,
                risk,
                x.s("own")?,
                x.s("partner_findings")?
            );
            let explanation = if current {
                x.s_or("explanation", "")?
            } else {
                "Rerun step 39 for a condition-specific assessment.".to_owned()
            };
            if !explanation.is_empty() {
                line.push_str(". ");
                line.push_str(&explanation);
            }
            out.push(line);
        }
    }
    out.push(COUPLE_NOTE.to_owned());
    Ok(out)
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "couple", Some("Couple Carrier Screen (step 39)"))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        let d = D::of(&s.section("couple"));
        w.extend(lines(&d)?.iter().map(|l| format!("  {l}")));
        w.push(String::new());
    }
    Ok(w)
}

/// The HTML report's card, when the screen ran or its step failed.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("couple");
    if sec.state == State::Missing {
        return Ok(HtmlPart::default());
    }
    let mut body = lines(&D::of(&sec))?;
    body.pop();
    let card = html::card(
        &sec,
        Card {
            title: "Couple Carrier Screen".to_owned(),
            full: true,
            caveats: vec![COUPLE_NOTE],
            body: body.into_iter().map(Line::Para).collect(),
            ..Card::default()
        },
    )?;
    Ok(HtmlPart {
        cards: vec![card],
        files: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use pycompat::json::loads;

    type Checks<'a> = Option<(&'a str, &'a str)>;

    /// The first line of a couple section with a row per pair of (own,
    /// partner) checks, `None` for a table without the columns, and the
    /// one-partner counts as summary.json has them.
    fn counts(shared: &[Checks], x_linked: &[Checks], one: usize, unconfirmed: &str) -> String {
        let rows = |checks: &[Checks]| {
            checks
                .iter()
                .map(|c| {
                    let checks = c.map_or(String::new(), |(own, partner)| {
                        format!(r#","own_cdna_check":"{own}","partner_cdna_check":"{partner}""#)
                    });
                    format!(
                        r#"{{"gene":"NAGA","condition":"c","genotype_model":".","risk":"r","own":"a","partner_findings":"b","explanation":"e"{checks}}}"#
                    )
                })
                .collect::<Vec<_>>()
                .join(",")
        };
        let v = loads(&format!(
            r#"{{"partner":"B","shared":[{}],"x_linked":[{}],"one_partner":{one}{unconfirmed}}}"#,
            rows(shared),
            rows(x_linked)
        ))
        .unwrap();
        lines(&D::new(&v, "couple")).unwrap().remove(0)
    }

    fn line(shared: &str, x_linked: &str, one: &str) -> String {
        format!(
            "Partner: B. Genes where both carry a change: {shared}; X-linked findings: {x_linked}; genes where only one partner carries a change: {one}"
        )
    }

    /// `n`, or `n` with the words for `m` of its rows.
    fn with(n: usize, m: usize) -> String {
        assert!(m <= n);
        format!("{n} ({m} of these rest on a change that was flagged or not checked)")
    }

    #[test]
    fn each_count_names_its_rows_that_were_flagged_or_not_checked() {
        let clear = Some(("clear", "clear"));
        // Nothing in doubt: the line as before. `.` is no ClinVar hit.
        assert_eq!(counts(&[], &[], 0, ""), line("0", "0", "0"));
        assert_eq!(
            counts(
                &[clear, Some((".", "clear"))],
                &[Some(("clear", "."))],
                3,
                r#","one_partner_unconfirmed":0"#
            ),
            line("2", "1", "3")
        );
        // A mixed table; a row that is flagged and not checked counts once.
        let mixed = [
            clear,
            Some(("flagged", "clear")),
            Some((".", "not_checked")),
            Some(("flagged", "not_checked")),
        ];
        assert_eq!(
            counts(&mixed, &[clear], 3, r#","one_partner_unconfirmed":2"#),
            line(&with(4, 3), "1", &with(3, 2))
        );
        assert_eq!(
            counts(&[clear], &mixed, 1, r#","one_partner_unconfirmed":0"#),
            line("1", &with(4, 3), "1")
        );
        let both = [Some(("not_checked", "flagged"))];
        assert_eq!(
            counts(&both, &both, 1, r#","one_partner_unconfirmed":1"#),
            line(&with(1, 1), &with(1, 1), &with(1, 1))
        );
        // A table from before the columns: every row is in doubt.
        for null in ["", r#","one_partner_unconfirmed":null"#] {
            assert_eq!(
                counts(&[None, None], &[None], 3, null),
                line(&with(2, 2), &with(1, 1), &with(3, 3))
            );
        }
    }
}
