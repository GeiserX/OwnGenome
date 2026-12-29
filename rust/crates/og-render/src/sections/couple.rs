//! Step 39's couple carrier screen: the counts, then each shared and
//! X-linked gene with the chance for a child and both partners' findings,
//! each one-partner gene whose other partner was not fully assessed, and
//! each gene with unresolved evidence only.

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

/// What a chance says beside it when the couple table is from before step 39
/// read step 06's cDNA read check: no ClinVar finding in it was checked.
pub const OLD_TABLE: &str = "not checked: written by an older version, rerun step 39";

/// The chance and the explanation of a row of such a table: they hold only if
/// its ClinVar variants are confirmed. `None` for a row without one. A ClinVar
/// finding starts with its variant (`chr1:10 A>G`), and the two-heterozygote
/// model has ClinVar hits only.
pub fn old_table(
    findings: [&str; 2],
    model: &str,
    risk: &str,
    why: &str,
) -> Option<(String, String)> {
    let variants = findings
        .iter()
        .map(|f| {
            let words: Vec<&str> = f.split_whitespace().collect();
            words
                .windows(2)
                .filter(|w| {
                    let place = w[0].rsplit_once(':');
                    place.is_some_and(|(c, p)| {
                        !c.is_empty() && !p.is_empty() && p.bytes().all(|b| b.is_ascii_digit())
                    }) && w[1]
                        .split_once('>')
                        .is_some_and(|(r, a)| !r.is_empty() && !a.is_empty())
                })
                .count()
        })
        .sum::<usize>();
    if variants == 0 && model != "ar_het_cross" {
        return None;
    }
    let sure = if variants == 1 {
        "this variant is confirmed"
    } else {
        "these variants are confirmed"
    };
    let chance = if risk == "condition-specific review" {
        format!("{risk}; {OLD_TABLE}")
    } else {
        format!("if {sure}: {risk}; {OLD_TABLE}")
    };
    Some((
        chance,
        format!(
            "The ClinVar findings here were {OLD_TABLE}. What follows holds only if {sure}. {why}"
        ),
    ))
}

/// The lines, the same in both reports; the last is [`COUPLE_NOTE`].
pub fn lines(d: &D<'_>) -> Result<Vec<String>, Malformed> {
    let partner = match d.opt("partner")? {
        Some(p) => p.text()?,
        None => "the partner".to_owned(),
    };
    let count = |k: &str| -> Result<usize, Malformed> { d.get(k)?.map_or(Ok(0), |v| v.len()) };
    let partial = count("one_partner_not_assessed")?;
    let one = one_partner_only(&d.s_or("one_partner", "0")?, partial);
    // Null or missing, but not 0: the table does not say. The number counts
    // every one-partner row, as `one_partner` does.
    let partial_doubtful = doubtful(d, "one_partner_not_assessed")?;
    let one_doubtful = match d.s_or_none("one_partner_unconfirmed")? {
        m if m == "None" => one.clone(),
        m => one_partner_only(&m, partial_doubtful),
    };
    let mut head = format!(
        "Partner: {partner}. Genes where both carry a change: {}{}; X-linked findings: {}{}; genes where only \
         one partner carries a change: {one}{}",
        count("shared")?,
        rest_on(&doubtful(d, "shared")?.to_string()),
        count("x_linked")?,
        rest_on(&doubtful(d, "x_linked")?.to_string()),
        rest_on(&one_doubtful)
    );
    if partial > 0 {
        head += &format!(
            "; genes where one partner carries a change and the other was not fully assessed: {partial}{}",
            rest_on(&partial_doubtful.to_string())
        );
    }
    let unresolved = count("unresolved")?;
    if unresolved > 0 {
        head += &format!("; genes with unresolved findings, not counted as a change: {unresolved}");
    }
    let mut out = vec![head];
    for (label, key) in [
        ("Shared", "shared"),
        ("X-linked", "x_linked"),
        (
            "One partner, the other not fully assessed",
            "one_partner_not_assessed",
        ),
        ("Unresolved, not counted as a change", "unresolved"),
    ] {
        let Some(list) = d.get(key)? else { continue };
        for x in list.items()? {
            let current = !x.s_or("genotype_model", "")?.is_empty();
            let mut risk = if current {
                x.s("risk")?
            } else {
                "assessment needs update".to_owned()
            };
            let mut explanation = if current {
                x.s_or("explanation", "")?
            } else {
                "Rerun step 39 for a condition-specific assessment.".to_owned()
            };
            if current
                && x.opt("own_cdna_check")?.is_none()
                && x.opt("partner_cdna_check")?.is_none()
                && let Some(said) = old_table(
                    [&x.s("own")?, &x.s("partner_findings")?],
                    &x.s_or("genotype_model", "")?,
                    &risk,
                    &explanation,
                )
            {
                (risk, explanation) = said;
            }
            let mut line = format!(
                "{label}: {} ({}): {}. This sample: {}. {partner}: {}",
                x.s("gene")?,
                x.s("condition")?,
                risk,
                x.s("own")?,
                x.s("partner_findings")?
            );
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

/// The one-partner-only count: `one_partner` counts every one-partner row
/// (in every summary version), and `partial` of them have a partner not
/// fully assessed. A count that is not a number is shown as it is.
pub fn one_partner_only(one_partner: &str, partial: usize) -> String {
    one_partner.parse::<usize>().map_or_else(
        |_| one_partner.to_owned(),
        |n| n.saturating_sub(partial).to_string(),
    )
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

    /// `one_partner_unconfirmed` counts the rows whose partner was not fully
    /// assessed too; each doubt is said beside the count its row is in.
    #[test]
    fn a_row_not_fully_assessed_takes_its_doubt_with_it() {
        let partial = |check: &str, one: usize, unconfirmed: usize| {
            counts(
                &[],
                &[],
                one,
                &format!(
                    r#","one_partner_unconfirmed":{unconfirmed},"one_partner_not_assessed":[{{"gene":"FXN","condition":"c","genotype_model":".","risk":"r","own":"a","partner_findings":"b","explanation":"e","own_cdna_check":"{check}","partner_cdna_check":"."}}]"#
                ),
            )
        };
        let said = |one: &str, partial: &str| {
            format!(
                "{}; genes where one partner carries a change and the other was not fully assessed: {partial}",
                line("0", "0", one)
            )
        };
        assert_eq!(partial("flagged", 2, 1), said("1", &with(1, 1)));
        assert_eq!(partial("flagged", 2, 2), said(&with(1, 1), &with(1, 1)));
        assert_eq!(partial("clear", 2, 1), said(&with(1, 1), "1"));
        assert_eq!(partial("flagged", 1, 1), said("0", &with(1, 1)));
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

    /// The line of one shared row with a variant on each side.
    fn row_line(model: &str, risk: &str, own: &str, checks: &str) -> String {
        let v = loads(&format!(
            r#"{{"partner":"B","shared":[{{"gene":"CFTR","condition":"Cystic fibrosis","genotype_model":"{model}","risk":"{risk}","own":"{own}","partner_findings":"chr7:20 C>T het, Pathogenic, 1 star","explanation":"Why."{checks}}}],"x_linked":[],"one_partner":0}}"#
        ))
        .unwrap();
        lines(&D::new(&v, "couple")).unwrap().remove(1)
    }

    #[test]
    fn a_chance_from_an_older_table_is_conditional_and_says_so() {
        let chance = "1 in 4 inherit both changes (conditional)";
        let own = "chr7:10 A>G het, Pathogenic, 2 stars";
        let tail = "This sample: chr7:10 A>G het, Pathogenic, 2 stars. B: chr7:20 C>T het, Pathogenic, 1 star";
        let new = r#","own_cdna_check":"clear","partner_cdna_check":"clear""#;
        // A table with the columns: the line as before.
        assert_eq!(
            row_line("ar_het_cross", chance, own, new),
            format!("Shared: CFTR (Cystic fibrosis): {chance}. {tail}. Why.")
        );
        // Without them, as null or missing: both variants stay, unconfirmed.
        for old in ["", r#","own_cdna_check":null,"partner_cdna_check":null"#] {
            assert_eq!(
                row_line("ar_het_cross", chance, own, old),
                format!(
                    "Shared: CFTR (Cystic fibrosis): if these variants are confirmed: {chance}; {OLD_TABLE}. {tail}. The ClinVar findings here were {OLD_TABLE}. What follows holds only if these variants are confirmed. Why."
                )
            );
        }
        // One variant beside a deletion, and a row that gave no chance.
        assert!(
            row_line(".", "condition-specific review", "deletion chr7:1-900 (0.9 kb) het", "")
                .contains(&format!(
                    "): condition-specific review; {OLD_TABLE}. This sample: deletion chr7:1-900 (0.9 kb) het. B: "
                ))
        );
        // No ClinVar finding, nothing the check would have read.
        assert_eq!(
            old_table(
                ["FMR1 CGG repeat 80", "SMN1 1 copy (Parascopy: x)"],
                ".",
                "r",
                "w"
            ),
            None
        );
    }

    /// The live family page is a script: its words are this module's.
    #[test]
    fn the_family_page_says_the_same_of_an_older_table() {
        let page = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../assets/live/family-page.js"
        );
        let js = std::fs::read_to_string(page).unwrap();
        for words in [
            format!("var OLD_TABLE = '{OLD_TABLE}';"),
            "'The ClinVar findings here were ' + OLD_TABLE + '. What follows holds only if ' + sure".to_owned(),
            "'this variant is confirmed' : 'these variants are confirmed'".to_owned(),
        ] {
            assert_eq!(js.matches(&words).count(), 1, "{words}");
        }
    }
}
