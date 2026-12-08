//! Step 03's variant calls: how many DeepVariant made against the
//! reference, and how many passed its filters.

use crate::model::{Card, HtmlPart, Inline, Line, Malformed, Summary, py};
use crate::notes::VARIANTS_NOTE;
use crate::{html, text};

/// The label of the count of PASS records whose genotype carries an ALT
/// allele: the variants the sample has, unlike the record counts, which hold
/// RefCall (0/0) and filtered records too.
pub const PASS_ALT_GT: &str = "Variants (PASS, genotype with an ALT allele)";

/// That count, or why there is none: a sites-only VCF has no genotype, and a
/// summary from before the count has no such field.
pub fn pass_alt_gt(s: &Summary) -> Result<String, Malformed> {
    match s.section("variants").get("pass_alt_gt")? {
        Some(v) if !matches!(v, pycompat::json::Value::Null) => py(v),
        Some(_) => Ok("not counted (the VCF has no genotypes)".to_owned()),
        None => Ok("not counted (summary from an older version)".to_owned()),
    }
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "variants", Some("Variant Calling (DeepVariant)"))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        let sec = s.section("variants");
        let n = |k: &str| sec.need(k).and_then(py);
        w.push(format!(
            "  VCF records (PASS and filtered): {}",
            n("total")?
        ));
        w.push(format!("  PASS records: {}", n("pass")?));
        w.push(format!("  {PASS_ALT_GT}: {}", pass_alt_gt(s)?));
        w.push(format!(
            "  SNP records: {}  Indel records: {}",
            n("snps")?,
            n("indels")?
        ));
        w.push(format!("  {VARIANTS_NOTE}"));
        w.push(String::new());
    }
    Ok(w)
}

/// The HTML report's card. A count the summary lacks prints `None`, as the
/// Python did.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("variants");
    let mut body = Vec::new();
    for (label, k) in [
        ("VCF records (PASS and filtered)", "total"),
        ("PASS records", "pass"),
        (PASS_ALT_GT, "pass_alt_gt"),
        ("SNP records", "snps"),
        ("Indel records", "indels"),
    ] {
        let v = if k == "pass_alt_gt" {
            pass_alt_gt(s)?
        } else {
            sec.get(k)?.map_or(Ok("None".to_owned()), py)?
        };
        body.push(Line::Stat(label.to_owned(), Inline::Text(v)));
    }
    let card = html::card(
        &sec,
        Card {
            title: "Variant Calling".to_owned(),
            caveats: vec![VARIANTS_NOTE],
            body,
            ..Card::default()
        },
    )?;
    Ok(HtmlPart {
        cards: vec![card],
        files: Vec::new(),
    })
}
