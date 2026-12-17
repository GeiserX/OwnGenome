//! Step 03's variant calls: how many DeepVariant made against the
//! reference, and how many passed its filters. A genotyping array or a
//! vendor VCF (the summary's `source`) is shown as the input genotypes it
//! is: no DeepVariant, its non-reference genotypes, and no PASS count when
//! nobody filtered the file.

use crate::model::{Card, HtmlPart, Inline, Line, Malformed, Section, Summary, py};
use crate::notes::{ARRAY_VARIANTS_NOTE, VARIANTS_NOTE};
use crate::{html, text};

/// The input's kind when it is not this pipeline's calls (the summary's
/// `source` is `array` or `vendor_vcf`): the card's title for it, and
/// whether its records were filtered. `None` for step 03's own calls. The
/// live site's card reads it too, so both name the input the same way.
pub fn input(sec: &Section<'_>) -> Result<Option<(&'static str, bool)>, Malformed> {
    let title = match sec.get("source")?.map(py).transpose()?.as_deref() {
        Some("array") => "Input genotypes (genotyping array)",
        Some("vendor_vcf") => "Input genotypes (vendor VCF)",
        _ => return Ok(None),
    };
    let filtered = sec.get("filtered")?.is_some_and(crate::model::truthy);
    Ok(Some((title, filtered)))
}

/// The card's rows, `(label, summary key)`, for what [`input`] returned:
/// step 03's four counts, or the input's records and non-reference
/// genotypes, with a PASS count only when the file was filtered. The live
/// site's card shows the same rows.
pub fn rows(given: Option<(&str, bool)>) -> &'static [(&'static str, &'static str)] {
    match given {
        None => &[
            ("Total variants", "total"),
            ("PASS variants", "pass"),
            ("SNPs", "snps"),
            ("Indels", "indels"),
        ],
        Some((_, true)) => &[
            ("Records in the file", "total"),
            ("Non-reference genotypes", "variant_genotypes"),
            ("PASS records", "pass"),
            ("SNPs", "snps"),
            ("Indels", "indels"),
        ],
        Some((_, false)) => &[
            ("Records in the file", "total"),
            ("Non-reference genotypes", "variant_genotypes"),
            ("SNPs", "snps"),
            ("Indels", "indels"),
        ],
    }
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let sec = s.section("variants");
    let given = input(&sec)?;
    let title = given.map_or("Variant Calling (DeepVariant)", |(t, _)| t);
    let Some(head) = text::head(s, "variants", Some(title))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        let n = |k: &str| sec.need(k).and_then(py);
        match given {
            None => {
                w.push(format!("  Total variants: {}", n("total")?));
                w.push(format!("  PASS variants:  {}", n("pass")?));
                w.push(format!("  SNPs: {}  Indels: {}", n("snps")?, n("indels")?));
                w.push(format!("  {VARIANTS_NOTE}"));
            }
            Some((_, filtered)) => {
                w.push(format!("  Records in the file: {}", n("total")?));
                w.push(format!(
                    "  Non-reference genotypes: {}",
                    n("variant_genotypes")?
                ));
                if filtered {
                    w.push(format!("  PASS records: {}", n("pass")?));
                }
                w.push(format!("  SNPs: {}  Indels: {}", n("snps")?, n("indels")?));
                w.push(format!("  {ARRAY_VARIANTS_NOTE}"));
            }
        }
        w.push(String::new());
    }
    Ok(w)
}

/// The HTML report's card. A count the summary lacks prints `None`, as the
/// Python did.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("variants");
    let given = input(&sec)?;
    let mut body = Vec::new();
    for (label, k) in rows(given) {
        let v = sec.get(k)?.map_or(Ok("None".to_owned()), py)?;
        body.push(Line::Stat((*label).to_owned(), Inline::Text(v)));
    }
    let (title, note) = match given {
        None => ("Variant Calling", VARIANTS_NOTE),
        Some((title, _)) => (title, ARRAY_VARIANTS_NOTE),
    };
    let card = html::card(
        &sec,
        Card {
            title: title.to_owned(),
            caveats: vec![note],
            body,
            ..Card::default()
        },
    )?;
    Ok(HtmlPart {
        cards: vec![card],
        files: Vec::new(),
    })
}
