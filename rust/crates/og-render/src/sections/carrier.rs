//! The sample's own carrier list (no partner): the ClinVar P/LP hits in
//! the genes of `assets/carrier_genes.tsv`, the rows with no unchanged copy
//! (`hom_or_hemizygous`: homozygous, hemizygous or a pair in trans, never
//! counted as carriers), the hypomorph and
//! pseudodeficiency alleles set aside, and the two-hit genes
//! ([`super::two_hits`]).

use crate::model::{Card, HtmlPart, Line, Malformed, State, Summary};
use crate::notes::CARRIER_NOTE;
use crate::sections::cdna::unchecked_mark;
use crate::sections::clinvar::D;
use crate::sections::cpsr::clinvar_hits;
use crate::sections::two_hits;
use crate::{html, text};
use og_summary::collect::carrier::{can_pair, pair_stays_carrier};
use og_summary::collect::clinvar::names_dominant_condition;
use og_summary::collect::cpsr::{not_a_carrier_row, shared_gene};
use og_summary::collect::genes::{CarrierEligibility, OneCopy, one_copy};
use og_summary::collect::phase::{
    MultipleHits, UNCLEAR, UNPHASED, multiple_hit_genes, multiple_hit_note,
};
use pycompat::json::Value;

const TITLE: &str = "Carrier List (this sample)";

/// Said under the heterozygous calls in X-linked dominant genes, which are
/// not counted as carrier findings.
pub const X_DOMINANT_NOTE: &str = "X-linked dominant (XLD): one changed copy of an X-linked dominant gene \
    can cause the condition in a female, so these are not counted as carrier findings and what \
    the list says about carriers being usually healthy does not apply to them. How much depends \
    on the variant and the condition: review with a clinician.";

fn field<'a>(row: &'a Value, key: &str) -> &'a str {
    match row {
        Value::Object(fields) => match fields.get(key) {
            Some(Value::Str(text)) => text,
            _ => "",
        },
        _ => "",
    }
}

/// Whether the variant of `row` lies in another gene than the row's. Such a row
/// says that and nothing of what a change in its own gene means: not its
/// inheritance, its X copies or its carrier status. Every such text of this
/// file asks here, and so does the live page through [`x_linked_het`],
/// [`x_linked_unread`], [`held_note`] and [`interpretation`].
fn held_for_another_gene(row: &Value) -> bool {
    matches!(row, Value::Object(fields)
        if fields.get("carrier_gene_elsewhere") == Some(&Value::Bool(true)))
}

/// Whether `row` is a heterozygous call in a gene the list marks X-linked
/// dominant, by its inheritance or its dominant column. Never a row that
/// [`held_for_another_gene`] names.
fn x_dominant_het(row: &Value) -> bool {
    let dom = match field(row, "dominant") {
        "" => None,
        d => Some(d),
    };
    is_het(row)
        && !held_for_another_gene(row)
        && CarrierEligibility::of_row(field(row, "gene"), field(row, "inheritance"), dom, None)
            .is_x_dominant()
}

/// Whether the genotype of `row` is one changed copy beside an unchanged one,
/// in the collector's word or in full, as an older row can have it.
pub fn is_het(row: &Value) -> bool {
    matches!(field(row, "genotype"), "het" | "heterozygous")
}

/// Whether `row` is a heterozygous call in an X-linked gene that is not on the
/// list as dominant. The list has the genes both X and Y carry as `AR`, so a man
/// has one copy of each of these. Never a row that `held_for_another_gene`
/// names.
pub fn x_linked_het(row: &Value) -> bool {
    matches!(field(row, "inheritance"), "XL" | "XLR") && is_het(row) && !held_for_another_gene(row)
}

/// Whether `row` is a call in an X-linked gene whose genotype does not say how
/// many copies are changed, such as `unknown` or none. Never a row that
/// `held_for_another_gene` names.
pub fn x_linked_unread(row: &Value) -> bool {
    matches!(field(row, "inheritance"), "XL" | "XLR" | "XLD")
        && !is_het(row)
        && !matches!(field(row, "genotype"), "hom" | "hemi" | "hemizygous")
        && !held_for_another_gene(row)
}

/// The status of one changed copy of an X-linked gene in a woman, or when the
/// sex is not known. The reports and the live page both say it in these words.
pub const X_LINKED_CARRIER: &str = "X-linked carrier: a woman with one changed copy gives each son a 1 in \
    2 chance of inheriting it, and a son who inherits it can be affected whatever the partner \
    carries; some women with one changed copy have signs, ask a clinician";

/// The same for a person declared male, in both too.
pub const X_LINKED_HET_MALE: &str = "X-linked, with a changed and an unchanged copy read in a person \
    declared male: this is not read as a carrier result. A man usually has one X chromosome, so it \
    can be an extra X chromosome (such as 47,XXY), a change in only some cells (mosaicism) or a \
    wrong call, ask a clinician";

/// The status of a call of [`x_linked_unread`], whatever the sex, in both too.
pub const X_LINKED_UNREAD: &str = "X-linked, and the call does not say how many copies are changed: \
    this is not read as a carrier result, ask a clinician";

/// The gene in which the one changed copy of `row` can matter by itself, and
/// how: the row's own, by its mark or by the lists of
/// `og_summary::collect::genes` (a summary can be older than they are), or one
/// ClinVar gives the change to as well. An older row does not name that other
/// gene, and the hit of the same allele does: `hits` are all of step 06's
/// ([`clinvar_hits`]).
pub fn one_copy_gene<'a>(row: &'a Value, hits: &'a [Value]) -> Option<(&'a str, OneCopy)> {
    let gene = field(row, "gene");
    let dom = match field(row, "dominant") {
        "" => None,
        d => Some(d),
    };
    let elig = CarrierEligibility::of_saved_row(gene, field(row, "inheritance"), dom, None);
    if let Some(why) = elig.one_copy().filter(|why| *why != OneCopy::XDominant) {
        return Some((gene, why));
    }
    Some(field(row, "dominant_gene"))
        .filter(|other| !other.is_empty())
        .map(|other| (other, one_copy(other).unwrap_or(OneCopy::Dominant)))
        .or_else(|| shared_gene(gene, field(row, "variant"), hits))
}

/// Where a row of the `carriers` list belongs. The collector files most rows of
/// the last two under `x_dominant_het` and `uncertain`, but a pair it could not
/// phase stays in `carriers`, and an older summary holds more such rows there.
/// So every reader sorts that list with [`group`] before it counts.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Group {
    Carrier,
    XDominant,
    /// One changed copy can matter by itself, or the call has to be confirmed:
    /// a person has to read it.
    Review,
}

/// `male`: the person is declared male ([`super::annotsv::male`]).
pub fn group(row: &Value, hits: &[Value], pairs: &MultipleHits, male: bool) -> Group {
    if x_dominant_het(row) {
        Group::XDominant
    } else if held_for_another_gene(row)
        || male && x_linked_het(row)
        || x_linked_unread(row)
        || unassessed_pair(row, hits, pairs)
        || open_assessment(row)
        || is_het(row)
            && (one_copy_gene(row, hits).is_some() || not_a_carrier_row(row, hits).is_some())
    {
        Group::Review
    } else {
        Group::Carrier
    }
}

/// Whether `row` has a saved assessment that leaves its meaning open: the two
/// hits could not be phased, or this version cannot use what is saved. 1.0
/// filed a pair on separate copies under `carriers`, and its evidence does not
/// meet today's checks, so the row reads as unclear.
fn open_assessment(row: &Value) -> bool {
    interpretation(row).is_some_and(|(meaning, _)| matches!(meaning, UNPHASED | UNCLEAR))
}

/// Whether what is saved with `row` lets its one call be read as one changed
/// copy of the listed condition: not beside two changed copies, nor where
/// ClinVar's condition is not the list's. The live page asks this too.
pub fn one_copy_of_listed(row: &Value) -> bool {
    interpretation(row).is_none() || open_assessment(row)
}

/// The genes of the carrier list with two hits that can pair, and those hits.
/// They are then no carrier findings, whatever the summary says of them. `cards`: the ACMG cards, which can hold a hit of
/// their own.
pub fn pair_genes<'a>(
    carrier: &'a Value,
    hits: &'a [Value],
    cards: impl IntoIterator<Item = &'a Value>,
    hide_secondary: bool,
) -> MultipleHits<'a> {
    multiple_hit_genes(
        hits,
        Some(carrier),
        cards,
        hide_secondary,
        |gene, named, key| !pair_stays_carrier(gene) && can_pair(gene, named, key),
    )
}

/// Whether `row` is one of two hits in a gene of [`pair_genes`] and an older
/// summary saved no assessment of the pair. The two can be on both copies, so
/// the row is not a carrier finding. The current collector saves an assessment
/// or a reason to confirm the call with each such row.
pub fn unassessed_pair(row: &Value, hits: &[Value], pairs: &MultipleHits) -> bool {
    let gene = field(row, "gene");
    is_het(row)
        && interpretation(row).is_none()
        && pairs.holds(gene, row)
        && (gene == "MUTYH"
            || (field(row, "call_evidence").is_empty()
                && !names_dominant_condition(field(row, "clinvar_condition"))
                && one_copy_gene(row, hits).is_none()))
}

/// The rows of the carrier list with one changed copy, by [`Group`].
struct Split<'a> {
    carriers: Vec<D<'a>>,
    x_dominant: Vec<D<'a>>,
    uncertain: Vec<D<'a>>,
}

fn split<'a>(
    c: &D<'a>,
    hits: &[Value],
    pairs: &MultipleHits,
    male: bool,
) -> Result<Split<'a>, Malformed> {
    let saved = |key: &str| c.opt(key)?.map_or(Ok(Vec::new()), |rows| rows.items());
    let mut out = Split {
        carriers: Vec::new(),
        x_dominant: saved("x_dominant_het")?,
        uncertain: saved("uncertain")?,
    };
    for x in c.at("carriers")?.items()? {
        match group(x.v, hits, pairs, male) {
            Group::Carrier => out.carriers.push(x),
            Group::XDominant => out.x_dominant.push(x),
            Group::Review => out.uncertain.push(x),
        }
    }
    Ok(out)
}

/// The row's inheritance, with the list's X-linked dominant mark when its
/// dominant column has one.
fn inheritance(x: &D<'_>) -> Result<String, Malformed> {
    let mut out = x.s("inheritance")?;
    if let Some(d) = x.opt("dominant")?
        && d.text()? == "XLD"
        && out != "XLD"
    {
        out += ", XLD";
    }
    Ok(out)
}

fn row(x: &D<'_>, hits: &[Value], pairs: &MultipleHits, male: bool) -> Result<String, Malformed> {
    Ok(format!(
        "{} ({}; {}): {} {}, ClinVar {}{}{}{}{}",
        x.s("gene")?,
        x.s("condition")?,
        inheritance(x)?,
        x.s("variant")?,
        x.s("genotype")?,
        x.s("significance")?,
        marks(x)?,
        unchecked_mark(x)?,
        one_copy_note(x.v, hits, pairs),
        x_linked(x, male)?
    ))
}

/// The meaning of a row whose variant lies in another gene; its `gene_note`
/// names that gene.
pub const GENE_ELSEWHERE: &str = "Not counted as a carrier finding of this gene";

/// A variant of another gene, or a condition mismatch, is held for review
/// independently of the genotype and phase.
pub fn interpretation(row: &Value) -> Option<(&'static str, Vec<&str>)> {
    let flag =
        |k: &str| matches!(row, Value::Object(fields) if fields.get(k) == Some(&Value::Bool(true)));
    if flag("carrier_condition_mismatch") {
        return Some((
            "ClinVar's condition could not be matched to the carrier-list condition. Review the variant before interpreting it as a carrier finding",
            Vec::new(),
        ));
    }
    if held_for_another_gene(row) {
        return Some((GENE_ELSEWHERE, Vec::new()));
    }
    og_summary::collect::phase::interpretation(row)
}

/// Said of a combined allele no phase supports.
const UNPHASED_ALLELE: &str = "; put together from separate calls that are not phased, so its \
    parts may sit on different copies of the gene";

/// Why a heterozygous row that no other rule holds is not a carrier finding:
/// the gene, or another gene ClinVar gives the change to, is one in which one
/// changed copy can matter by itself, ClinVar names a dominant condition for
/// the change, or a hit of the allele speaks against it. Empty for every other
/// row, and for a hit's reason the row gives itself ([`marks`]).
fn one_copy_note(row: &Value, hits: &[Value], pairs: &MultipleHits) -> String {
    if !is_het(row) || interpretation(row).is_some() {
        return String::new();
    }
    if unassessed_pair(row, hits, pairs) {
        return format!("; {}", multiple_hit_note(field(row, "gene")));
    }
    let marked =
        |key: &str| matches!(row, Value::Object(f) if f.get(key) == Some(&Value::Bool(true)));
    let why = match one_copy_gene(row, hits) {
        Some((gene, why)) if gene == field(row, "gene") => {
            format!("one changed copy of {gene} {}", why.effect())
        }
        Some((other, why)) => format!(
            "one changed copy of {other}, which ClinVar names here too, {}",
            why.effect()
        ),
        None if names_dominant_condition(field(row, "clinvar_condition")) => {
            "ClinVar names a dominant or semidominant condition for this change".to_owned()
        }
        None if !field(row, "call_evidence").is_empty()
            || marked("low_confidence")
            || marked("phase_unresolved") =>
        {
            return String::new();
        }
        None => match not_a_carrier_row(row, hits) {
            Some(why) => why,
            None => return String::new(),
        },
    };
    format!("; not a carrier finding: {why}, ask a clinician")
}

/// What is wrong with the row's own call, `""` for a sound one.
fn call_note(x: &D<'_>) -> Result<String, Malformed> {
    let mut out = String::new();
    if x.flag("low_confidence")? {
        out += &match x.opt("call_doubt")? {
            Some(why) => format!("; low-confidence call ({}): check the reads", why.text()?),
            None => "; low-confidence call: check the reads".to_owned(),
        };
    }
    if x.flag("phase_unresolved")? {
        out += UNPHASED_ALLELE;
    }
    Ok(out)
}

/// Why a row is held or is not a carrier finding, for the live page's table:
/// the marks of its call and of its gene, `""` for none.
pub fn held_note(
    x: &D<'_>,
    hits: &[Value],
    pairs: &MultipleHits,
    male: bool,
) -> Result<String, Malformed> {
    let mut note = call_note(x)? + &one_copy_note(x.v, hits, pairs);
    if x_linked_het(x.v) || x_linked_unread(x.v) {
        note += &x_linked(x, male)?;
    }
    Ok(note.trim_start_matches("; ").to_owned())
}

/// Step 06's note on a called variant a few bases away that may share the
/// hit's allele (the summary's `neighbour`), `""` without one.
pub fn neighbour(x: &D<'_>) -> Result<String, Malformed> {
    Ok(match x.opt("neighbour")? {
        Some(n) => format!("; {}", n.text()?),
        None => String::new(),
    })
}

fn marks(x: &D<'_>) -> Result<String, Malformed> {
    // The other gene the variant lies in.
    let gene_note = match x.opt("gene_note")? {
        Some(note) => format!("; {}", note.text()?),
        None => String::new(),
    };
    if let Some(reason) = x.opt("call_evidence")? {
        let mut out = format!(" ({})", reason.text()?);
        // A held call keeps a condition mismatch visible: both need review.
        if let Some((meaning, _)) = interpretation(x.v) {
            out += &format!("; {meaning}");
        }
        out += &neighbour(x)?;
        return Ok(out + &gene_note);
    }
    let mut out = call_note(x)?;
    out += &neighbour(x)?;
    if let Some((meaning, witness)) = interpretation(x.v) {
        out += &format!("; {meaning}");
        if !witness.is_empty() {
            out += &format!(" ({})", witness.join(" and "));
        }
    }
    out += &gene_note;
    let evidence = two_hits::evidence_notes(x)?;
    if !evidence.is_empty() {
        out += &format!(" ({evidence})");
    }
    Ok(out)
}

/// What an X-linked row means, which the partner rule of a recessive
/// carrier does not cover: a hemizygous call has no unchanged copy; one
/// changed copy of an X-linked dominant gene can cause the condition; a
/// woman with one changed copy of another X-linked gene passes it to each
/// son with a 1 in 2 chance, whatever the partner carries. The mode is the
/// row's `inheritance` (assets/carrier_genes.tsv): an XL gene whose
/// `dominant` cell is XLD has another, X-linked dominant, disorder, which
/// says nothing of the mode for this allele (the couple screen's guard
/// reads it the same way), so its row says the mode is not known. Empty for
/// an autosomal row, for a row that [`held_for_another_gene`] names, and for a
/// woman's call that is not [`one_copy_of_listed`]: the row gives that result
/// itself.
fn x_linked(x: &D<'_>, male: bool) -> Result<String, Malformed> {
    if held_for_another_gene(x.v) {
        return Ok(String::new());
    }
    let word = |key: &str| -> Result<String, Malformed> {
        Ok(match x.opt(key)? {
            Some(v) if !v.is_none() => v.text()?,
            _ => String::new(),
        })
    };
    let inheritance = word("inheritance")?;
    let x_dominant = inheritance == "XLD";
    if !(x_dominant || matches!(inheritance.as_str(), "XL" | "XLR")) {
        return Ok(String::new());
    }
    let other_dominant = !x_dominant && word("dominant")? == "XLD";
    Ok(match word("genotype")?.as_str() {
        "hemi" | "hemizygous" => {
            "; one changed copy on the only X: this is not carrier status, ask a clinician"
        }
        "het" | "heterozygous" if x_dominant => {
            "; X-linked dominant: one changed copy can cause the condition, so this is not \
             carrier status, ask a clinician"
        }
        "het" | "heterozygous" if male => return Ok(format!("; {X_LINKED_HET_MALE}")),
        "het" | "heterozygous" if !one_copy_of_listed(x.v) => "",
        "het" | "heterozygous" if other_dominant => {
            "; X-linked: a woman with one changed copy gives each son a 1 in 2 chance of \
             inheriting it, and a son who inherits it can be affected whatever the partner \
             carries; another disorder of this gene is X-linked dominant, so whether one \
             changed copy can cause signs is not known for this change, ask a clinician"
        }
        "het" | "heterozygous" => return Ok(format!("; {X_LINKED_CARRIER}")),
        "hom" => "",
        // A held row gives its own reason, on the live page too.
        _ if !field(x.v, "call_evidence").is_empty() => "",
        _ => return Ok(format!("; {X_LINKED_UNREAD}")),
    }
    .to_owned())
}

/// The list's lines with no summary around them. `hits`: [`clinvar_hits`].
pub fn lines(c: &D<'_>, hits: &[Value]) -> Result<Vec<String>, Malformed> {
    carrier_lines(c, hits, [], false)
}

fn carrier_lines<'a>(
    c: &D<'a>,
    hits: &'a [Value],
    cards: impl IntoIterator<Item = &'a Value>,
    male: bool,
) -> Result<Vec<String>, Malformed> {
    if c.flag("unavailable")? {
        return Ok(vec![format!(
            "Carrier list: not made, {}",
            c.s("unavailable")?
        )]);
    }
    let pairs = &pair_genes(c.v, hits, cards, false);
    let Split {
        carriers,
        x_dominant,
        uncertain,
    } = split(c, hits, pairs, male)?;
    // Homozygous or hemizygous: no unchanged copy, so listed apart and never
    // counted as a carrier. A summary written before the list has none.
    let both = match c.opt("hom_or_hemizygous")? {
        Some(b) => b.items()?,
        None => Vec::new(),
    };
    let set_aside = c.at("set_aside")?;
    // A row with no unchanged copy is not a carrier result: it leads the
    // header and the list, and the carrier count is then named as such.
    let mut head = if both.is_empty() {
        format!(
            "Carrier list ({} genes): {} finding(s)",
            c.s("genes_on_list")?,
            carriers.len()
        )
    } else {
        format!(
            "Carrier list ({} genes): {} result(s) with no unchanged copy (not a carrier pattern), {} carrier finding(s)",
            c.s("genes_on_list")?,
            both.len(),
            carriers.len()
        )
    };
    if !x_dominant.is_empty() {
        head += &format!(", {} in an X-linked dominant gene", x_dominant.len());
    }
    if !uncertain.is_empty() {
        head += &format!(", {} requiring confirmation", uncertain.len());
    }
    if set_aside.truthy() {
        head += &format!(", {} set aside", set_aside.len()?);
    }
    let mut out = vec![head];
    if !both.is_empty() {
        out.push(
            "No unchanged copy (homozygous, hemizygous, or a pair in trans; not the pattern of a carrier, a doctor or genetic counsellor reads it):"
                .to_owned(),
        );
        for x in &both {
            // A row with no unchanged copy is a possible diagnosis, not carrier
            // status.
            out.push(
                row(x, hits, pairs, male)? + "; possibly affected: confirm with clinical testing",
            );
        }
        if !carriers.is_empty() {
            out.push("Carrier findings:".to_owned());
            for x in &carriers {
                out.push(row(x, hits, pairs, male)?);
            }
        }
        if !uncertain.is_empty() {
            out.push("Requiring confirmation:".to_owned());
            for x in &uncertain {
                out.push(row(x, hits, pairs, male)?);
            }
        }
    } else {
        for x in carriers.iter().chain(&uncertain) {
            out.push(row(x, hits, pairs, male)?);
        }
    }
    if !x_dominant.is_empty() {
        // Under the headings of a list with no-unchanged-copy rows, these
        // rows need their own.
        if !both.is_empty() {
            out.push("In an X-linked dominant gene:".to_owned());
        }
        for x in &x_dominant {
            out.push(row(x, hits, pairs, male)?);
        }
        out.push(X_DOMINANT_NOTE.to_owned());
    }
    for x in set_aside.items()? {
        out.push(format!(
            "Set aside: {} {} {}: {} is a {} allele, shown separately{}{}",
            x.s("gene")?,
            x.s("variant")?,
            x.s("genotype")?,
            x.s("name")?,
            x.s("kind")?,
            marks(&x)?,
            unchecked_mark(&x)?
        ));
    }
    out.extend(two_hits::lines(c.get("two_hits")?.as_ref())?);
    Ok(out)
}

/// The lines of a summary's list, the same in both reports.
pub fn summary_lines<'a>(s: &'a Summary, c: &D<'a>) -> Result<Vec<String>, Malformed> {
    let acmg = super::acmg_sf::selected(s)?.map(|card| card.v);
    carrier_lines(c, clinvar_hits(s), acmg, super::annotsv::male(s))
}

/// The text report's block.
pub fn text(s: &Summary) -> Result<Vec<String>, Malformed> {
    let Some(head) = text::head(s, "carrier", Some(TITLE))? else {
        return Ok(Vec::new());
    };
    let mut w = head.lines;
    if head.ran {
        let c = D::of(&s.section("carrier"));
        w.extend(summary_lines(s, &c)?.iter().map(|l| format!("  {l}")));
        w.push(format!("  {CARRIER_NOTE}"));
        w.push(String::new());
    }
    Ok(w)
}

/// The HTML report's card, when the list was made or its step failed.
pub fn html(s: &Summary) -> Result<HtmlPart, Malformed> {
    let sec = s.section("carrier");
    if sec.state == State::Missing {
        return Ok(HtmlPart::default());
    }
    let body = if sec.state.ran() {
        summary_lines(s, &D::of(&sec))?
            .into_iter()
            .map(Line::Para)
            .collect()
    } else {
        Vec::new()
    };
    let card = html::card(
        &sec,
        Card {
            title: TITLE.to_owned(),
            full: true,
            caveats: vec![CARRIER_NOTE],
            body,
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

    #[test]
    fn mutyh_pair_on_a_legacy_card_does_not_assume_one_copy() {
        let card = loads(r#"{"genes_on_list":1,"carriers":[],"set_aside":[],"uncertain":[
            {"gene":"MUTYH","variant":"chr1:45331600 T>A","genotype":"het","condition":"Polyposis","inheritance":"AR","significance":"Pathogenic"},
            {"gene":"MUTYH","variant":"chr1:45331604 T>A","genotype":"het","condition":"Polyposis","inheritance":"AR","significance":"Likely pathogenic"}
        ]}"#).unwrap();
        let text = lines(&D::new(&card, "carrier"), &[]).unwrap().join("\n");
        assert!(text.contains("More than one MUTYH variant"), "{text}");
        assert!(!text.contains("one changed copy of MUTYH"), "{text}");
    }

    /// The rows of the carrier list, as a summary has them now and as one
    /// from before the dominant column had them.
    #[test]
    fn the_classification_reads_every_listed_row_as_the_columns_did() {
        const LIST: &str = include_str!("../../../../../assets/carrier_genes.tsv");
        let mut lines = LIST.lines().filter(|line| !line.starts_with('#'));
        let header: Vec<_> = lines.next().unwrap().split('\t').collect();
        let column = |name: &str| header.iter().position(|c| *c == name).unwrap();
        let (gene, mode, dominant) = (column("gene"), column("inheritance"), column("dominant"));
        let (mut one, mut x) = (0, 0);
        for line in lines {
            let cells: Vec<_> = line.split('\t').collect();
            let (gene, mode) = (cells[gene], cells[mode]);
            for dominant in [cells[dominant], ""] {
                let dominant = if dominant == "." { "" } else { dominant };
                for genotype in ["het", "heterozygous", "hom", "unknown"] {
                    let row = loads(&format!(
                        r#"{{"gene":"{gene}","inheritance":"{mode}","dominant":"{dominant}","genotype":"{genotype}"}}"#
                    ))
                    .unwrap();
                    let own = one_copy(gene).filter(|why| *why != OneCopy::XDominant);
                    let before = (own.is_some() || matches!(dominant, "AD" | "SD"))
                        .then(|| (gene, own.unwrap_or(OneCopy::Dominant)));
                    assert_eq!(one_copy_gene(&row, &[]), before, "{gene} {mode} {dominant}");
                    let het = matches!(genotype, "het" | "heterozygous");
                    let x_dominant = het && (mode == "XLD" || dominant == "XLD");
                    assert_eq!(x_dominant_het(&row), x_dominant, "{gene} {genotype}");
                    one += usize::from(before.is_some());
                    x += usize::from(x_dominant);
                }
            }
        }
        assert!(one > 100 && x > 50, "{one} {x}");
    }

    #[test]
    fn a_row_with_no_unchanged_copy_asks_for_clinical_confirmation() {
        let row = |variant: &str, genotype: &str| {
            format!(
                r#"{{"gene":"GJB2","condition":"Deafness","inheritance":"AR","variant":"{variant}","genotype":"{genotype}","significance":"Pathogenic","clinical_assessment":{{"version":8,"outcome":"trans","witness":["chr13:20189400 A>T","chr13:20189500 G>A"]}}}}"#
            )
        };
        let card = loads(&format!(
            r#"{{"genes_on_list":3,"carriers":[{{"gene":"CFTR","condition":"Cystic fibrosis","inheritance":"AR","variant":"chr7:117559590 A>G","genotype":"het","significance":"Pathogenic"}}],"hom_or_hemizygous":[{},{}],"set_aside":[]}}"#,
            row("chr13:20189400 A>T", "het"),
            row("chr13:20189500 G>A", "het"),
        ))
        .unwrap();
        let lines = lines(&D::new(&card, "carrier"), &[]).unwrap();
        assert!(
            lines[0].ends_with(
                ": 2 result(s) with no unchanged copy (not a carrier pattern), 1 carrier finding(s)"
            ),
            "{lines:?}"
        );
        assert!(
            lines[1].starts_with("No unchanged copy (homozygous, hemizygous, or a pair in trans;"),
            "{lines:?}"
        );
        let gjb2: Vec<_> = lines.iter().filter(|l| l.starts_with("GJB2")).collect();
        assert_eq!(gjb2.len(), 2, "{lines:?}");
        for line in gjb2 {
            assert!(line.contains("two pathogenic alleles"), "{line}");
            assert!(
                line.contains("possibly affected: confirm with clinical testing"),
                "{line}"
            );
        }
        let cftr = lines.iter().find(|l| l.starts_with("CFTR")).unwrap();
        assert!(!cftr.contains("possibly affected"), "{cftr}");
    }

    #[test]
    fn x_linked_rows_say_how_they_pass_on_not_the_partner_rule() {
        let c = pycompat::json::loads(
            r#"{"genes_on_list": 3292, "set_aside": [],
                "carriers": [
                  {"gene":"CFTR","condition":"cystic fibrosis","inheritance":"AR","variant":"chr7:117559590 A>G","genotype":"het","significance":"Pathogenic"},
                  {"gene":"DMD","condition":"Duchenne muscular dystrophy","inheritance":"XL","variant":"chrX:31500000 C>T","genotype":"het","significance":"Pathogenic"},
                  {"gene":"MECP2","condition":"Rett syndrome","inheritance":"XLD","variant":"chrX:154030000 C>T","genotype":"het","significance":"Pathogenic"}
                ],
                "hom_or_hemizygous": [
                  {"gene":"G6PD","condition":"G6PD deficiency","inheritance":"XL","variant":"chrX:154532000 C>T","genotype":"hemi","significance":"Pathogenic"}
                ]}"#,
        )
        .unwrap();
        let lines = lines(&D::new(&c, "carrier"), &[]).unwrap();
        let row = |gene: &str| {
            lines
                .iter()
                .find(|l| l.starts_with(&format!("{gene} (")))
                .unwrap()
                .clone()
        };
        assert!(!row("CFTR").contains("X-linked"), "{}", row("CFTR"));
        let dmd = row("DMD");
        assert!(dmd.contains("each son a 1 in 2 chance"), "{dmd}");
        assert!(dmd.contains("whatever the partner carries"), "{dmd}");
        let mecp2 = row("MECP2");
        assert!(
            mecp2.contains("one changed copy can cause the condition"),
            "{mecp2}"
        );
        let g6pd = row("G6PD");
        assert!(g6pd.contains("not carrier status"), "{g6pd}");
    }

    /// A variant of RS1 that ClinVar also lists under CDKL5: CDKL5's row says
    /// where the variant lies and nothing of CDKL5's X-linked condition, for
    /// any sex and genotype, in both reports. RS1's own row keeps its text.
    #[test]
    fn a_row_held_for_another_gene_says_nothing_of_its_own_genes_condition() {
        use og_summary::collect::carrier::Carrier;
        use og_summary::collect::clinvar::{Floor, HitRecords};
        use og_summary::collect::two_hits::DeletionInputs;
        use pycompat::json::{Dump, dumps};
        let assets = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
        let deletions = DeletionInputs {
            annotsv: Ok(None),
            annotsv_unclassified: None,
            annotsv_doubt: None,
            step35: Ok(None),
        };
        for (held, own, (chrom, pos, r, a, genes)) in [
            (
                "CDKL5",
                "RS1",
                ("chrX", "18647309", "C", "G", "CDKL5:6792|RS1:6247"),
            ),
            (
                "OFD1",
                "TRAPPC2",
                ("chrX", "13714506", "C", "G", "OFD1:8481|TRAPPC2:6399"),
            ),
            (
                "IKBKG",
                "G6PD",
                ("chrX", "154546061", "T", "C", "IKBKG:8517|G6PD:2539"),
            ),
        ] {
            let info = format!(
                "GENEINFO={genes};CLNSIG=Pathogenic;\
                 CLNREVSTAT=criteria_provided,_single_submitter;CLNDN=not_provided"
            );
            let hits: Result<HitRecords, String> = Ok((
                Floor::default(),
                vec![
                    [
                        chrom,
                        pos,
                        ".",
                        r,
                        a,
                        ".",
                        "PASS",
                        &info,
                        "GT:GQ:DP:AD",
                        "0/1:60:35:17,18",
                    ]
                    .map(str::to_owned)
                    .to_vec(),
                ],
            ));
            let card = Carrier::read(assets, &hits, &deletions).unwrap().to_json();
            let card = dumps(&card, &Dump::default()).unwrap();
            assert!(card.contains(r#""genotype": "het""#), "{card}");
            for (sex, genotype, own_text) in [
                ("female", "het", X_LINKED_CARRIER),
                ("male", "het", X_LINKED_HET_MALE),
                ("male", "hemi", "one changed copy on the only X"),
                ("male", "unknown", X_LINKED_UNREAD),
            ] {
                let card = card.replace(
                    r#""genotype": "het""#,
                    &format!(r#""genotype": "{genotype}""#),
                );
                let summary = Summary::parse(&format!(
                    r#"{{"sample": "S", "generated_utc": "2026-01-02 03:04 UTC",
                        "run": {{"started_utc": null, "declared_sex": "{sex}"}},
                        "databases": {{"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null}},
                        "cyp2d6": null, "manifest": [], "not_run": [], "not_assessed": [],
                        "sections": {{"carrier": {{"state": "ok", "data": {card}}}}}}}"#
                ))
                .unwrap();
                for shown in [
                    crate::text::report(&summary).unwrap(),
                    crate::html::report(&summary).unwrap(),
                ] {
                    let row = |gene: &str| {
                        let from = shown
                            .find(&format!("{gene} ("))
                            .unwrap_or_else(|| panic!("{gene}: {shown}"));
                        let rest = &shown[from..];
                        rest[..rest.find(['\n', '<']).unwrap_or(rest.len())].to_owned()
                    };
                    let said = row(held);
                    assert!(said.contains(GENE_ELSEWHERE), "{sex} {genotype}: {said}");
                    assert!(
                        said.contains(&format!(
                            "in none of {held}, so it is not counted for {held}"
                        )),
                        "{sex} {genotype}: {said}"
                    );
                    for word in ["X-linked", "changed copy", "carrier status", "dominant"] {
                        assert!(!said.contains(word), "{sex} {genotype}, {word}: {said}");
                    }
                    let kept = row(own);
                    assert!(kept.contains(own_text), "{sex} {genotype}: {kept}");
                    assert!(!shown.contains(X_DOMINANT_NOTE), "{shown}");
                }
            }
        }
    }

    /// An XL gene with a separate X-linked dominant disorder (the `dominant`
    /// cell) keeps the XL clause: that flag names another disorder, not the
    /// mode of this allele, so the row says the mode is not known.
    #[test]
    fn a_dominant_flag_on_an_xl_gene_does_not_make_the_row_x_linked_dominant() {
        let c = pycompat::json::loads(
            r#"{"genes_on_list": 3292, "set_aside": [], "carriers": [
                  {"gene":"CLCN4","condition":"CLCN4-related X-linked intellectual disability syndrome","inheritance":"XL","dominant":"XLD","variant":"chrX:10200000 C>T","genotype":"het","significance":"Pathogenic"}
                ]}"#,
        )
        .unwrap();
        let lines = lines(&D::new(&c, "carrier"), &[]).unwrap();
        let row = lines.iter().find(|l| l.starts_with("CLCN4 (")).unwrap();
        assert!(!row.contains("X-linked dominant:"), "{row}");
        assert!(row.contains("each son a 1 in 2 chance"), "{row}");
        assert!(
            row.contains("whether one changed copy can cause signs is not known"),
            "{row}"
        );
    }

    /// The full card, in both reports: the X-linked row says how it passes
    /// on, and the card's caveat keeps the partner rule to autosomal
    /// recessive genes and the father in a daughter's risk.
    #[test]
    fn the_full_card_gives_no_blanket_partner_rule_under_an_x_linked_row() {
        let summary = Summary::parse(
            r#"{"sample": "S", "generated_utc": "2026-01-02 03:04 UTC",
                "run": {"started_utc": null, "declared_sex": "female"},
                "databases": {"clinvar_release": null, "cpsr_clinvar_release": null, "hla_database": null},
                "cyp2d6": null, "manifest": [], "not_run": [], "not_assessed": [],
                "sections": {"carrier": {"state": "ok", "data": {"genes_on_list": 3292, "set_aside": [],
                  "carriers": [{"gene":"DMD","condition":"Duchenne muscular dystrophy","inheritance":"XL","variant":"chrX:31500000 C>T","genotype":"het","significance":"Pathogenic"}]}}}}"#,
        )
        .unwrap();
        for page in [
            crate::text::report(&summary).unwrap(),
            crate::html::report(&summary).unwrap(),
        ] {
            assert!(page.contains("each son a 1 in 2 chance"), "{page}");
            assert!(
                !page.contains("the result matters for a child when a partner carries a change in the same gene"),
                "{page}"
            );
            assert!(
                page.contains("a child is at risk when both partners carry a disease-causing change for the same condition"),
                "{page}"
            );
            assert!(
                page.contains(
                    "the risk for a daughter also depends on the X she gets from her father"
                ),
                "{page}"
            );
        }
    }
}
