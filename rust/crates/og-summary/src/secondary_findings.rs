//! The sample's secondary-findings preference and its reporting scope.
//! CPSR runs panel 0. A gene already on that panel is a primary target.

use indexmap::IndexMap;
pub use og_runlog::files::{FIELD, PREFERENCE, filtered, secondary_findings_enabled as enabled};
use og_steps::sv::chrom_key;
use pycompat::json::Value;
use std::borrow::Cow;
use std::collections::HashMap;
use std::sync::LazyLock;

pub const REPORT_MARKER: &str = r#"<meta name="owngenome-secondary-findings" content="false">"#;
pub const REPORT_PENDING: &str = "The saved report is hidden until a filtered report is ready.";
pub const ANNOTSV_SPANS_MARKER: &str =
    r#"<meta name="owngenome-annotsv-spans-filtered" content="true">"#;
const ANNOTSV_SPANS_FIELD: &str = "annotsv_spans_filtered";

/// A renderer may attest to the span filter only for a filtered source
/// summary whose AnnotSV rows already pass it.
pub fn can_mark_annotsv_spans_filtered(summary: &Value) -> bool {
    filtered(summary) && !crate::collect::group_c::saved_annotsv_has_withheld_spans(summary)
}

/// Write the preference and, when applicable, the span-filter provenance
/// into a generated JSON sidecar.
pub fn mark_filtered_sidecar(fields: &mut IndexMap<String, Value>, summary: &Value) {
    if filtered(summary) {
        fields.insert(FIELD.into(), Value::Bool(false));
        if can_mark_annotsv_spans_filtered(summary) {
            fields.insert(ANNOTSV_SPANS_FIELD.into(), Value::Bool(true));
        }
    }
}

/// A legacy sidecar carries both opt-out attestations on its own bytes.
pub fn annotsv_spans_filtered(sidecar: &Value) -> bool {
    filtered(sidecar)
        && matches!(sidecar, Value::Object(fields)
            if fields.get(ANNOTSV_SPANS_FIELD) == Some(&Value::Bool(true)))
}

const ACMG: &str = include_str!("../../../../assets/acmg_sf.tsv");
const PRIMARY: &str = include_str!("../../../../assets/cpsr_acmg_primary.txt");
const GENE_SEPARATORS: [char; 8] = ['|', ',', ';', '&', ' ', '/', '(', ')'];

/// The disease `assets/acmg_sf.tsv` (the copy built into og) lists `gene`
/// for: its `phenotype` cell. `None` for a gene not on the list or a `.`
/// cell.
pub fn listed_phenotype(gene: &str) -> Option<&'static str> {
    listed_cell(gene, "phenotype")
}

/// The cell of `gene` in the column `name` of that list; `None` for a gene
/// not on the list or a `.` cell.
pub(crate) fn listed_cell(gene: &str, name: &str) -> Option<&'static str> {
    let mut column = None;
    for line in ACMG.lines().filter(|l| !l.starts_with('#')) {
        let cells: Vec<&'static str> = line.split('\t').collect();
        match cells.first() {
            Some(&"gene") => column = cells.iter().position(|c| *c == name),
            Some(g) if *g == gene => {
                return column
                    .and_then(|i| cells.get(i).copied())
                    .filter(|p| !matches!(*p, "" | "."));
            }
            _ => {}
        }
    }
    None
}

static SECONDARY_ONLY: LazyLock<Vec<&'static str>> = LazyLock::new(|| {
    let primary: Vec<_> = PRIMARY.lines().filter(|l| !l.starts_with('#')).collect();
    ACMG.lines()
        .filter(|line| !line.starts_with('#'))
        .filter_map(|line| line.split_once('\t').map(|(gene, _)| gene))
        .filter(|gene| *gene != "gene" && !primary.contains(gene))
        .collect()
});

/// The genes that [`hides`] closes: the same list for every sample.
pub fn withheld_genes() -> &'static [&'static str] {
    &SECONDARY_ONLY
}

/// True if any named gene is a secondary target only. Withhold a row with
/// mixed annotations as a unit so its condition and variant do not reappear
/// under a second name. CPSR has its own row for a primary cancer finding.
pub fn hides(genes: &str) -> bool {
    genes.split(GENE_SEPARATORS).any(|gene| {
        let symbol = gene.split(':').next().unwrap_or_default();
        SECONDARY_ONLY
            .iter()
            .any(|gene| gene.eq_ignore_ascii_case(symbol))
    })
}

/// The sections on medicines. They are a primary result of their own
/// analysis, even for an ACMG gene.
pub const PGX_SECTIONS: [&str; 4] = ["pharmcat", "cpic", "pypgx", "cyrius"];

/// True if a small variant is a secondary finding: `genes` names a
/// secondary-only gene, or the variant touches the span of one. In a span
/// that two genes share, a row that names the other gene is a result of that
/// gene. A row that names no gene, or one that the tables do not place there,
/// is not: its place decides.
pub fn hides_variant(genes: &str, chrom: &str, pos: &str, reference: &str) -> bool {
    if hides(genes) {
        return true;
    }
    span_at(pos).is_some_and(|(first, last)| {
        let written = first.saturating_add((reference.len() as u64).saturating_sub(1));
        hides_place(genes, chrom.trim(), first, last.max(written))
    })
}

/// [`hides_variant`] by the place alone. `genes` keep a row only when they
/// name a gene that holds all it touches of each closed one.
fn hides_place(genes: &str, chrom: &str, first: u64, last: u64) -> bool {
    let chrom = chrom_key(chrom);
    let named = |listed: &str| {
        genes
            .split(GENE_SEPARATORS)
            .filter_map(|gene| gene.split(':').next())
            .any(|symbol| listed.eq_ignore_ascii_case(symbol))
    };
    SECONDARY_SPANS.values().any(|gene| {
        let (a, b) = (gene.start.max(first), gene.end.min(last));
        chrom.eq_ignore_ascii_case(gene.chrom)
            && a <= b
            && !gene_spans_at(chrom, i128::from(a))
                .any(|(listed, _, end)| i128::from(b) <= end && named(listed))
    })
}

/// The number at the start of `text`, with or without `,` at the thousands,
/// and the text after it.
fn number_at(text: &str) -> Option<(u64, &str)> {
    let b = text.as_bytes();
    let digits = |from: usize| b[from..].iter().take_while(|c| c.is_ascii_digit()).count();
    let mut end = digits(0);
    while b.get(end) == Some(&b',') && digits(end + 1) == 3 {
        end += 4;
    }
    let number = text[..end].replace(',', "").parse().ok()?;
    Some((number, &text[end..]))
}

/// The first and last base that the text after a chromosome gives: `100`,
/// `100-200`, or `100` with the alleles as ` CT>C`, `:CT:C` or `_CT/C`.
fn span_at(text: &str) -> Option<(u64, u64)> {
    let (first, rest) = number_at(text.trim_start())?;
    if let Some((end, _)) = rest.strip_prefix(['-', '_']).and_then(number_at) {
        return Some((first.min(end), first.max(end)));
    }
    let alleles = rest.trim_start_matches([' ', ':', '_']);
    let bases = alleles
        .bytes()
        .take_while(|c| b"ACGTNacgtn".contains(c))
        .count();
    let length = match alleles.as_bytes().get(bases) {
        Some(b'>' | b':' | b'/') => bases as u64,
        _ => 1,
    };
    Some((first, first.saturating_add(length.saturating_sub(1))))
}

/// Every place in `text`, as `(chromosome, first, last)`: the chromosome is
/// the word before a `:`, with or without `chr`, and [`span_at`] reads what
/// is after it.
fn places(text: &str) -> impl Iterator<Item = (&str, u64, u64)> {
    text.match_indices(':').filter_map(|(colon, _)| {
        let chrom = text[..colon]
            .trim_end()
            .rsplit(|c: char| !c.is_ascii_alphanumeric())
            .next()?;
        let (first, last) = span_at(&text[colon + 1..])?;
        Some((chrom, first, last))
    })
}

/// [`hides_variant`] for a row of a step's table: the genes its columns
/// `genes` name, and the place its columns `(chrom, pos, ref)` give.
pub fn hides_table_row(
    row: &pycompat::csv::DictRow,
    genes: &[&str],
    place: (&str, &str, &str),
) -> bool {
    let cell = |key: &str| row.get(key).flatten().unwrap_or_default();
    let genes: Vec<&str> = genes.iter().map(|key| cell(key)).collect();
    hides_variant(
        &genes.join(","),
        cell(place.0),
        cell(place.1),
        cell(place.2),
    )
}

/// The one-based, inclusive span of a gene of the ACMG list, as `(chrom,
/// start, end)`.
pub fn listed_span(gene: &str) -> Option<(&'static str, u64, u64)> {
    [SENSITIVE_SPANS, CARRIER_SPANS, OTHER_SF_SPANS]
        .into_iter()
        .flat_map(str::lines)
        .filter(|line| !line.starts_with('#'))
        .find_map(|line| {
            let mut cells = line.split('\t');
            if !cells.next()?.eq_ignore_ascii_case(gene) {
                return None;
            }
            Some((
                cells.next()?,
                cells.next()?.parse().ok()?,
                cells.next()?.parse().ok()?,
            ))
        })
}

// Prefer the pipeline's GENCODE spans where available. The OwnHealth
// catalog supplies the remaining spans it knows, without promoter padding.
const SENSITIVE_SPANS: &str = include_str!("../../../../assets/ownhealth/sensitive_genes.tsv");
const CARRIER_SPANS: &str = include_str!("../../../../assets/carrier_genes.tsv");
const OTHER_SF_SPANS: &str = include_str!("../../../../assets/acmg_sf_extra_spans.tsv");

struct GeneSpan {
    chrom: &'static str,
    start: u64,
    end: u64,
}

static SECONDARY_SPANS: LazyLock<HashMap<&'static str, GeneSpan>> = LazyLock::new(|| {
    [SENSITIVE_SPANS, CARRIER_SPANS, OTHER_SF_SPANS]
        .into_iter()
        .flat_map(str::lines)
        .filter(|line| !line.starts_with('#'))
        .filter_map(|line| {
            let mut cells = line.split('\t');
            let gene = cells.next()?;
            if !SECONDARY_ONLY.contains(&gene) {
                return None;
            }
            let chrom = chrom_key(cells.next()?);
            let start = cells.next()?.parse().ok()?;
            let end = cells.next()?.parse().ok()?;
            Some((gene, GeneSpan { chrom, start, end }))
        })
        .collect()
});

/// Whether the position lies in a secondary-only gene. Genes overlap, so a
/// row under another name can hold the variant of one: it is withheld too. On
/// a contig that is no chromosome nobody can tell, so that is withheld as well.
pub(crate) fn hides_position(chrom: &str, pos: u64) -> bool {
    let chrom = chrom_key(chrom);
    let chromosome =
        matches!(chrom, "X" | "Y") || (1..=22).any(|n: u8| chrom == n.to_string().as_str());
    !chromosome
        || SECONDARY_SPANS
            .values()
            .any(|gene| chrom == gene.chrom && gene.start <= pos && pos <= gene.end)
}

/// The listed genes that hold this position, each with its span.
pub(crate) fn gene_spans_at(
    chrom: &str,
    pos: i128,
) -> impl Iterator<Item = (&'static str, i128, i128)> {
    let chrom = chrom_key(chrom);
    [SENSITIVE_SPANS, CARRIER_SPANS, OTHER_SF_SPANS]
        .into_iter()
        .flat_map(str::lines)
        .filter(|line| !line.starts_with('#'))
        .filter_map(move |line| {
            let mut cells = line.split('\t');
            let gene = cells.next()?;
            let contig = chrom_key(cells.next()?);
            let start = cells.next()?.parse().ok()?;
            let end = cells.next()?.parse().ok()?;
            (contig.eq_ignore_ascii_case(chrom) && start <= pos && pos <= end)
                .then_some((gene, start, end))
        })
}

/// True if a one-based, inclusive region touches the span of a
/// secondary-only gene. It reads the fixed tables alone, so the answer says
/// nothing about the sample.
pub fn hides_region(chrom: &str, first: u64, last: u64) -> bool {
    let chrom = chrom_key(chrom);
    SECONDARY_SPANS.values().any(|gene| {
        chrom.eq_ignore_ascii_case(gene.chrom) && gene.start <= last && first <= gene.end
    })
}

pub(crate) fn no_assigned_genes(genes: &str) -> bool {
    genes
        .split(GENE_SEPARATORS)
        .all(|gene| matches!(gene.trim(), "" | "."))
}

/// AnnotSV records normally start at the anchor before the affected span.
/// Projected deletions start at the first deleted base. Ends are inclusive.
pub(crate) fn hides_annotsv_span(chrom: &str, start: &str, end: &str, projected: bool) -> bool {
    let (Ok(start), Ok(end)) = (start.trim().parse::<u64>(), end.trim().parse::<u64>()) else {
        return false;
    };
    let Some(start) = start.checked_sub(u64::from(projected)) else {
        return false;
    };
    let chrom = chrom_key(chrom.trim());
    start < end
        && SECONDARY_SPANS.values().any(|gene| {
            chrom.eq_ignore_ascii_case(gene.chrom) && start < gene.end && gene.start <= end
        })
}

/// Raw readouts that can carry unfiltered variants. Managed results still
/// show the filtered findings from these steps.
pub fn raw_result(path: &str) -> bool {
    matches!(
        path.split('/').next(),
        Some(
            "clinvar"
                | "clinical"
                | "slivar"
                | "cpsr"
                | "annotsv"
                | "sv_merged"
                | "exomiser"
                | "couple"
                | "mei"
                | "recheck"
                | "facts"
                | "history"
        )
    )
}

fn has_hidden_gene(value: &Value) -> bool {
    match value {
        Value::Str(gene) => hides(gene),
        Value::Array(genes) => genes.iter().any(has_hidden_gene),
        Value::Object(genes) => genes.keys().any(|gene| hides(gene)),
        _ => false,
    }
}

/// Filter other result collections which carry a gene or genes per row.
pub(crate) fn prune_rows(value: &mut Value) {
    match value {
        Value::Object(fields) => {
            fields.retain(|key, value| {
                // A row of an open gene can name a call just inside a closed
                // one.
                show_linked_calls(key, value, &|chrom, first, last| {
                    !hides_region(chrom, first, last)
                }) && !hides(key)
                    && !hides_row(value)
            });
            fields.values_mut().for_each(prune_rows);
        }
        Value::Array(rows) => {
            rows.retain(|row| !hides_row(row));
            rows.iter_mut().for_each(prune_rows);
        }
        _ => {}
    }
}

/// Takes out of the field `key` of a ClinVar row the calls beside the hit
/// whose place `(chrom, first, last)` `show` does not let through. False when
/// nothing of the field is left.
fn show_linked_calls(key: &str, value: &mut Value, show: &dyn Fn(&str, u64, u64) -> bool) -> bool {
    let Value::Str(note) = value else {
        return true;
    };
    match key {
        "neighbour" => match og_clinvar::neighbour_note_where(note, show) {
            Some(shown) => *note = shown,
            None => return false,
        },
        "combined_allele" => *note = og_clinvar::linked_note_where(note, show),
        "call_doubt" => *note = og_clinvar::part_doubt_where(note, show),
        _ => {}
    }
    true
}

/// `value`, a saved summary or a part of one, without the calls beside a
/// ClinVar hit whose place `(chrom, first, last)` `show` does not let through,
/// for a reader that closes other places than this module does. The notes and
/// what is counted from them read as if those calls were not there.
pub fn hide_linked_calls(value: &mut Value, show: &dyn Fn(&str, u64, u64) -> bool) {
    match value {
        Value::Object(fields) => {
            fields.retain(|key, value| show_linked_calls(key, value, show));
            fields
                .values_mut()
                .for_each(|value| hide_linked_calls(value, show));
        }
        Value::Array(rows) => rows
            .iter_mut()
            .for_each(|value| hide_linked_calls(value, show)),
        _ => {}
    }
}

/// `value`, a saved summary or a part of one, without the calls that the note
/// of a ClinVar hit names beside it and that are `gone`, by the call as written
/// (`chr1:10 CT>C`) and the first and last base of its REF. What a row says of
/// a combined allele it is, or is a part of, stays.
pub fn drop_nearby_calls(value: &mut Value, gone: &dyn Fn(&str, u64, u64) -> bool) {
    match value {
        Value::Object(fields) => {
            fields.retain(|key, value| {
                let Value::Str(note) = value else {
                    return true;
                };
                match &key[..] {
                    "neighbour" => match og_clinvar::neighbour_note_without(note, gone) {
                        Some(kept) => *note = kept,
                        None => return false,
                    },
                    "combined_allele" => *note = og_clinvar::possible_link_without(note, gone),
                    _ => {}
                }
                true
            });
            fields
                .values_mut()
                .for_each(|value| drop_nearby_calls(value, gone));
        }
        Value::Array(rows) => rows
            .iter_mut()
            .for_each(|value| drop_nearby_calls(value, gone)),
        _ => {}
    }
}

/// A ClinVar hit's note on its called neighbours without those that touch the
/// span of a secondary-only gene, whatever other gene is there; `None` when
/// none is left.
pub fn shown_neighbour(note: &str) -> Option<String> {
    og_clinvar::neighbour_note_where(note, |chrom, first, last| !hides_region(chrom, first, last))
}

/// The data of the section `key` of a saved summary, for a reader that shows
/// its rows as text. With `filtered`, the secondary findings that an earlier
/// version left there are taken out first, also one inside a row of another
/// gene: the text of that row would give it.
pub fn shown_data<'a>(filtered: bool, key: &str, data: &'a Value) -> Cow<'a, Value> {
    fn closed(text: &str) -> bool {
        hides(text) || places(text).any(|(chrom, first, last)| hides_place("", chrom, first, last))
    }
    fn drop_names(value: &mut Value) {
        match value {
            Value::Object(fields) => {
                fields.retain(|key, _| !closed(key));
                fields.values_mut().for_each(drop_names);
            }
            Value::Array(rows) => {
                rows.retain(|row| !matches!(row, Value::Str(text) if closed(text)));
                rows.iter_mut().for_each(drop_names);
            }
            _ => {}
        }
    }
    if !filtered || PGX_SECTIONS.contains(&key) {
        return Cow::Borrowed(data);
    }
    if hides_row(data) {
        return Cow::Owned(Value::Null);
    }
    let mut data = data.clone();
    prune_rows(&mut data);
    drop_names(&mut data);
    Cow::Owned(data)
}

/// The keys of a row of the summary that name its gene, for the lookup and
/// the search too. "locus" is how the repeat expansions, the
/// CFTR/UGT1A1/SLC6A4 readings and the Locityper rows name theirs (HTT, CFTR,
/// HLA-DRB1).
pub const GENE_KEYS: [&str; 6] = ["gene", "genes", "Gene", "SYMBOL", "symbol", "locus"];

/// The values of a row that name its gene.
fn gene_values(fields: &IndexMap<String, Value>) -> impl Iterator<Item = &Value> {
    GENE_KEYS
        .iter()
        .chain(&["gene_name"])
        .filter_map(|key| fields.get(*key))
}

/// True if a row of the summary is a secondary finding: it names a
/// secondary-only gene, or a place it gives is one by [`hides_variant`]. A
/// structural variant (`sv`) that names a gene is not read by its place:
/// AnnotSV names every gene it touches.
pub fn hides_row(row: &Value) -> bool {
    let Value::Object(fields) = row else {
        return false;
    };
    if gene_values(fields).any(has_hidden_gene) {
        return true;
    }
    let text = |key: &str| match fields.get(key) {
        Some(Value::Str(text)) => text.clone(),
        Some(Value::Int(n)) => n.to_string(),
        _ => String::new(),
    };
    let genes: Vec<&str> = gene_values(fields)
        .flat_map(|value| match value {
            Value::Str(gene) => vec![gene.as_str()],
            Value::Object(genes) => genes.keys().map(String::as_str).collect(),
            Value::Array(genes) => genes
                .iter()
                .filter_map(|gene| match gene {
                    Value::Str(gene) => Some(gene.as_str()),
                    _ => None,
                })
                .collect(),
            _ => Vec::new(),
        })
        .collect();
    let genes = genes.join(",");
    hides_variant(&genes, &text("chrom"), &text("pos"), &text("ref"))
        || ["variant", "locus"].iter().any(|key| {
            places(&text(key)).any(|(chrom, first, last)| hides_place(&genes, chrom, first, last))
        })
        || (no_assigned_genes(&genes) && {
            let projected = fields.get("projected_deletion") == Some(&Value::Bool(true));
            places(&text("sv")).any(|(chrom, first, last)| {
                hides_annotsv_span(chrom, &first.to_string(), &last.to_string(), projected)
            })
        })
}

/// Gene annotations in a clinical or prioritized VCF. Read the CSQ header
/// once and use the same symbol field on every transcript in a record.
#[derive(Default)]
pub struct VcfGenes {
    symbol: Option<usize>,
}

impl VcfGenes {
    /// Read the CSQ header or test a record: by its genes, and by its place
    /// when no annotation names another gene there.
    pub fn hides(&mut self, line: &str) -> bool {
        if line.starts_with("##INFO=<ID=CSQ") {
            self.symbol = line
                .split_once("Format: ")
                .and_then(|(_, format)| format.split('"').next())
                .and_then(|format| format.split('|').position(|name| name == "SYMBOL"));
        }
        if line.starts_with('#') {
            return false;
        }
        let Some(info) = line.split('\t').nth(7) else {
            return false;
        };
        let info = crate::collect::text::info_map(info);
        let mut genes: Vec<&str> = ["PGP_GENE", "GENEINFO"]
            .iter()
            .filter_map(|tag| info.get(tag).copied())
            .collect();
        if let (Some(slot), Some(csq)) = (self.symbol, info.get("CSQ")) {
            genes.extend(
                csq.split(',')
                    .filter_map(|transcript| transcript.split('|').nth(slot)),
            );
        }
        let mut cells = line.split('\t');
        let (chrom, pos) = (cells.next(), cells.next());
        hides_variant(
            &genes.join(","),
            chrom.unwrap_or_default(),
            pos.unwrap_or_default(),
            cells.nth(1).unwrap_or_default(),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use pycompat::json::loads;

    /// Each gene of a table, with the span its columns give.
    fn genes(table: &'static str) -> Vec<(&'static str, Option<(i128, i128)>)> {
        let mut rows = table
            .lines()
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
            .map(|l| l.split('\t').collect::<Vec<_>>());
        let header = rows.next().unwrap();
        let column = |name| header.iter().position(|c| *c == name);
        let gene = column("gene").unwrap();
        rows.map(|r| {
            let number = |name| r.get(column(name)?)?.parse().ok();
            (r[gene], number("start").zip(number("end")))
        })
        .collect()
    }

    #[test]
    fn every_listed_gene_has_a_span() {
        let acmg = genes(include_str!("../../../../assets/acmg_sf.tsv"));
        let carrier = genes(CARRIER_SPANS);
        assert!(acmg.len() > 80 && carrier.len() > 3000);
        let spanned: std::collections::HashSet<&str> =
            [SENSITIVE_SPANS, CARRIER_SPANS, OTHER_SF_SPANS]
                .into_iter()
                .flat_map(genes)
                .filter(|(_, span)| span.is_some_and(|(start, end)| 0 < start && start < end))
                .map(|(gene, _)| gene)
                .collect();
        let missing: Vec<&str> = acmg
            .into_iter()
            .chain(carrier)
            .map(|(gene, _)| gene)
            .filter(|gene| !spanned.contains(gene))
            .collect();
        assert!(missing.is_empty(), "no span for {missing:?}");
        let at = |chrom, pos| gene_spans_at(chrom, pos).any(|(g, ..)| g == "ENG" || g == "HNF1A");
        assert!(at("chr9", 127_820_000) && at("12", 120_980_000));
        assert!(!at("chr9", 127_855_233) && !at("chr12", 120_978_542));
    }

    #[test]
    fn a_row_is_hidden_under_every_key_and_form_that_names_its_gene() {
        let row = |text: &str| pycompat::json::loads(text).unwrap();
        for key in GENE_KEYS.iter().chain(&["gene_name"]) {
            for (value, hidden) in [
                (r#""LDLR""#, true),
                (r#"["CFTR","LDLR"]"#, true),
                (r#"{"LDLR":1}"#, true),
                (r#""a receptor (LDLR)""#, true),
                (r#""CFTR/LDLR""#, true),
                (r#""CFTR""#, false),
                (r#"{"CFTR":1}"#, false),
            ] {
                let text = format!(r#"{{"{key}":{value},"rsid":"rs900000001"}}"#);
                assert_eq!(hides_row(&row(&text)), hidden, "{text}");
            }
        }
    }

    #[test]
    fn a_variant_without_a_gene_is_placed_by_its_position() {
        // LDLR, by its name or by its place.
        assert!(hides_variant("LDLR:3949", "chr1", "1", "C"));
        for genes in ["", ".", "LOC1:1", "CFTR"] {
            assert!(hides_variant(genes, "chr19", "11105600", "C"), "{genes}");
            assert!(hides_variant(genes, "19", "11105600", "C"), "{genes}");
            assert!(!hides_variant(genes, "chr19", "11000000", "C"), "{genes}");
        }
        // A deletion that starts before the gene and reaches it.
        assert!(!hides_variant("", "chr19", "11089410", "CCCC"));
        assert!(hides_variant("", "chr19", "11089410", &"C".repeat(20)));
        // FAS and ACTA2 share a span. A row that names FAS is its result.
        assert!(!hides_variant("FAS", "chr10", "88960000", "C"));
        assert!(hides_variant("", "chr10", "88960000", "C"));
        assert!(hides_variant("FAS|ACTA2", "chr10", "88960000", "C"));
        // FAS starts inside ACTA2: a change that also covers bases of ACTA2
        // alone is not a result of FAS only.
        assert!(!hides_place("FAS", "chr10", 88_960_000, 89_000_000));
        assert!(hides_place("FAS", "chr10", 88_940_000, 88_960_000));
        let mut vcf = VcfGenes::default();
        assert!(!vcf.hides("##INFO=<ID=CSQ,Description=\"Format: Allele|SYMBOL\">"));
        assert!(vcf.hides("chr19\t11105600\t.\tC\tT\t.\tPASS\tCSQ=T|"));
        assert!(!vcf.hides("chr19\t11000000\t.\tC\tT\t.\tPASS\tCSQ=T|"));
    }

    /// The place counts in every spelling that a summary or a reader has.
    #[test]
    fn a_place_is_read_in_every_spelling() {
        let hidden = |fields: &str| {
            hides_row(&loads(&format!(r#"{{{fields},"rsid":"rs900000001"}}"#)).unwrap())
        };
        // LDLR is chr19:11089418-11133820.
        for closed in [
            "chr19:11105600",
            "19:11105600",
            "Chr19:11,105,600",
            "chr19: 11105600",
            "chr19:11105600 C>T",
            "chr19:11105600:C:T",
            "19:11105600:C:T",
            "chr19:11105600_C/T",
            "chr19:11105600-11105605",
            "chr19:11105600_11105605",
            "chr19:11000000-12000000",
            "DEL chr19:11105600-11105700",
            "chr7:100 A>G and chr19:11105600 C>T",
            "chr7:100,19:11105600",
            "chr19:11089416 CCC>C",
            "chr19:11089416:CCC:C",
            "chr19:11089416_CCC/C",
        ] {
            for key in ["variant", "locus"] {
                assert!(hidden(&format!(r#""{key}":"{closed}""#)), "{key} {closed}");
                assert!(
                    hidden(&format!(r#""gene":"CFTR","{key}":"{closed}""#)),
                    "{closed}"
                );
            }
        }
        assert!(hidden(r#""sv":"19:11105600-11105700""#));
        assert!(hidden(r#""chrom":"chr19","pos":"11105600-11105605""#));
        assert!(hidden(
            r#""chrom":"chr7","pos":100,"variant":"chr19:11105600:C:T""#
        ));
        for open in [
            "chr19:11000000:C:T",
            "chr19:1110560:C:T",
            "chr19:11089416:C:T",
            "chr19:11000000-11000100",
            "chr7:11105600:C:T",
            "NM_000527.5:c.100C>T",
            "HTT",
            "",
        ] {
            assert!(!hidden(&format!(r#""variant":"{open}""#)), "{open}");
        }
        assert!(!hidden(r#""gene":"FAS","variant":"chr10:88960000:C:T""#));
        assert!(hidden(r#""variant":"chr10:88960000:C:T""#));
    }

    #[test]
    fn annotsv_span_catalog_covers_every_secondary_only_gene() {
        for gene in SECONDARY_ONLY.iter() {
            let span = &SECONDARY_SPANS[gene];
            assert!(
                span.start > 0 && span.start <= span.end,
                "invalid span for {gene}"
            );
        }
        assert!(!hides_annotsv_span("chr17", "43044800", "43045000", false));
        assert!(hides_annotsv_span("Chr12", "51906907", "51906908", false));
        assert!(!hides_annotsv_span("12", "51923361", "51923362", false));
        assert!(hides_annotsv_span("12", "51900000", "52000000", false));
        assert!(!hides_annotsv_span("Y", "51900000", "52000000", false));
    }

    #[test]
    fn pruning_hides_secondary_gene_names_regardless_of_case() {
        assert!(hides("BRCA1|myh7:1"));
        assert!(!hides("brca1"));

        let mut value = loads(
            r#"{"by_gene":{"mYh7":{"count":1},"brca1":{"count":2}},
                "rows":[{"genes":["CFTR","myh7"]},{"gene":"brca1"}]}"#,
        )
        .unwrap();
        prune_rows(&mut value);
        let expected =
            loads(r#"{"by_gene":{"brca1":{"count":2}},"rows":[{"gene":"brca1"}]}"#).unwrap();
        assert_eq!(value, expected);
    }
}
