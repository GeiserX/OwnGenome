//! The one visibility rule. [`visible`] decides whether a finding may leave
//! the server; every tool calls it before it builds counts, totals, pages
//! and related lists, so a closed result leaves no trace.
//!
//! A row is hidden when any of these holds:
//!
//! 1. The run's secondary findings are off or unknown, and the row names an
//!    ACMG SF gene (all 84 of `assets/acmg_sf.tsv`, in any of its genes or
//!    words) or a locus in the span of one. Nothing reopens it.
//! 2. Its level is `act` and `act` is not open for the sample.
//! 3. `sensitive` is not open and the row names a sensitive gene
//!    (`assets/ownhealth/sensitive_genes.tsv`: APOE, the ACMG cancer and
//!    heart genes, prion, repeats), a locus in one's padded span, or the
//!    APOE polygenic score PGS000334.
//! 4. The row is about the same variant or event as a row hidden by 1 to
//!    3. Different alleles at one position are different variants. The
//!    genes of a hidden row ("BRCA1,NBR2", or a deletion over many) are not
//!    closed with it: another finding in one of them must not go missing,
//!    or that would tell of the hidden row.
//! 5. For a child, or while any family folder cannot be read, `open` is
//!    ignored: 2 and 3 always apply.
//! 6. It names another sample: the sample-identity matches and the couple
//!    screen, whose text and evidence carry the other sample's folder
//!    name. This version serves one sample at a time under its alias, so
//!    they never leave.
//! 7. It stands for a row the report could not read. What that row held,
//!    and so whether 1 to 4 would hide it, cannot be told.

use crate::config::Kind;
use og_facts::panels::{Panels, SPAN_PAD_BP};
use og_live::results::{FindingView, VariantKey};
use og_render::index::{Closable, loci_and_ends, veil_of};
use og_runlog::files::RunStatus;
use pycompat::json::Value;
use std::cell::Cell;
use std::collections::BTreeSet;
use std::path::Path;

/// The APOE polygenic score: a sensitive result whatever gene it names.
pub const APOE_SCORE: &str = "PGS000334";

/// The fixed gene lists, read once at start.
#[derive(Debug, Clone)]
pub struct Lists {
    /// The ACMG SF genes, upper case.
    acmg: Vec<String>,
    /// The padded spans of the ACMG SF genes that are not sensitive.
    acmg_spans: Vec<(String, String, i128, i128)>,
    /// gene (upper case), chromosome, start, end (padded), group.
    sensitive: Vec<(String, String, i128, i128, String)>,
}

impl Lists {
    pub fn load(assets: &Path) -> Result<Lists, String> {
        let p = Panels::load(assets)?;
        let acmg: Vec<String> = p.acmg.iter().map(|(g, _)| g.to_uppercase()).collect();
        if acmg.len() < 80 {
            return Err(format!(
                "{}: the ACMG SF list has {} genes, fewer than ACMG SF v3.3's 84",
                assets.display(),
                acmg.len()
            ));
        }
        let pad = i128::from(SPAN_PAD_BP);
        let mut acmg_spans = Vec::new();
        for gene in &acmg {
            if p.sensitive
                .iter()
                .any(|(s, _)| s.gene.eq_ignore_ascii_case(gene))
            {
                continue;
            }
            let (chrom, start, end) = og_summary::secondary_findings::listed_span(gene)
                .ok_or_else(|| format!("the ACMG SF gene {gene} has no span"))?;
            acmg_spans.push((
                gene.clone(),
                chrom.to_owned(),
                (i128::from(start) - pad).max(1),
                i128::from(end) + pad,
            ));
        }
        let sensitive = p
            .sensitive
            .iter()
            .map(|(s, group)| {
                (
                    s.gene.to_uppercase(),
                    s.chrom.clone(),
                    (i128::from(s.start) - pad).max(1),
                    i128::from(s.end) + pad,
                    group.clone(),
                )
            })
            .collect();
        Ok(Lists {
            acmg,
            acmg_spans,
            sensitive,
        })
    }

    /// The lists as fixed tests give them, padded as [`Lists::load`] pads.
    #[cfg(test)]
    pub fn of(acmg: &[&str], sensitive: &[(&str, &str, i128, i128, &str)]) -> Lists {
        Lists {
            acmg: acmg.iter().map(|g| g.to_uppercase()).collect(),
            acmg_spans: Vec::new(),
            sensitive: sensitive
                .iter()
                .map(|(g, c, a, b, grp)| {
                    (
                        (*g).to_uppercase(),
                        (*c).to_owned(),
                        (*a - i128::from(SPAN_PAD_BP)).max(1),
                        *b + i128::from(SPAN_PAD_BP),
                        (*grp).to_owned(),
                    )
                })
                .collect(),
        }
    }
}

/// The run's secondary-findings setting (`CPSR_SECONDARY_FINDINGS`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sf {
    Shown,
    Off,
    Unknown,
}

impl Sf {
    pub fn name(self) -> &'static str {
        match self {
            Sf::Shown => "shown",
            Sf::Off => "off",
            Sf::Unknown => "unknown",
        }
    }
}

/// The name of the sample folder's saved secondary-findings preference,
/// which the pipeline's own opt-out writes and reads first.
pub const SAVED: &str = ".owngenome-secondary-findings";

/// The setting, read in the pipeline's order: the saved preference
/// (`saved`: its bytes, `Ok(None)` when there is none), then the
/// `cpsr_secondary_findings` line of `logs/run_status.tsv`, then the
/// recorded command (read with the parser `og recheck --rerun` uses, which
/// never runs it). Where the pipeline takes a missing record as shown, this
/// takes it as unknown: a run must say what it did.
///
/// The command counts only when its `switches` line names both
/// `CPSR_SECONDARY_FINDINGS` and `TOOLS`, so an unset switch is told from
/// one the run did not record. Its `--cpsr_secondary_findings` arguments
/// pass on to Nextflow; when they and the switch disagree, it is unknown.
/// A switch given twice, or a launcher without its sample and sex, is
/// unknown too.
/// A run limited with `TOOLS` may have rerun a few steps of an earlier
/// opted-out run, so only an explicit `true` shows the findings then.
pub fn secondary_findings(saved: Result<Option<&[u8]>, ()>, status: Option<&RunStatus>) -> Sf {
    let explicit = |v: &str| match v {
        "true" => Sf::Shown,
        "false" => Sf::Off,
        _ => Sf::Unknown,
    };
    match saved {
        Err(()) => return Sf::Unknown,
        Ok(Some(bytes)) => {
            return std::str::from_utf8(bytes).map_or(Sf::Unknown, |v| explicit(v.trim()));
        }
        Ok(None) => {}
    }
    let Some(status) = status else {
        return Sf::Unknown;
    };
    if let Some(v) = status.meta.get("cpsr_secondary_findings") {
        return explicit(v);
    }
    let Some(cmd) = status.meta.get("command").filter(|c| !c.is_empty()) else {
        return Sf::Unknown;
    };
    let Some(switches) = status.meta.get("switches") else {
        return Sf::Unknown;
    };
    let named: Vec<&str> = switches.split_whitespace().collect();
    if !named.contains(&"CPSR_SECONDARY_FINDINGS") || !named.contains(&"TOOLS") {
        return Sf::Unknown;
    }
    let Some(call) = og_recheck::rerun::parse_call(cmd, switches) else {
        return Sf::Unknown;
    };
    // A switch given twice, or a launcher without its sample and sex, is a
    // command of another shape.
    let times = |k: &str| call.env.iter().filter(|(n, _)| n == k).count();
    if times("CPSR_SECONDARY_FINDINGS") > 1 || times("TOOLS") > 1 || call.args.len() < 2 {
        return Sf::Unknown;
    }
    let get = |k: &str| {
        call.env
            .iter()
            .find(|(n, _)| n == k)
            .map(|(_, v)| v.as_str())
    };
    // The sample and the sex come first; the last argument wins.
    let mut arg = None;
    let mut args = call.args.iter().skip(2);
    while let Some(a) = args.next() {
        if a == "--cpsr_secondary_findings" {
            arg = Some(args.next().map_or("", String::as_str));
        } else if let Some(v) = a.strip_prefix("--cpsr_secondary_findings=") {
            arg = Some(v);
        }
    }
    let switch = match get("CPSR_SECONDARY_FINDINGS") {
        Some("false") => Sf::Off,
        Some("true") => Sf::Shown,
        Some("") if get("TOOLS").is_none() => Sf::Shown,
        Some(_) => Sf::Unknown,
        None if get("TOOLS").is_some() => Sf::Unknown,
        None => Sf::Shown,
    };
    match (arg.map(explicit), get("CPSR_SECONDARY_FINDINGS")) {
        (None, _) => switch,
        (Some(a), None) => a,
        (Some(a), Some(_)) if a == switch => a,
        (Some(_), Some(_)) => Sf::Unknown,
    }
}

/// What decides visibility for one sample, built once per request from one
/// read of its files.
#[derive(Debug, Clone)]
pub struct Ctx {
    pub act_closed: bool,
    pub sensitive_closed: bool,
    pub sf: Sf,
    /// The closed genes and their spans.
    spans: Vec<Closable>,
    /// What the hidden rows are about.
    events: Vec<Event>,
}

/// The variant or event of a hidden row: its places, and its genes for a
/// result that has no place, like a repeat or a copy number.
#[derive(Debug, Clone)]
struct Event {
    places: Vec<Place>,
    genes: BTreeSet<String>,
}

impl Event {
    fn of(row: &FindingView) -> Event {
        let variants = row
            .evidence
            .iter()
            .filter(|(label, _)| matches!(&label[..], "Variant" | "Supporting variants"))
            .map(|(_, value)| value);
        let texts = [&row.viewer, &row.detail].into_iter().flatten();
        Event {
            places: finding_places(row, texts.chain(variants).map(String::as_str)),
            genes: genes(row).into_iter().collect(),
        }
    }

    /// Whether a row with the places `here` and `genes` is about this event.
    fn is_of(&self, here: &[Place], genes: &BTreeSet<String>) -> bool {
        if self.places.is_empty() && here.is_empty() {
            return !genes.is_empty() && self.genes == *genes;
        }
        self.places
            .iter()
            .any(|hidden| here.iter().any(|place| same_variant(place, hidden)))
    }
}

/// The places in `texts` of a finding, and the variant it reads: a call that
/// needs confirmation can give that in its text only. The genome viewer's
/// place is the place of that variant.
fn finding_places<'a>(row: &FindingView, texts: impl IntoIterator<Item = &'a str>) -> Vec<Place> {
    let mut out = places(texts);
    if let Some(key) = &row.variant_key {
        let viewer = places(row.viewer.as_deref());
        for place in &mut out {
            if place.allele.is_none() && viewer.iter().any(|v| v.span == place.span) {
                place.allele = Some(key.clone());
            }
        }
        let (chrom, pos) = key.place();
        out.push(Place {
            span: (format!("chr{chrom}"), pos.into(), pos.into()),
            allele: Some(key.clone()),
        });
    }
    out
}

/// The places a row of the summary gives for its variant or event.
fn row_places(row: &Value) -> Vec<Place> {
    let Value::Object(fields) = row else {
        return Vec::new();
    };
    let text = |key: &str| match fields.get(key) {
        Some(Value::Str(text)) => text.clone(),
        Some(Value::Int(n)) => n.to_string(),
        _ => String::new(),
    };
    let site = format!(
        "{}:{} {}>{}",
        text("chrom"),
        text("pos"),
        text("ref"),
        text("alt")
    );
    places([&site[..], &text("variant"), &text("sv")])
}

/// Whether a row closes with the results to act on. The row that an older
/// summary has for a deletion and a small variant in one gene tells of the
/// deletion, whose own row can be one of them.
fn closes_with_act(row: &FindingView) -> bool {
    row.closes_with_act() || row.id.starts_with("two-hits-")
}

/// Where a variant is, and which one it is when the row gives its alleles.
#[derive(Debug, Clone)]
struct Place {
    /// Chromosome, first and last base.
    span: (String, i128, i128),
    allele: Option<VariantKey>,
}

/// The places that the texts of one row give. The row can write one place
/// with its alleles and again without them (the genome viewer's): the first
/// says which variant it is, so the second is left out.
fn places<'a>(texts: impl IntoIterator<Item = &'a str>) -> Vec<Place> {
    let mut out = Vec::new();
    for text in texts {
        for (end, span) in loci_and_ends(text) {
            let alleles = alleles(&span, &text[end..]);
            if alleles.is_empty() {
                out.push(Place { span, allele: None });
                continue;
            }
            out.extend(alleles.into_iter().map(|key| Place {
                span: span.clone(),
                allele: Some(key),
            }));
        }
    }
    let known: Vec<_> = out
        .iter()
        .filter(|p| p.allele.is_some())
        .map(|p| p.span.clone())
        .collect();
    out.retain(|p| p.allele.is_some() || !known.contains(&p.span));
    out
}

/// The alleles written right after a place: ` C>T`, ` C>G,T` or `:C:T`.
/// None when one of them is not of plain bases.
fn alleles(span: &(String, i128, i128), after: &str) -> Vec<VariantKey> {
    let (rest, between) = match after.as_bytes().first() {
        Some(b' ') => (after.trim_start_matches(' '), '>'),
        Some(b':') => (&after[1..], ':'),
        _ => return Vec::new(),
    };
    let Some((reference, rest)) = rest.split_once(between) else {
        return Vec::new();
    };
    let end = rest
        .find(|c: char| !c.is_ascii_alphanumeric() && !matches!(c, ',' | '*' | '<' | '.'))
        .unwrap_or(rest.len());
    let plain = |allele: &str| {
        !allele.is_empty()
            && allele
                .bytes()
                .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N'))
    };
    // One mark can end the phrase. More dots cut a long allele short
    // (`GAAAAAAAAAAA...(61bp)`): what is left of it is not the allele.
    let listed = &rest[..end];
    let listed = listed.strip_suffix([',', '.']).unwrap_or(listed);
    let alts: Vec<&str> = listed.split(',').collect();
    if !plain(reference) || !alts.iter().all(|alt| plain(alt)) {
        return Vec::new();
    }
    let (chrom, pos) = (&span.0, span.1.to_string());
    alts.iter()
        .filter_map(|alt| VariantKey::from_parts(chrom, &pos, reference, alt))
        .collect()
}

/// The longest change whose place two sources can write differently.
const SMALL_VARIANT_BP: i128 = 50;

/// Whether two places are of one variant. The alleles decide when both have
/// them. Otherwise it is the same span, or two small ones that overlap: a
/// small variant inside a long deletion is another one.
fn same_variant(a: &Place, b: &Place) -> bool {
    if let (Some(a), Some(b)) = (&a.allele, &b.allele) {
        return a == b;
    }
    let (a, b) = (&a.span, &b.span);
    let small = |p: &(String, i128, i128)| p.2 - p.1 < SMALL_VARIANT_BP;
    a == b || (a.0 == b.0 && small(a) && small(b) && a.1 <= b.2 && b.1 <= a.2)
}

/// The text of a row the rule reads: everything the row shows of itself, its
/// own caveats too, and its id split into words. The caveats of its section
/// are the same for every genome and name genes that no result is in, so they
/// do not count.
fn row_text(row: &FindingView) -> String {
    let mut t = String::new();
    for part in [
        row.gene.as_deref().unwrap_or(""),
        &row.title,
        &row.text,
        row.detail.as_deref().unwrap_or(""),
        row.viewer.as_deref().unwrap_or(""),
        &row.id.replace('-', " "),
    ] {
        t.push_str(part);
        t.push(' ');
    }
    for (label, value) in &row.evidence {
        t.push_str(label);
        t.push(' ');
        t.push_str(value);
        t.push(' ');
    }
    for caveat in &row.finding_caveats {
        t.push_str(caveat);
        t.push(' ');
    }
    t
}

/// The genes a row names: its gene field ("BRCA1,NBR2" is two) and every
/// gene it lists (a structural variant names only its first gene there).
pub(crate) fn genes(row: &FindingView) -> Vec<String> {
    row.gene
        .iter()
        .chain(&row.genes)
        .flat_map(|g| {
            g.split(|c: char| !(c.is_ascii_alphanumeric() || c == '-' || c == '.' || c == '_'))
        })
        .filter(|g| !g.is_empty())
        .map(str::to_uppercase)
        .collect()
}

fn gene_span(id: &str, gene: &str) -> Closable {
    Closable {
        id: id.to_owned(),
        gene: Some(gene.to_owned()),
        locus: None,
    }
}

/// What is closed before any row is read: the genes and their padded places.
fn closed_spans(lists: &Lists, sensitive_closed: bool, sf: Sf) -> Vec<Closable> {
    let mut base = Vec::new();
    if sf != Sf::Shown {
        base.extend(lists.acmg.iter().map(|g| gene_span("sf", g)));
        base.extend(lists.acmg_spans.iter().map(|(g, c, a, b)| Closable {
            id: "sf".into(),
            gene: Some(g.clone()),
            locus: Some((c.clone(), *a, *b)),
        }));
        base.extend(
            lists
                .sensitive
                .iter()
                .filter(|s| s.4.starts_with("acmg_sf"))
                .map(|(g, c, a, b, _)| Closable {
                    id: "sf".into(),
                    gene: Some(g.clone()),
                    locus: Some((c.clone(), *a, *b)),
                }),
        );
    }
    if sensitive_closed {
        base.extend(lists.sensitive.iter().map(|(g, c, a, b, _)| Closable {
            id: "sensitive".into(),
            gene: Some(g.clone()),
            locus: Some((c.clone(), *a, *b)),
        }));
        base.push(gene_span("sensitive", APOE_SCORE));
    }
    base
}

impl Ctx {
    /// `open` is what the config opens for this sample; `child` says the
    /// sample is a child, or that who is a child cannot be told.
    pub fn new(
        lists: &Lists,
        open: &BTreeSet<Kind>,
        child: bool,
        sf: Sf,
        rows: &[FindingView],
    ) -> Ctx {
        let act_closed = child || !open.contains(&Kind::Act);
        let sensitive_closed = child || !open.contains(&Kind::Sensitive);
        let base = closed_spans(lists, sensitive_closed, sf);
        // Rule 4: a hidden row closes its own variant or event, and no gene.
        let events = rows
            .iter()
            .filter(|row| {
                (act_closed && closes_with_act(row)) || veil_of(&base, &row_text(row)).is_some()
            })
            .map(Event::of)
            .collect();
        Ctx {
            act_closed,
            sensitive_closed,
            sf,
            spans: base,
            events,
        }
    }

    /// Takes out of a saved summary the calls beside a ClinVar hit whose whole
    /// REF touches a closed place. A note names a long REF by its first base
    /// and its length, so the rule for a row's text would read the first base
    /// alone. The findings are built from what is left, prose and counts too.
    pub fn close_linked_calls(
        lists: &Lists,
        open: &BTreeSet<Kind>,
        child: bool,
        sf: Sf,
        summary: &mut Value,
    ) {
        let spans = closed_spans(lists, child || !open.contains(&Kind::Sensitive), sf);
        let plain = |chrom: &str| chrom.trim_start_matches("chr").to_ascii_uppercase();
        og_summary::secondary_findings::hide_linked_calls(summary, &|chrom, first, last| {
            let (first, last) = (i128::from(first), i128::from(last));
            !spans
                .iter()
                .filter_map(|c| c.locus.as_ref())
                .any(|(c, a, b)| plain(c) == plain(chrom) && first <= *b && *a <= last)
        });
    }

    /// Takes out of a saved summary the calls beside a ClinVar hit that are the
    /// variant of a hidden row. The note of an open finding would name that
    /// variant, and [`visible`] would hide the finding with it. So the rule is
    /// the one of [`visible`], and also a long change that a hidden structural
    /// variant gives base for base. A note shortens an allele of more than 20
    /// bases: then the first base decides. True when a note lost a call: the
    /// rows are then read again.
    pub fn close_hidden_calls(&self, summary: &mut Value) -> bool {
        let took = Cell::new(false);
        og_summary::secondary_findings::drop_nearby_calls(summary, &|variant, first, last| {
            let here = places([variant]);
            let (first, last) = (i128::from(first), i128::from(last));
            // A deletion's REF starts at the base before it.
            let whole = |hidden: &Place| {
                let (chrom, a, b) = &hidden.span;
                here.iter().any(|place| place.span.0 == *chrom)
                    && b - a + 1 >= SMALL_VARIANT_BP
                    && (*a == first || *a == first + 1)
                    && *b == last
            };
            let gone = self.events.iter().any(|event| {
                event.is_of(&here, &BTreeSet::new()) || event.places.iter().any(whole)
            });
            took.set(took.get() || gone);
            gone
        });
        took.get()
    }

    /// The summary without the rows of a hidden row's variant or event. The
    /// report words some findings by what else it found ("More than one
    /// variant of this gene"), so the shown ones are built from this.
    pub fn without_hidden(&self, summary: &Value) -> Value {
        let mut out = summary.clone();
        self.drop_hidden(&mut out);
        out
    }

    fn drop_hidden(&self, value: &mut Value) {
        match value {
            Value::Object(fields) => {
                if self.act_closed
                    && let Some(Value::Object(two)) = fields.get_mut("two_hits")
                {
                    two.insert("genes".into(), Value::Array(Vec::new()));
                }
                fields.values_mut().for_each(|v| self.drop_hidden(v));
            }
            Value::Array(rows) => {
                rows.retain(|row| {
                    let here = row_places(row);
                    !self.events.iter().any(|event| {
                        !event.places.is_empty() && event.is_of(&here, &BTreeSet::new())
                    })
                });
                rows.iter_mut().for_each(|v| self.drop_hidden(v));
            }
            _ => {}
        }
    }

    /// The kinds closed for this sample.
    pub fn closed(&self) -> Vec<String> {
        let mut out = Vec::new();
        if self.act_closed {
            out.push("act".to_owned());
        }
        if self.sensitive_closed {
            out.push("sensitive".to_owned());
        }
        out
    }

    /// The kinds no setting opens for this sample.
    pub fn withheld(&self) -> Vec<String> {
        if self.sf == Sf::Shown {
            Vec::new()
        } else {
            vec!["secondary_findings".to_owned()]
        }
    }
}

/// The ids of the sample-identity rows that name another sample (rule 6).
const OTHER_SAMPLE: [&str; 2] = ["same-person", "possible-same-person"];

/// Rules 6 and 7: rows no setting shows.
fn never_shown(row: &FindingView) -> bool {
    OTHER_SAMPLE.contains(&row.id.as_str())
        || row.section == "couple"
        || row.id.starts_with("unreadable-")
}

/// Whether `row` may leave the server.
pub fn visible(row: &FindingView, ctx: &Ctx) -> bool {
    if never_shown(row) {
        return false;
    }
    let text = row_text(row);
    let (here, genes) = (
        finding_places(row, [&text[..]]),
        genes(row).into_iter().collect(),
    );
    !(ctx.act_closed && closes_with_act(row))
        && veil_of(&ctx.spans, &text).is_none()
        && !ctx.events.iter().any(|event| event.is_of(&here, &genes))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    pub(crate) fn row(
        id: &str,
        level: &'static str,
        gene: Option<&str>,
        title: &str,
    ) -> FindingView {
        FindingView {
            id: id.into(),
            level,
            level_words: "",
            section: "clinvar",
            title: title.into(),
            text: String::new(),
            gene: gene.map(str::to_owned),
            genes: Vec::new(),
            detail: None,
            evidence: Vec::new(),
            caveat: Vec::new(),
            finding_caveats: Vec::new(),
            plan: &[],
            viewer: None,
            close_with_act: false,
            variant_key: None,
        }
    }

    pub(crate) fn lists() -> Lists {
        Lists::of(
            &["BRCA1", "ATP7B", "MAX"],
            &[
                ("BRCA1", "chr17", 43_044_295, 43_170_245, "acmg_sf_cancer"),
                ("APOE", "chr19", 44_905_791, 44_909_393, "apoe"),
            ],
        )
    }

    /// A hidden structural variant takes the same change out of a note, and no
    /// other one inside it.
    #[test]
    fn a_hidden_structural_variant_closes_its_own_call_alone() {
        let note = |reference: &str, pos: u32| {
            let tag = format!("chr1:{pos}:{reference}:C:5:unknown:same_gene");
            og_summary::collect::clinvar::neighbour_note_for_gene(tag.as_bytes(), None).unwrap()
        };
        let long = "C".to_owned() + &"A".repeat(54);
        for (hidden, reference, gone) in [
            ("chr1:45331941-45331994", &long[..], true),
            ("chr1:45331940-45331994", &long[..], true),
            // 50 bases, the shortest change that counts as long here.
            ("chr1:45331941-45331990", &long[..51], true),
            ("chr2:45331941-45331994", &long[..], false),
            ("chr1:45331941-45400000", &long[..], false),
            ("chr1:45300000-45400000", &long[..], false),
            ("chr1:45300000-45400000", "CA", false),
        ] {
            let ctx = Ctx {
                act_closed: true,
                sensitive_closed: false,
                sf: Sf::Shown,
                spans: Vec::new(),
                events: vec![Event {
                    places: places([hidden]),
                    genes: BTreeSet::new(),
                }],
            };
            let saved = pycompat::json::loads(&format!(
                r#"{{"hits": [{{"neighbour": "{}"}}]}}"#,
                note(reference, 45_331_940)
            ))
            .unwrap();
            let mut left = saved.clone();
            assert_eq!(
                ctx.close_hidden_calls(&mut left),
                gone,
                "{hidden} {reference}"
            );
            assert_eq!(left == saved, !gone, "{hidden} {reference}");
            assert!(!ctx.close_hidden_calls(&mut left), "{hidden} {reference}");
        }
    }

    fn status(cmd: &str) -> RunStatus {
        let mut st = RunStatus::default();
        st.meta.insert("command".into(), cmd.into());
        st.meta
            .insert("switches".into(), og_recheck::rerun::SWITCHES.join(" "));
        st
    }

    #[test]
    fn secondary_findings_setting() {
        let base = "cd /d && {}/x/scripts/run-all.sh S male";
        let sf = |st: &RunStatus| secondary_findings(Ok(None), Some(st));
        let run = |pre: &str| sf(&status(&base.replace("{}", pre)));
        assert_eq!(run(""), Sf::Shown);
        assert_eq!(run("CPSR_SECONDARY_FINDINGS=false "), Sf::Off);
        assert_eq!(run("CPSR_SECONDARY_FINDINGS=true "), Sf::Shown);
        assert_eq!(run("CPSR_SECONDARY_FINDINGS=maybe "), Sf::Unknown);
        // A run limited to some steps may sit on an earlier opted-out run.
        assert_eq!(run("TOOLS=prs "), Sf::Unknown);
        assert_eq!(run("TOOLS=prs CPSR_SECONDARY_FINDINGS=true "), Sf::Shown);
        // The arguments pass on to Nextflow; the last one wins.
        let args = |a: &str| {
            sf(&status(&format!(
                "cd /d && /x/scripts/run-all.sh S male {a}"
            )))
        };
        assert_eq!(args("--cpsr_secondary_findings false"), Sf::Off);
        assert_eq!(args("--cpsr_secondary_findings=false"), Sf::Off);
        assert_eq!(
            args("--cpsr_secondary_findings false --cpsr_secondary_findings true"),
            Sf::Shown
        );
        assert_eq!(args("--cpsr_secondary_findings"), Sf::Unknown);
        // A switch and an argument that disagree.
        assert_eq!(
            sf(&status(
                "cd /d && CPSR_SECONDARY_FINDINGS=false /x/scripts/run-all.sh S male --cpsr_secondary_findings true"
            )),
            Sf::Unknown
        );
        assert_eq!(
            run("CPSR_SECONDARY_FINDINGS=false CPSR_SECONDARY_FINDINGS=true "),
            Sf::Unknown
        );
        assert_eq!(sf(&status("cd /d && /x/scripts/run-all.sh")), Sf::Unknown);
        // Without a switches line naming both switches, unset is unknown.
        let mut st = status(&base.replace("{}", ""));
        st.meta.shift_remove("switches");
        assert_eq!(sf(&st), Sf::Unknown);
        st.meta.insert("switches".into(), "TOOLS THREADS".into());
        assert_eq!(sf(&st), Sf::Unknown);
        st.meta
            .insert("switches".into(), "CPSR_SECONDARY_FINDINGS THREADS".into());
        assert_eq!(sf(&st), Sf::Unknown);
        // The recorded setting and the saved preference come first.
        let mut st = status(&base.replace("{}", ""));
        st.meta
            .insert("cpsr_secondary_findings".into(), "false".into());
        assert_eq!(sf(&st), Sf::Off);
        let shown = status(&base.replace("{}", ""));
        let saved = |b: &[u8]| secondary_findings(Ok(Some(b)), Some(&shown));
        assert_eq!(saved(b"false\n"), Sf::Off);
        assert_eq!(saved(b"maybe\n"), Sf::Unknown);
        assert_eq!(saved(b"\xff"), Sf::Unknown);
        let off = status(&base.replace("{}", "CPSR_SECONDARY_FINDINGS=false "));
        assert_eq!(
            secondary_findings(Ok(Some(b"true\n")), Some(&off)),
            Sf::Shown
        );
        assert_eq!(secondary_findings(Err(()), Some(&shown)), Sf::Unknown);
        assert_eq!(secondary_findings(Ok(None), None), Sf::Unknown);
        assert_eq!(sf(&status("nextflow run main.nf")), Sf::Unknown);
        assert_eq!(sf(&RunStatus::default()), Sf::Unknown);
    }

    #[test]
    fn every_gene_of_a_multi_gene_row_is_gated() {
        let rows = [
            row(
                "sv-del-1",
                "review",
                Some("FOO1"),
                "Large DEL over FOO1, ATP7B",
            ),
            row("cv-2", "review", Some("CFTR"), "Pathogenic change in CFTR"),
        ];
        let ctx = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Off, &rows);
        assert!(!visible(&rows[0], &ctx));
        assert!(visible(&rows[1], &ctx));
        let shown = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Shown, &rows);
        assert!(visible(&rows[0], &shown));
    }

    #[test]
    fn a_closed_act_row_hides_its_own_event_and_no_gene() {
        let at = |id: &str, level, gene: &str, place: Option<&str>| {
            let mut r = row(id, level, Some(gene), "A change");
            r.viewer = place.map(str::to_owned);
            r
        };
        // The viewer gives the place alone, and the detail its alleles.
        let alleles = |id: &str, variant: &str| {
            let mut r = at(id, "review", "FOO5", variant.split(' ').next());
            r.detail = Some(variant.into());
            r
        };
        let mut pair = at("act-pair", "act", "FOO5", Some("chr5:100"));
        pair.evidence = vec![(
            "Supporting variants".into(),
            "chr5:100 A>G and chr5:900 C>T".into(),
        )];
        let rows = [
            at("act-sv", "act", "FOO1,FOO2", Some("17:1000-90000")),
            at("act-repeat", "act", "FOO3", None),
            pair,
            at("same-sv", "review", "FOO2", Some("chr17:1000-90000")),
            at("same-repeat", "review", "FOO3", None),
            at("second-of-pair", "review", "FOO5", Some("chr5:900")),
            at("two-hits-foo2", "review", "FOO2", None),
            at("in-the-sv", "review", "FOO2", Some("chr17:2000")),
            at("no-place", "review", "FOO1", None),
            at("in-the-repeat-gene", "review", "FOO3", Some("chr4:50")),
            at("third", "review", "FOO5", Some("chr5:500")),
            alleles("other-allele", "chr5:900 C>A"),
            alleles("same-allele", "5:899 GC>GT"),
            alleles("other-beside-an-sv", "chr17:1000 C>A"),
        ];
        let shown = |open: &[Kind]| {
            let open = open.iter().copied().collect();
            let ctx = Ctx::new(&lists(), &open, false, Sf::Shown, &rows);
            rows.iter()
                .filter(|r| visible(r, &ctx))
                .map(|r| r.id.clone())
                .collect::<Vec<_>>()
        };
        assert_eq!(
            shown(&[Kind::Sensitive]),
            [
                "in-the-sv",
                "no-place",
                "in-the-repeat-gene",
                "third",
                "other-allele",
                "other-beside-an-sv"
            ]
        );
        assert_eq!(shown(&[Kind::Act, Kind::Sensitive]).len(), rows.len());
    }

    /// The alleles after a place, in every spelling the rows have. A text
    /// that is no pair of plain alleles gives none.
    #[test]
    fn alleles_are_read_after_their_place() {
        let same = |a: &str, b: &str| {
            let (a, b) = (places([a]), places([b]));
            assert_eq!((a.len(), b.len()), (1, 1), "{a:?} {b:?}");
            same_variant(&a[0], &b[0])
        };
        for (a, b) in [
            ("chr13:200 C>G", "13:200 c>g"),
            ("chr13:200 C>G", "chr13:200:C:G"),
            ("chr13:200 AGT>AT", "chr13:200 AG>A"),
            ("chr13:200 C>G", "chr13:200"),
            ("chr13:200 C>G", "chr13:200 DEL"),
            ("chr13:200 C>G", "chr13:200 C>*"),
            ("chr13:180-210", "chr13:200 C>G"),
        ] {
            assert!(same(a, b) && same(b, a), "{a} {b}");
        }
        for (a, b) in [
            ("chr13:200 C>G", "chr13:200 C>T"),
            ("chr13:200 C>G", "chr13:200:C:T"),
            ("chr13:200 CAG>C", "chr13:200 C>G"),
            ("chr13:200 C>G", "chr13:100-90000"),
        ] {
            assert!(!same(a, b) && !same(b, a), "{a} {b}");
        }
        assert_eq!(places(["chr13:200 C>G,T, het"]).len(), 2);
        assert_eq!(places(["chr13:200", "13:200 C>G (het)"]).len(), 1);
        assert_eq!(places(["chr5:1 A>G and chr5:9 C>T"]).len(), 2);
    }

    #[test]
    fn a_closed_gene_hides_its_variant_and_no_other_finding_of_a_neighbour() {
        let at = |id: &str, gene: &str, place: &str| {
            let mut r = row(id, "review", Some(gene), "Pathogenic change");
            r.viewer = Some(place.into());
            r
        };
        let rows = [
            at("hidden", "BRCA1,NBR2", "chr17:1234567"),
            at("hidden-sv", "BRCA1,NBR2", "17:1230000-1240000"),
            at("same-variant", "NBR2", "chr17:1234567"),
            at("same-sv", "NBR2", "chr17:1230000-1240000"),
            at("own", "NBR2", "chr17:1234000"),
        ];
        let ctx = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Shown, &rows);
        let shown: Vec<_> = rows
            .iter()
            .filter(|r| visible(r, &ctx))
            .map(|r| &r.id[..])
            .collect();
        assert_eq!(shown, ["own"]);
    }

    #[test]
    fn act_and_sensitive_are_closed_until_opened_and_never_for_a_child() {
        let rows = [
            row("act-1", "act", Some("CFTR"), "Two changes in CFTR"),
            row("apoe", "review", Some("APOE"), "APOE e4"),
            row("score", "review", None, "PGS000334 score"),
            row(
                "cv-cftr",
                "review",
                Some("CFTR"),
                "Pathogenic change in CFTR",
            ),
            row(
                "cv-gjb2",
                "review",
                Some("GJB2"),
                "Pathogenic change in GJB2",
            ),
        ];
        let none = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Shown, &rows);
        let shown: Vec<_> = rows
            .iter()
            .filter(|r| visible(r, &none))
            .map(|r| &r.id[..])
            .collect();
        // cv-cftr is about the closed act row's gene, and neither has a
        // place (rule 4).
        assert_eq!(shown, ["cv-gjb2"]);
        let all = BTreeSet::from([Kind::Act, Kind::Sensitive]);
        let open = Ctx::new(&lists(), &all, false, Sf::Shown, &rows);
        assert!(rows.iter().all(|r| visible(r, &open)));
        let child = Ctx::new(&lists(), &all, true, Sf::Shown, &rows);
        assert_eq!(rows.iter().filter(|r| visible(r, &child)).count(), 1);
        assert_eq!(child.closed(), ["act", "sensitive"]);
    }

    #[test]
    fn loci_inside_a_padded_span_are_gated() {
        let mut r = row("cv-x", "review", Some("NBR2"), "Pathogenic change");
        r.viewer = Some("chr17:43043000".into());
        let ctx = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Shown, &[]);
        assert!(
            !visible(&r, &ctx),
            "1 295 bp before BRCA1, inside the 2 kb pad"
        );
        r.viewer = Some("chr17:43030000".into());
        assert!(visible(&r, &ctx));
    }
}
