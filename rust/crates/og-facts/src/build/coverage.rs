use std::collections::{BTreeMap, HashMap, HashSet};

use og_summary::callability::{
    CALLABLE_SHARE, CLINICAL_PANEL, OwnerStatus, format_percent, has_callable_bases,
};
use pycompat::json::Value;

use super::missing;
use super::structural::paraphase_counted;
use super::{
    ACMG_SF, Ctx, get, has_older, int, list, mean_depth, number, obj, old_report, put, s, section,
    text,
};
use crate::rules::{MAX_TEXT, clean_text, gene_ok};
use og_summary::collect::group_c::t1k_quality;
use og_summary::collect::post::{ARRAY_MARK, EXOME_MARK, NO_CHRX_MARK};
use og_summary::collect::sections::{coding_exons, exon_name};
use og_summary::secondary_findings;
use std::sync::LazyLock;

// Unpadded GRCh38 coordinates, one-based and inclusive. Prefer GENCODE's
// carrier spans over the sensitive list, as the secondary-findings filter does.
struct Span {
    chrom: &'static str,
    start: u64,
    end: u64,
}

/// The catalogue of step 16b, as this version ships it.
const CALLABILITY_GENES: &str = include_str!("../../../../../assets/callability_genes.tsv");

/// The genes of that catalogue: the ones hard to read, with the ID a summary
/// gives their list, and the ones listed for ACMG SF or CPIC alone.
struct Catalogue {
    hard: HashSet<&'static str>,
    hard_id: String,
    panel: HashSet<&'static str>,
}

static CATALOGUE: LazyLock<Catalogue> = LazyLock::new(|| {
    let genes = |panel: bool| -> HashSet<&'static str> {
        CALLABILITY_GENES
            .lines()
            .filter(|line| !line.starts_with('#'))
            .skip(1)
            .filter_map(|row| {
                let mut cells = row.split('\t');
                let gene = cells.next()?;
                ((cells.nth(4)? == CLINICAL_PANEL) == panel).then_some(gene)
            })
            .collect()
    };
    let hard = genes(false);
    Catalogue {
        hard_id: og_summary::collect::sections::catalog_id(hard.iter().copied()),
        hard,
        panel: genes(true),
    }
});

static SPANS: LazyLock<HashMap<String, Span>> = LazyLock::new(|| {
    let mut spans = HashMap::new();
    for (table, bed) in [
        (
            include_str!("../../../../../assets/ownhealth/sensitive_genes.tsv"),
            false,
        ),
        (
            include_str!("../../../../../assets/carrier_genes.tsv"),
            false,
        ),
        (
            include_str!("../../../../../assets/acmg_sf_extra_spans.tsv"),
            false,
        ),
        (CALLABILITY_GENES, true),
    ] {
        for row in table.lines().filter(|r| !r.starts_with('#')) {
            let mut cells = row.split('\t');
            let Some(gene) = cells.next() else { continue };
            if bed {
                cells.next(); // HGNC ID
            }
            let (Some(chrom), Some(start), Some(end)) = (cells.next(), cells.next(), cells.next())
            else {
                continue;
            };
            let (Ok(start), Ok(end)) = (start.parse::<u64>(), end.parse()) else {
                continue;
            };
            spans.insert(
                gene.to_ascii_uppercase(),
                Span {
                    chrom,
                    start: start + u64::from(bed),
                    end,
                },
            );
        }
    }
    spans
});

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GapReason {
    OutsideScope,
    PartialScope,
    UnknownScope,
    Unreadable(&'static str),
    NotRead,
    NotMeasured,
    Array,
    Exome,
    Other,
}

/// Parsed once per report. Do not resolve BED paths from a saved summary.
#[derive(Default)]
pub struct CalledScope {
    pub autosomes: Option<Vec<String>>,
    pub chrx: Option<bool>,
    pub intervals: bool,
    pub partial: bool,
    pub unknown: bool,
    ranges: BTreeMap<String, Vec<(u64, u64)>>,
    assay: Option<GapReason>,
}

fn chromosome(name: &str) -> Option<String> {
    let name = name.strip_prefix("chr").unwrap_or(name);
    if !matches!(name, "X" | "Y" | "M" | "MT") && !(1..=22).any(|n| n.to_string() == name) {
        return None;
    }
    Some(format!("chr{name}"))
}

impl CalledScope {
    pub fn parse(summary: &Value) -> Self {
        let mut result = Self::default();
        let scope = get(summary, &["scope"]);
        let mark = text(summary, &["sections", "clinvar", "partial"])
            .or_else(|| text(summary, &["scope", "mark"]));
        result.assay = match mark {
            Some(ARRAY_MARK) => Some(GapReason::Array),
            Some(EXOME_MARK) => Some(GapReason::Exome),
            _ => None,
        };
        let manifest = list(summary, &["manifest"]).iter().find_map(|row| {
            if let Value::Array(cols) = row
                && let [Value::Str(kind), Value::Str(key), Value::Str(value)] = cols.as_slice()
                && kind == "run"
                && key == "intervals"
                && !value.trim().is_empty()
            {
                Some(value.trim())
            } else {
                None
            }
        });
        result.partial = mark.is_some()
            || manifest.is_some()
            || get(summary, &["scope", "partial"]) == Some(&Value::Bool(true));
        if result.read(scope, manifest).is_none()
            || (result.partial
                && !(mark == Some(NO_CHRX_MARK) && result.chrx == Some(false))
                && result.assay.is_none()
                && !result.intervals
                && result
                    .autosomes
                    .as_ref()
                    .is_none_or(|names| names.len() == 22))
        {
            result.unknown = true;
            result.partial = true;
        }
        // Summaries predating the site mark still recorded X separately.
        result.partial |= result.chrx == Some(false);
        result
    }

    fn read(&mut self, scope: Option<&Value>, manifest: Option<&str>) -> Option<()> {
        let mut intervals = manifest;
        if let Some(v) = scope {
            let Value::Object(_) = v else { return None };
            if let Some(values) = get(v, &["autosomes"]) {
                let Value::Array(names) = values else {
                    return None;
                };
                let mut autosomes = Vec::new();
                for name in names {
                    let Value::Str(name) = name else { return None };
                    let chrom = chromosome(name)?;
                    if !chrom.as_bytes()[3].is_ascii_digit() || autosomes.contains(&chrom) {
                        return None;
                    }
                    autosomes.push(chrom);
                }
                if let Some(n) = get(v, &["autosomes_covered"])
                    && n != &Value::Int(autosomes.len() as i128)
                {
                    return None;
                }
                self.partial |= autosomes.len() < 22;
                self.autosomes = Some(autosomes);
            }
            if let Some(x) = get(v, &["chrx"]) {
                let Value::Bool(x) = x else { return None };
                self.chrx = Some(*x);
            }
            match get(v, &["intervals"]) {
                Some(Value::Str(t)) if manifest.is_none_or(|m| m == t.trim()) => {
                    intervals = Some(t.trim())
                }
                None | Some(Value::Null) => {}
                _ => return None,
            }
            if self.autosomes.is_none() && intervals.is_none() {
                return None;
            }
        }
        if let Some(regions) = intervals {
            self.partial = true;
            self.intervals = true;
            if regions.is_empty() {
                return None;
            }
            for region in regions.split_whitespace() {
                let (chrom, start, end) = if let Some((chrom, coords)) = region.split_once(':') {
                    let (a, b) = coords.split_once('-')?;
                    let pos = |s: &str| {
                        s.bytes()
                            .all(|b| b.is_ascii_digit())
                            .then(|| s.parse::<u64>().ok())
                            .flatten()
                    };
                    let (start, end) = (pos(a)?, pos(b)?);
                    if start == 0 || start > end {
                        return None;
                    }
                    (chrom, start, end)
                } else {
                    (region, 1, u64::MAX)
                };
                self.ranges
                    .entry(chromosome(chrom)?)
                    .or_default()
                    .push((start, end));
            }
            for ranges in self.ranges.values_mut() {
                ranges.sort_unstable();
            }
        }
        Some(())
    }

    fn gap(&self, gene: &str) -> Option<GapReason> {
        use GapReason::UnknownScope;
        if self.unknown {
            return Some(UnknownScope);
        }
        if self.autosomes.is_none() && !self.intervals {
            return self.assay;
        }
        let Some(span) = SPANS.get(&gene.to_ascii_uppercase()) else {
            return if self.partial {
                Some(UnknownScope)
            } else {
                self.assay
            };
        };
        self.within(span.chrom, span.start, span.end)
    }

    /// Why a one-based position gives no evidence, from the run's called
    /// regions alone.
    pub fn site(&self, chrom: &str, pos: u64) -> Option<GapReason> {
        if self.unknown {
            return Some(GapReason::UnknownScope);
        }
        if self.autosomes.is_none() && !self.intervals {
            return self.assay;
        }
        let Some(chrom) = chromosome(chrom) else {
            return Some(GapReason::UnknownScope);
        };
        self.within(&chrom, pos, pos)
    }

    fn within(&self, chrom: &str, first: u64, last: u64) -> Option<GapReason> {
        use GapReason::{OutsideScope, PartialScope, UnknownScope};
        match chrom {
            "chrX" if self.chrx == Some(false) => return Some(OutsideScope),
            "chrX" if self.chrx.is_none() && self.autosomes.is_some() => return Some(UnknownScope),
            // A run missing X or an autosome gives no evidence for Y or MT
            // unless explicit regions establish which sites were called.
            "chrY" | "chrM" | "chrMT"
                if !self.intervals
                    && (self.chrx == Some(false)
                        || self
                            .autosomes
                            .as_ref()
                            .is_some_and(|names| names.len() < 22)) =>
            {
                return Some(UnknownScope);
            }
            "chrX" | "chrY" | "chrM" | "chrMT" => {}
            name if self
                .autosomes
                .as_ref()
                .is_some_and(|a| !a.iter().any(|s| s == name)) =>
            {
                return Some(OutsideScope);
            }
            _ => {}
        }
        if self.intervals {
            let mut next = first;
            for &(start, end) in self.ranges.get(chrom).into_iter().flatten() {
                if end < next || start > last {
                    continue;
                }
                if start > next {
                    return Some(PartialScope);
                }
                if end >= last {
                    return self.assay;
                }
                next = end + 1;
            }
            return Some(if next == first {
                OutsideScope
            } else {
                PartialScope
            });
        }
        self.assay
    }
}

/// The note of a gene step 16b's lists leave out.
const NO_RESULT: &str =
    "gene callability (step 16b) has no result for this gene, so whether it was read is not known";
/// Why step 16b's result shows nothing of this run.
const OLD_EXONS: &str = "the exon table of gene callability (step 16b) is from an earlier run";

struct Screen<'a> {
    summary: &'a Value,
    scope: CalledScope,
    call: Option<&'a Value>,
    unread: BTreeMap<String, &'a Value>,
    unproven: Option<(&'static str, String)>,
    unreadable: Option<&'static str>,
    /// The reason and the words for a step 16b that left no result of this run:
    /// it is from an earlier run, the step failed, or it holds no data.
    unusable: Option<(&'static str, &'static str)>,
    /// The lists of step 16b's result are not lists.
    malformed: bool,
    /// Step 16b measured this version's hard-to-read genes.
    hard_measured: bool,
    /// The clinical panel's genes step 16b read, each with its coding exons.
    /// `None` for a summary from before it measured them.
    panel_read: Option<HashSet<&'a str>>,
}

impl<'a> Screen<'a> {
    /// What shows that this gene's reads were there, once nothing shows that
    /// they were not.
    fn basis(&self, gene: &str) -> Basis {
        let panel = self.panel_read.as_ref().is_some_and(|p| p.contains(gene));
        if panel || (self.hard_measured && CATALOGUE.hard.contains(gene)) {
            Basis::Measured
        } else {
            Basis::MeanDepth
        }
    }

    /// The run measured the clinical panel, and has no result for this gene
    /// of it.
    fn panel_gap(&self, gene: &str) -> bool {
        CATALOGUE.panel.contains(gene)
            && self.panel_read.as_ref().is_some_and(|p| !p.contains(gene))
    }

    /// Why nothing shows that the rest of a gene with a PGx call was read,
    /// though step 16b left a result: that result cannot be used, or does not
    /// hold this gene. A run without step 16b gives no reason here.
    fn unproven_rest(&self, gene: &str) -> Option<(&'static str, String)> {
        if !CATALOGUE.hard.contains(gene) && !CATALOGUE.panel.contains(gene) {
            None
        } else if super::state(self.summary, "callability") == super::State::Unreadable {
            Some(missing(self.summary, "callability", ""))
        } else if self.unusable.is_some() || self.malformed {
            self.unproven.clone()
        } else {
            self.panel_gap(gene)
                .then(|| ("other", NO_RESULT.to_owned()))
        }
    }

    fn new(summary: &'a Value) -> Self {
        // A gene is read only when its coding exons are, on a genome as on an
        // exome, so an exon table from an earlier run shows nothing of this one.
        let old_exons = has_older(summary, "callability", "_callability_exons.bed.gz");
        let call = section(summary, "callability").filter(|_| !old_exons);
        let unusable = if old_exons {
            Some(("other", OLD_EXONS))
        } else {
            match super::state(summary, "callability") {
                super::State::Stale => Some((
                    "not_run",
                    "the result of gene callability (step 16b) is from an earlier run",
                )),
                super::State::Failed => Some(("not_run", "gene callability (step 16b) failed")),
                super::State::Ok if call.is_none() => Some((
                    "other",
                    "the result of gene callability (step 16b) is empty",
                )),
                super::State::Ok | super::State::Missing | super::State::Unreadable => None,
            }
        };
        let panel = call.and_then(|c| get(c, &[CLINICAL_PANEL]));
        let mut unread: BTreeMap<String, &Value> = BTreeMap::new();
        if let Some(c) = call {
            for e in list(c, &["not_read"])
                .iter()
                .chain(list(c, &["not_read_owned"]))
                .chain(list(c, &[CLINICAL_PANEL, "not_read"]))
            {
                if let Some(g) = text(e, &["gene"]) {
                    unread.insert(g.to_owned(), e);
                }
            }
        }
        // A gene counts as assessed by the ClinVar screen only with evidence
        // that its reads were there: the callability catalogue ran, and the
        // genome's mean depth reached its depth floor.
        let min_depth = call
            .and_then(|c| number(get(c, &["min_depth"])))
            .unwrap_or(og_summary::qc::GENE_DEPTH);
        let depth = mean_depth(summary);
        let malformed = call.is_some_and(|c| {
            !matches!(get(c, &["not_read"]), Some(Value::Array(_)))
                || !matches!(get(c, &["not_read_owned"]), None | Some(Value::Array(_)))
                || panel.is_some_and(|p| {
                    ["read", "not_read"]
                        .iter()
                        .any(|key| !matches!(get(p, &[key]), Some(Value::Array(_))))
                })
        });
        let unproven = match (call, depth) {
            (None, _) => Some(match unusable {
                Some((reason, why)) => (
                    reason,
                    format!("{why}, so whether this gene was read is not known"),
                ),
                None => missing(
                    summary,
                    "callability",
                    "gene callability (step 16b) did not run, so whether this gene was read is not known",
                ),
            }),
            (Some(_), _) if malformed => {
                Some(("other", "the gene callability lists could not be verified".to_owned()))
            }
            (_, None) if has_older(summary, "coverage", ".regions.bed.gz") => Some((
                "other",
                "the exome's mean depth (step 16b) rests on a file from an earlier run, so whether this gene was read is not known".to_owned(),
            )),
            (_, None) => Some(missing(
                summary, "coverage",
                "the coverage step (16) did not report a mean depth, so whether this gene was read is not known",
            )),
            (_, Some(d)) if d < min_depth => Some((
                "low_depth",
                format!("the genome's mean depth is {d}, below the {min_depth} reads a gene needs"),
            )),
            _ => None,
        };
        Self {
            summary,
            scope: CalledScope::parse(summary),
            call,
            unread,
            unproven,
            unreadable: ["clinvar", "callability", "coverage"]
                .into_iter()
                .find(|key| super::state(summary, key) == super::State::Unreadable),
            unusable,
            malformed,
            hard_measured: call.is_some_and(measured_this_catalogue),
            panel_read: panel.map(|p| {
                list(p, &["read"])
                    .iter()
                    .filter_map(|e| {
                        // Each coding exon measured: a table that left one out
                        // does not show that it was read.
                        let gene = text(e, &["gene"])?;
                        let exons = usize::try_from(int(get(e, &["exons"]))?).ok()?;
                        (exons > 0 && exons == coding_exons(gene)).then_some(gene)
                    })
                    .collect()
            }),
        }
    }
}

/// What a gene marked assessed rests on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Basis {
    /// Step 16b measured the gene itself, and read it.
    Measured,
    /// The genome's mean depth alone: step 16b did not measure this gene, or
    /// the summary is from before it did.
    MeanDepth,
    /// A dedicated caller's result for the gene.
    Call,
}

/// The witness has no public constructor. A negative screen needs current
/// evidence, depth and scope. A specific PGx or HLA call stands on its own.
mod verdict {
    use super::*;

    pub struct NegativeWitness(Basis);

    impl NegativeWitness {
        pub fn basis(&self) -> Basis {
            self.0
        }
    }

    /// Only the checked screen and a verified dedicated call can supply
    /// this witness. A caller cannot mint one with a bare unit value.
    ///
    /// ```compile_fail
    /// use og_facts::build::GeneAssessment;
    /// let _ = GeneAssessment::Assessed(());
    /// ```
    pub enum GeneAssessment {
        Closed,
        Assessed(NegativeWitness),
        Partial(GapReason),
        NotAssessed(GapReason),
    }

    impl GeneAssessment {
        pub fn word(&self) -> &'static str {
            match self {
                Self::Closed => "closed",
                Self::Assessed(_) => "assessed",
                Self::Partial(_) => "partial",
                Self::NotAssessed(_) => "not_assessed",
            }
        }

        pub(super) fn screen(evidence: &Screen<'_>, gene: &str) -> Self {
            use GapReason::*;
            let summary = evidence.summary;
            if let Some(key) = evidence.unreadable {
                return Self::NotAssessed(Unreadable(key));
            }
            if section(summary, "clinvar").is_none() {
                return Self::NotAssessed(NotMeasured);
            }
            let scope = evidence.scope.gap(gene);
            if scope == Some(OutsideScope) {
                return Self::NotAssessed(OutsideScope);
            }
            if evidence.unread.contains_key(gene) {
                return Self::NotAssessed(NotRead);
            }
            if evidence.unproven.is_some() {
                return Self::NotAssessed(NotMeasured);
            }
            if let Some(reason) = scope {
                return Self::Partial(reason);
            }
            if evidence.panel_gap(gene) {
                return Self::Partial(NotMeasured);
            }
            Self::Assessed(NegativeWitness(evidence.basis(gene)))
        }

        pub(super) fn dedicated(gene: &str, row: &Value) -> Self {
            let called = text(row, &["gene"]) == Some(gene)
                && (!list(row, &["alleles"]).is_empty()
                    || matches!(text(row, &["category"]), Some("pgx" | "hla"))
                    || text(row, &["status"]).is_some_and(|s| !s.is_empty() && s != "not called"));
            if called {
                Self::Assessed(NegativeWitness(Basis::Call))
            } else {
                Self::NotAssessed(GapReason::NotMeasured)
            }
        }
    }
}
use GeneAssessment::{NotAssessed, Partial};
pub use verdict::GeneAssessment;

/// For a request already allowed by the reader's visibility policy.
/// Unlike the v1 mean-depth fallback, a per-gene answer only attests to a
/// gene measured individually by step 16b.
pub fn gene_assessment(summary: &Value, gene: &str) -> GeneAssessment {
    GeneScreen::new(summary).assess(gene)
}

/// The same answer for many genes of one summary, with the saved evidence
/// it rests on.
pub struct GeneScreen<'a>(Screen<'a>);

impl<'a> GeneScreen<'a> {
    pub fn new(summary: &'a Value) -> Self {
        Self(Screen::new(summary))
    }

    pub fn scope(&self) -> &CalledScope {
        &self.0.scope
    }

    /// The saved row of a gene step 16b could not read.
    pub fn unread(&self, gene: &str) -> Option<&'a Value> {
        self.0
            .unread
            .iter()
            .find(|(name, _)| name.eq_ignore_ascii_case(gene))
            .map(|(_, row)| *row)
    }

    /// The least callable coding exon of such a gene ([`unread_exon`]).
    pub fn unread_exon(&self, gene: &str) -> Option<UnreadExon> {
        let (name, row) = self
            .0
            .unread
            .iter()
            .find(|(name, _)| name.eq_ignore_ascii_case(gene))?;
        let exon = text(row, &["worst_exon", "exon"])?;
        // Only a name step 16b gives: the summary's own text goes no further.
        if exon_name(exon)?.0 != name {
            return None;
        }
        let share =
            number(get(row, &["worst_exon", "share"])).filter(|s| (0.0..=1.0).contains(s))?;
        Some(UnreadExon {
            exon: exon.to_owned(),
            share,
        })
    }

    /// Why no gene of this run is shown to have been read.
    pub fn unproven(&self) -> Option<&str> {
        self.0.unproven.as_ref().map(|(_, why)| why.as_str())
    }

    /// The coding exons step 16b read of a gene of the clinical panel.
    pub fn exons(&self, gene: &str) -> Option<i128> {
        list(self.0.call?, &[CLINICAL_PANEL, "read"])
            .iter()
            .find(|row| text(row, &["gene"]).is_some_and(|name| name.eq_ignore_ascii_case(gene)))
            .and_then(|row| int(get(row, &["exons"])))
    }

    pub fn mean_depth(&self) -> Option<f64> {
        mean_depth(self.0.summary)
    }

    /// The genes, in upper case, whose answer can differ from that of a gene
    /// no table names.
    pub fn listed(&self) -> impl Iterator<Item = String> {
        SPANS
            .keys()
            .cloned()
            .chain(CATALOGUE.hard.iter().map(|gene| gene.to_ascii_uppercase()))
            .chain(self.0.unread.keys().map(|gene| gene.to_ascii_uppercase()))
    }

    pub fn assess(&self, gene: &str) -> GeneAssessment {
        assess(&self.0, gene)
    }
}

fn assess(screen: &Screen<'_>, gene: &str) -> GeneAssessment {
    // MCP accepts uppercase query symbols. Preserve the catalogue spelling
    // in coverage rows and use it to retrieve the saved step 16b evidence.
    let gene = screen
        .unread
        .keys()
        .map(String::as_str)
        .chain(CATALOGUE.hard.iter().chain(&CATALOGUE.panel).copied())
        .find(|name| name.eq_ignore_ascii_case(gene))
        .unwrap_or(gene);
    if let Some(c) = screen.call
        && ["not_on_reference", "no_y_chromosome"]
            .iter()
            .flat_map(|key| list(c, &[key]))
            .any(|v| matches!(v, Value::Str(name) if name.eq_ignore_ascii_case(gene)))
    {
        return NotAssessed(GapReason::NotRead);
    }
    match GeneAssessment::screen(screen, gene) {
        // Neither called chromosomes nor intervals were saved: nothing shows
        // that the screen reached this gene.
        GeneAssessment::Assessed(_)
            if screen.scope.autosomes.is_none() && !screen.scope.intervals =>
        {
            Partial(GapReason::UnknownScope)
        }
        GeneAssessment::Assessed(witness) if witness.basis() == Basis::MeanDepth => {
            Partial(GapReason::NotMeasured)
        }
        result => result,
    }
}

/// A coding exon step 16b could not read, and its share at the depth a gene
/// needs.
pub struct UnreadExon {
    pub exon: String,
    pub share: f64,
}

/// The least callable coding exon of a gene that [`gene_assessment`] says was
/// not read. Ask only after that: this names what the run holds, whatever the
/// reader's settings are.
pub fn unread_exon(summary: &Value, gene: &str) -> Option<UnreadExon> {
    GeneScreen::new(summary).unread_exon(gene)
}

/// The summary lists only the unread ones of the hard-to-read genes. Such a
/// gene absent from those lists counts as measured only if the saved
/// catalogue matches. Older summaries carry just the count, excluding genes
/// on an absent Y chromosome.
fn measured_this_catalogue(call: &Value) -> bool {
    let no_y = list(call, &["no_y_chromosome"]).len();
    int(get(call, &["catalog_genes"]))
        .and_then(|n| usize::try_from(n).ok())
        .and_then(|n| n.checked_add(no_y))
        == Some(CATALOGUE.hard.len())
        && get(call, &["catalog_id"])
            .is_none_or(|v| matches!(v, Value::Str(saved) if *saved == CATALOGUE.hard_id))
}

/// One coverage row.
fn cov(
    id: &str,
    panel: &str,
    state: GeneAssessment,
    reason: Option<&str>,
    fraction: Option<f64>,
    note: Option<String>,
) -> Value {
    let mut o = obj([
        ("scope", s("gene")),
        ("id", s(id)),
        ("panel", s(panel)),
        ("state", s(state.word())),
    ]);
    if let Some(r) = reason {
        put(&mut o, "reason", s(r));
    }
    if let Some(f) = fraction {
        put(&mut o, "fraction_callable", Value::Float(f));
    }
    if let Some(n) = note {
        put(&mut o, "note", s(&clean_text(&n)));
    }
    o
}

fn unread_exon_note(e: &Value, min_share: f64, limit: usize) -> Option<String> {
    let exon = text(e, &["worst_exon", "exon"])?;
    let share = number(get(e, &["worst_exon", "share"]))?;
    let percent = format_percent(share, min_share);
    let suffix = format!(" was not read ({percent}% callable)");
    let max_name = limit.saturating_sub("Exon ".len() + suffix.chars().count());
    let name: String = exon.chars().take(max_name).collect();
    Some(format!("Exon {name}{suffix}"))
}

/// GBA1 and STRC: Parascopy (step 35) counts each together with its near copy,
/// and no fact or limit of this file holds that count. That the caller ran is
/// then no evidence about the gene here.
fn caller_result_left_out(e: &Value) -> bool {
    text(e, &["owner"]) == Some("parascopy") && matches!(text(e, &["gene"]), Some("GBA1" | "STRC"))
}

/// What an owned gene's own caller left for this run, and what it found or
/// why it found nothing, when the summary holds it. The section's word wins
/// over a saved `ran`: a summary of an older version writes that for a table
/// with no result for the gene too.
fn caller_result(summary: &Value, e: &Value) -> (OwnerStatus, Option<String>) {
    let status = OwnerStatus::from_row(e);
    let gene = text(e, &["gene"]).unwrap_or_default();
    // The other caller's count stands whatever step 35 left.
    let beside = || paraphase_counted(summary, gene).then(|| PARAPHASE_COUNTED.to_owned());
    if !matches!(status, OwnerStatus::Ran | OwnerStatus::NoCall) {
        return (status, beside());
    }
    let owner = text(e, &["owner"]).unwrap_or_default();
    let step35 = section(summary, "parascopy");
    let found = match owner {
        "pypgx" => section(summary, "pypgx").map(|p| pypgx_result(p, gene, status).map(Some)),
        "cn_loci:LPA_KIV2" => section(summary, "lpa").map(|l| kiv2_result(l).map(Some)),
        "parascopy" => match step35.map(|p| parascopy_result(p, gene)) {
            Some(Err(Unreadable)) => return (OwnerStatus::Unknown, beside()),
            found => found.and_then(Result::ok),
        },
        "cn_loci:HBA" => step35.and_then(|p| get(p, &["hba"])).map(count_result),
        "cn_loci:CYP21A2" => step35.and_then(|p| get(p, &["cyp21a2"])).map(count_result),
        "cn_loci:HP" | "cn_loci:CCL3L1" | "cn_loci:LCE3BC" => step35
            .and_then(|p| {
                let locus = owner.trim_start_matches("cn_loci:");
                list(p, &["dosage"])
                    .iter()
                    .find(|r| text(r, &["locus"]) == Some(locus))
            })
            .map(count_result),
        "cn_loci:RHD" => section(summary, "bloodtype").map(rhd_result),
        "hla" => section(summary, "hla").map(|h| hla_result(h, gene)),
        _ => None,
    };
    match found {
        None if status == OwnerStatus::NoCall => (status, beside()),
        None => (status, None),
        Some(Ok(found)) => (status, found),
        // The other caller's count is a finding or a limit of its own in this
        // file: the note must not read as if nothing counted the gene.
        Some(Err(why)) if paraphase_counted(summary, gene) => (
            OwnerStatus::NoCall,
            Some(format!("{why}; {PARAPHASE_COUNTED}")),
        ),
        Some(Err(why)) => (OwnerStatus::NoCall, Some(why)),
    }
}

const PARAPHASE_COUNTED: &str = "Paraphase (step 35b) has a count of its own";

/// A table of step 35 that is there but holds no readable count.
struct Unreadable;

/// A caller's result: `Ok` with what the note adds, `Err` with why there is
/// none.
type Found = Result<Option<String>, String>;

/// Parascopy's copy number at a gene's locus: SMN1 and SMN2 each by its own
/// count at exon 7, every other gene by the count over its locus. An error
/// for a table that cannot be read.
fn parascopy_result(p: &Value, gene: &str) -> Result<Found, Unreadable> {
    let smn = match gene {
        "SMN1" => Some("smn1"),
        "SMN2" => Some("smn2"),
        _ => None,
    };
    if let Some(key) = smn {
        if int(get(p, &[key, "cn"])).is_some() {
            return Ok(Ok(None));
        }
        let filter = text(p, &["agcn_filter"]).unwrap_or_default();
        return Ok(Err(match filter.strip_prefix("not assessed: ") {
            Some(why) => why.to_owned(),
            None => format!(
                "no copy number of its own at exon 7: {}",
                text(p, &[key, "text"]).unwrap_or("not resolved")
            ),
        }));
    }
    let Some(locus) = list(p, &["loci"]).iter().find(|l| {
        text(l, &["genes"]).is_some_and(|genes| genes.split(',').any(|g| g.trim() == gene))
    }) else {
        return Ok(Err("its table holds no result for this gene".to_owned()));
    };
    Ok(match text(locus, &["status"]) {
        Some("called") => Ok((get(locus, &["partly_called"]) == Some(&Value::Bool(true)))
            .then(|| "only a part of the gene's regions was called".to_owned())),
        Some("unreadable") => return Err(Unreadable),
        Some("not assessed") => Err(without_status(text(locus, &["text"]).unwrap_or_default())),
        _ => {
            Err("no region with a whole copy number, filter PASS and quality 20 or more".to_owned())
        }
    })
}

/// A message without the status word it opens with, which the note has said.
fn without_status(message: &str) -> String {
    message
        .strip_prefix("not assessed: ")
        .unwrap_or(message)
        .to_owned()
}

/// A count of step 35's depth engine: the HBA and CYP21A2 tables and one row
/// of the gene-dosage table.
fn count_result(t: &Value) -> Found {
    if text(t, &["status"]) == Some("called") {
        return Ok(None);
    }
    let said = |key: &str| text(t, &[key]).filter(|v| !matches!(*v, "" | "."));
    Err(match (said("message"), said("reason")) {
        (Some(message), _) => without_status(message),
        (None, Some(reason)) => reason.replace('_', " "),
        (None, None) => "not assessed".to_owned(),
    })
}

/// Step 41's RhD type.
fn rhd_result(blood: &Value) -> Found {
    let row = list(blood, &["systems"])
        .iter()
        .find(|r| text(r, &["system"]) == Some("RhD"));
    let Some(row) = row else {
        return Err("its table holds no RhD type".to_owned());
    };
    match text(row, &["phenotype"]).unwrap_or(".") {
        word @ ("." | "not determined" | "not assessed") => Err(format!(
            "RhD {}{}",
            if word == "." { "not determined" } else { word },
            text(row, &["note"]).map_or_else(String::new, |n| format!(" ({n})"))
        )),
        _ => Ok(None),
    }
}

/// T1K's typing of an HLA gene. Many people do not carry HLA-DRB3 or
/// HLA-DRB4, and the table cannot tell that from too few reads.
fn hla_result(hla: &Value, gene: &str) -> Found {
    const ABSENT: &str = "the gene may be absent in this person, which is common";
    let locus = list(hla, &["loci"]).iter().find(|l| {
        let name = |g: &str| g.trim_start_matches("HLA-").to_owned();
        text(l, &["gene"]).map(name) == Some(name(gene))
    });
    let typed = |q: &Value| matches!(q, Value::Str(q) if t1k_quality(q) > 0.0);
    match locus.map(|l| (list(l, &["alleles"]), list(l, &["quality"]))) {
        Some((_, quality)) if quality.iter().any(typed) => Ok(None),
        Some((alleles, _)) if !alleles.is_empty() => {
            Err(format!("T1K has only candidates of quality 0; {ABSENT}"))
        }
        _ => Err(format!("T1K typed no allele; {ABSENT}")),
    }
}

/// pypgx's result for a gene: its copy-number call, or why there is none.
fn pypgx_result(pypgx: &Value, gene: &str, status: OwnerStatus) -> Result<String, String> {
    let no_call = status == OwnerStatus::NoCall;
    if list(pypgx, &["not_callable"])
        .iter()
        .any(|g| matches!(g, Value::Str(g) if g == gene))
    {
        return Err("it cannot call this gene on this reference".to_owned());
    }
    match text(pypgx, &["cnv_call", gene]) {
        Some(call) => match call.strip_prefix("not called: ") {
            None if no_call => Err(format!("copy-number call {call}, no two star alleles")),
            None => Ok(format!("copy-number call {call}")),
            Some("pypgx gave no copy-number call") if no_call => {
                Err("neither a copy number nor two star alleles".to_owned())
            }
            Some("pypgx gave no copy-number call") => Ok("no copy-number call".to_owned()),
            Some(why) => Err(why.to_owned()),
        },
        None if no_call => Err("its table holds no result for this gene".to_owned()),
        None => Ok("the summary holds no copy-number call".to_owned()),
    }
}

/// Step 46's KIV-2 count, or why there is none.
fn kiv2_result(lpa: &Value) -> Result<String, String> {
    match text(lpa, &["status"]) {
        Some("estimated") => Ok("KIV-2 repeats counted".to_owned()),
        _ => Err(format!(
            "no KIV-2 count ({})",
            super::apoe_lpa::no_count_reason(lpa).unwrap_or("not assessed")
        )),
    }
}

/// What a pypgx result that no fact of this file holds leaves out. For
/// CYP2D6, step 36 says why it accepted none.
fn pypgx_left_out(summary: &Value, facts: &[Value], gene: &str) -> Option<String> {
    if facts
        .iter()
        .any(|f| text(f, &["category"]) == Some("pgx") && text(f, &["gene"]) == Some(gene))
    {
        return None;
    }
    if gene == "CYP2D6"
        && let Some(row) = get(summary, &["cyp2d6", "consensus"])
        && matches!(get(row, &["passed_to_pharmcat"]), Some(Value::Bool(false)))
        && let Some(why) = text(row, &["reason"])
    {
        return Some(format!("step 36 passed on no CYP2D6 result ({why})"));
    }
    Some("star alleles it called are not part of this file: see step 32's table".to_owned())
}

fn dedicated_caller_note(summary: &Value, facts: &[Value], e: &Value) -> Option<String> {
    let owner = text(e, &["owner"])?;
    let caller = match text(e, &["owner_step"]) {
        Some(step) => format!("{owner}, step {step}"),
        None => owner.to_owned(),
    };
    let (status, found) = caller_result(summary, e);
    let (prefix, suffix) = match status {
        OwnerStatus::Ran if caller_result_left_out(e) => (
            "the dedicated caller (",
            ") ran, but its result is not part of this file: see the HTML report",
        ),
        OwnerStatus::Ran => ("the dedicated caller (", ") ran"),
        OwnerStatus::NotRun => ("the dedicated caller (", ") did not run"),
        OwnerStatus::NoCall => ("the dedicated caller (", ") gave no call for this gene"),
        OwnerStatus::Earlier if caller_result_left_out(e) => (
            "the dedicated caller (",
            ") has a result from an earlier run, which is not part of this file: see the HTML report",
        ),
        OwnerStatus::Earlier => (
            "the dedicated caller (",
            ") has a result from an earlier run",
        ),
        OwnerStatus::Unknown => ("run status of the dedicated caller (", ") is unknown"),
    };
    let left_out = (status == OwnerStatus::Ran && owner == "pypgx" && found.is_some())
        .then(|| pypgx_left_out(summary, facts, text(e, &["gene"]).unwrap_or_default()))
        .flatten();
    let found: String = [found, left_out]
        .into_iter()
        .flatten()
        .collect::<Vec<_>>()
        .join("; ");
    // Bound a saved caller label and result so the status and an exon fit.
    let found: String = found.chars().take(MAX_TEXT / 4).collect();
    let found = if found.is_empty() {
        found
    } else if suffix.contains(": ") {
        format!("; {found}")
    } else {
        format!(": {found}")
    };
    let max_caller = MAX_TEXT / 2 - prefix.len() - suffix.len() - found.chars().count();
    let caller: String = caller.chars().take(max_caller).collect();
    Some(format!("{prefix}{caller}{suffix}{found}"))
}

/// True when a callability entry's reasons name a near-identical copy
/// elsewhere in the genome (the coverage map's `paralog`).
fn paralog_reasons(e: &Value) -> bool {
    list(e, &["reasons"]).iter().any(|r| {
        matches!(r, Value::Str(t) if matches!(t.as_str(), "segdup" | "segdup_exon" | "collapsed" | "false_duplication"))
    })
}

/// The genes the coverage map marks `paralog`: step 16b could not read them
/// and their callability entry names a near-identical copy.
pub(super) fn paralog_genes(summary: &Value) -> std::collections::HashSet<String> {
    let Some(c) = section(summary, "callability") else {
        return std::collections::HashSet::new();
    };
    list(c, &["not_read"])
        .iter()
        .chain(list(c, &["not_read_owned"]))
        .filter(|e| number(get(e, &["share"])).is_some() && paralog_reasons(e))
        .filter_map(|e| text(e, &["gene"]).map(str::to_owned))
        .collect()
}

/// The callability catalogue's verdict on a gene short reads did not read.
/// `on_exons`: an exome, whose genes step 16b judged on their coding exons.
fn callability_row(
    id: &str,
    panel: &str,
    e: &Value,
    status: OwnerStatus,
    min_share: f64,
    on_exons: bool,
) -> Value {
    let share = number(get(e, &["share"]));
    let reasons: Vec<&str> = list(e, &["reasons"])
        .iter()
        .filter_map(|r| match r {
            // Why the gene is measured, not why it was hard to read.
            Value::Str(t) if t != CLINICAL_PANEL => Some(t.as_str()),
            _ => None,
        })
        .collect();
    let left_out = caller_result_left_out(e);
    let current_owner_run =
        !left_out && text(e, &["owner"]).is_some() && status == OwnerStatus::Ran;
    let state = if share.is_some_and(has_callable_bases) || current_owner_run {
        Partial(GapReason::NotRead)
    } else {
        NotAssessed(GapReason::NotRead)
    };
    let Some(share) = share else {
        let note = if text(e, &["status"]) == Some("not assessed on an exome") {
            "not assessed on an exome: step 16b's exon table has no coding exon of this gene"
        } else {
            "not on the reference this run used"
        };
        return cov(id, panel, state, Some("other"), None, Some(note.to_owned()));
    };
    let exons_unknown = text(e, &["status"]) == Some("coding exons not measured");
    // A summary of an older version has no reasons for these two genes.
    let reason = if paralog_reasons(e) || (left_out && reasons.is_empty()) {
        "paralog"
    } else if reasons.contains(&"ALT-only") || exons_unknown {
        "other"
    } else {
        "low_depth"
    };
    let percent = format_percent(share, min_share);
    let part = if on_exons {
        "the gene's coding exons"
    } else {
        "the gene"
    };
    let mut note =
        format!("{percent}% of {part} had 10 or more reads of mapping quality 20 or more");
    if !reasons.is_empty() {
        note.push_str(&format!(" ({})", reasons.join(", ")));
    }
    if exons_unknown {
        note.push_str("; its coding exons were not measured");
    }
    cov(id, panel, state, Some(reason), Some(share), Some(note))
}

/// The limit of an exome's ClinVar screen (og-summary marks it), as a note
/// for its facts and coverage. An array's screen has its own note per gene.
pub(super) fn clinvar_scope_note(summary: &Value) -> Option<String> {
    let mark = text(summary, &["sections", "clinvar", "partial"])?;
    (mark == og_summary::collect::post::EXOME_MARK).then(|| {
        format!(
            "the ClinVar screen covered only part of the genome ({mark}): a variant outside it was not screened"
        )
    })
}

/// The note on a gene no step 16b row stands for. Its middle clause is
/// og-render's COVERAGE_NOTE word for word (a test ties them).
const MEAN_DEPTH_ONLY: &str = "assessed on mean depth only: gene callability (step 16b) \
    checks only a catalog of hard-to-read genes (assets/callability_genes.tsv); other genes are \
    not checked one by one, so this gene was not necessarily read well";

/// The same note for a run whose step 16b measured the clinical panel too.
const MEAN_DEPTH_ONLY_PANEL: &str = "assessed on mean depth only: gene callability (step 16b) \
    checks only the hard-to-read, ACMG SF and CPIC genes of assets/callability_genes.tsv; other \
    genes are not checked one by one, so this gene was not necessarily read well";

/// Adds to a row's note.
fn add_note(row: &mut Value, note: &str) {
    let n = match text(row, &["note"]) {
        Some(old) => format!("{old}; {note}"),
        None => note.to_owned(),
    };
    put(row, "note", s(&clean_text(&n)));
}

/// What the run could not say of the structural variants of the ACMG SF and
/// carrier genes: such a gene is partial, never "assessed, no finding". A
/// gene nothing else read stays `not_assessed`, unless a call was made there.
fn structural_coverage(ctx: &Ctx<'_>, hide: bool, rows: &mut [Value]) {
    let mut listed: HashSet<&str> = ctx.panels.acmg.iter().map(|(g, _)| g.as_str()).collect();
    listed.extend(ctx.panels.carrier.iter().map(|c| c.span.gene.as_str()));
    // With secondary findings off, such a gene's row is for its PGx call only.
    listed.retain(|g| !(hide && secondary_findings::hides(g)));
    let mut noted: HashMap<&str, Vec<(&str, bool)>> = HashMap::new();
    for (gene, note, called) in &ctx.sv.notes {
        noted.entry(gene).or_default().push((note, *called));
    }
    let found: HashSet<&str> = ctx
        .structural
        .iter()
        .filter_map(|f| text(f, &["gene"]))
        .collect();
    for row in rows {
        let Some(gene) = text(row, &["id"]).map(str::to_owned) else {
            continue;
        };
        if !listed.contains(gene.as_str()) {
            continue;
        }
        let gene = gene.as_str();
        // Said in the row too: an OwnHealth older than the list skips it.
        if found.contains(gene) {
            if text(row, &["state"]) == Some("not_assessed") {
                put(row, "state", s("partial"));
            }
            add_note(
                row,
                "a deletion or copy loss was found in this gene: see structural_facts, or the HTML report",
            );
        }
        for (note, called) in noted.get(gene).into_iter().flatten() {
            if *called || text(row, &["state"]) != Some("not_assessed") {
                put(row, "state", s("partial"));
                put(row, "reason", s("sv_not_callable"));
            }
            add_note(row, note);
        }
        for (_, note) in ctx.sv.limits.iter().filter(|(g, _)| g == gene) {
            add_note(row, note);
        }
        if let Some(why) = &ctx.sv.unread
            && !ctx.sv.counted.contains(gene)
        {
            match text(row, &["state"]) {
                Some("assessed") => {
                    put(row, "state", s("partial"));
                    put(row, "reason", s("sv_not_callable"));
                    add_note(row, why);
                }
                // It has a reason of its own, which stays.
                Some("partial") => add_note(row, why),
                _ => {}
            }
        }
    }
}

/// Every gene of the fixed panels once (ACMG SF, then CPIC, then carrier),
/// then every catalogue gene the run could not read.
pub(super) fn coverage(ctx: &Ctx<'_>, summary: &Value) -> (Vec<Value>, usize) {
    let evidence = Screen::new(summary);
    let call = evidence.call;
    let mean_depth_only = if evidence.panel_read.is_some() {
        MEAN_DEPTH_ONLY_PANEL
    } else {
        MEAN_DEPTH_ONLY
    };
    let unread = &evidence.unread;
    let min_share = call
        .and_then(|c| number(get(c, &["min_share"])))
        .unwrap_or(CALLABLE_SHARE);
    let on_exons = call.is_some_and(|c| matches!(get(c, &["on_exons"]), Some(Value::Bool(true))));
    let cpic = section(summary, "cpic");
    let old_report = old_report(summary);
    let hla = section(summary, "hla");
    let depth = mean_depth(summary);
    let scope_note = clinvar_scope_note(summary);
    // Between that floor and og-summary's LOW_DEPTH_WARN a gene keeps its
    // state (the floor is unchanged), but small-variant calls there are less
    // accurate, so each such row carries the reports' caveat.
    let shallow = depth
        .and_then(|d| og_summary::qc::low_depth(Some(d)))
        .map(|d| {
            let on_target = section(summary, "coverage")
                .is_some_and(|c| matches!(get(c, &["on_target"]), Some(Value::Bool(true))));
            format!(
                "assessed at a mean {}depth of {}x, under {}x, where small-variant calls (SNVs and small indels) are less accurate, so a negative result in this gene is weaker",
                if on_target { "on-target " } else { "" },
                og_summary::qc::depth_text(d),
                pycompat::fmt::general(og_summary::qc::LOW_DEPTH_WARN, 6)
            )
        });
    let mut rows = Vec::new();
    let mut seen: HashSet<String> = HashSet::new();
    let read_row = |gene: &str, panel: &str, e: &Value| {
        // A count of Paraphase stands for the gene as its own caller's does.
        let status = if paraphase_counted(summary, gene) {
            OwnerStatus::Ran
        } else {
            caller_result(summary, e).0
        };
        callability_row(gene, panel, e, status, min_share, on_exons)
    };
    let mut outside = 0;
    let mut screen = |gene: &str, panel: &str| -> Value {
        use GapReason::*;
        let verdict = GeneAssessment::screen(&evidence, gene);
        let mut row = match verdict {
            NotAssessed(Unreadable(key)) => {
                let (reason, note) = missing(summary, key, "");
                cov(gene, panel, verdict, Some(reason), None, Some(note))
            }
            NotAssessed(OutsideScope) => {
                outside += 1;
                let note = "outside_scope: the gene is outside the called chromosomes or intervals of the ClinVar screen";
                cov(gene, panel, verdict, Some("other"), None, Some(note.into()))
            }
            NotAssessed(NotRead) => read_row(gene, panel, evidence.unread[gene]),
            NotAssessed(_) => {
                let (reason, note) = if section(summary, "clinvar").is_none() {
                    missing(
                        summary,
                        "clinvar",
                        "the ClinVar screen (step 06) did not run",
                    )
                } else {
                    evidence.unproven.clone().expect("unproven screen")
                };
                cov(gene, panel, verdict, Some(reason), None, Some(note))
            }
            Partial(Array) => {
                let note = "the sample VCF is a genotyping array's calls: only the array's preselected sites in this gene were typed";
                cov(
                    gene,
                    panel,
                    verdict,
                    Some("not_on_array"),
                    None,
                    Some(note.into()),
                )
            }
            Partial(PartialScope) => {
                let note = "only part of the gene overlaps the run's called intervals";
                cov(gene, panel, verdict, Some("other"), None, Some(note.into()))
            }
            Partial(UnknownScope) => {
                let note = "the run's scope could not be verified for this gene";
                cov(gene, panel, verdict, Some("other"), None, Some(note.into()))
            }
            Partial(NotMeasured) => cov(
                gene,
                panel,
                verdict,
                Some("other"),
                None,
                Some(NO_RESULT.into()),
            ),
            Partial(Exome) | GeneAssessment::Assessed(_) => {
                let limit = if evidence.basis(gene) == Basis::Measured {
                    shallow.clone()
                } else {
                    Some(match &shallow {
                        Some(shallow) => format!("{mean_depth_only}; {shallow}"),
                        None => mean_depth_only.to_owned(),
                    })
                };
                let reason = matches!(verdict, Partial(Exome)).then_some("assay_cannot_detect");
                cov(gene, panel, verdict, reason, None, limit)
            }
            GeneAssessment::Closed | Partial(_) => unreachable!("not a screen result"),
        };
        if section(summary, "clinvar").is_some()
            && let Some(note) = &scope_note
        {
            add_note(&mut row, note);
        }
        row
    };
    // The PGx side of a CPIC gene: HLA typing, PharmCAT's call, or step
    // 36's agreed or probable CYP2D6 call.
    let pgx_row = |gene: &str| -> Value {
        if gene.starts_with("HLA-") {
            let typed = hla.and_then(|h| {
                list(h, &["loci"])
                    .iter()
                    .find(|l| text(l, &["gene"]) == Some(gene) && !list(l, &["alleles"]).is_empty())
            });
            if let Some(locus) = typed {
                cov(
                    gene,
                    "cpic",
                    GeneAssessment::dedicated(gene, locus),
                    None,
                    None,
                    None,
                )
            } else {
                let (reason, note) = missing(
                    summary,
                    "hla",
                    "HLA typing (step 08) did not type this gene",
                );
                cov(
                    gene,
                    "cpic",
                    NotAssessed(GapReason::Other),
                    Some(reason),
                    None,
                    Some(note),
                )
            }
        } else if let Some(why) = old_report {
            cov(
                gene,
                "cpic",
                NotAssessed(GapReason::Other),
                Some("other"),
                None,
                Some(why.to_owned()),
            )
        } else if let Some(c) = cpic {
            let r = list(c, &["genes"])
                .iter()
                .find(|r| text(r, &["gene"]) == Some(gene));
            // A call PharmCAT's table does not hold (CYP2D6 from step 36):
            // the agreed call of two read-level callers, or a probable one.
            let own = ctx.facts.iter().find(|f| {
                text(f, &["category"]) == Some("pgx") && text(f, &["gene"]) == Some(gene)
            });
            let agreed = own.is_some_and(|f| {
                list(f, &["evidence", "tools"])
                    .iter()
                    .any(|t| matches!(t, Value::Str(x) if x == "Cyrius"))
            });
            match r.and_then(|r| text(r, &["status"])) {
                None => cov(
                    gene,
                    "cpic",
                    NotAssessed(GapReason::Other),
                    Some("not_run"),
                    None,
                    Some("PharmCAT does not call this gene".to_owned()),
                ),
                Some("not called") if agreed => cov(
                    gene,
                    "cpic",
                    GeneAssessment::dedicated(gene, own.expect("agreed PGx call")),
                    None,
                    None,
                    None,
                ),
                Some("not called") if own.is_some() => cov(
                    gene,
                    "cpic",
                    Partial(GapReason::Other),
                    Some("other"),
                    None,
                    Some("a probable call from one caller; PharmCAT made none".to_owned()),
                ),
                Some("not called") => cov(
                    gene,
                    "cpic",
                    NotAssessed(GapReason::Other),
                    Some("required_positions_missing"),
                    None,
                    Some("PharmCAT made no call".to_owned()),
                ),
                Some(_) => cov(
                    gene,
                    "cpic",
                    GeneAssessment::dedicated(gene, r.expect("PGx status")),
                    None,
                    None,
                    None,
                ),
            }
        } else {
            let (reason, note) = missing(summary, "cpic", "the PGx steps (07, 27) did not run");
            cov(
                gene,
                "cpic",
                NotAssessed(GapReason::Other),
                Some(reason),
                None,
                Some(note),
            )
        }
    };
    let hide = secondary_findings::filtered(summary);
    for (gene, _) in &ctx.panels.acmg {
        if hide && secondary_findings::hides(gene) {
            // Only CPIC can report coverage for an opted-out gene.
            if !ctx.panels.cpic.contains(gene) {
                seen.insert(gene.clone());
            }
        } else if seen.insert(gene.clone()) {
            let mut row = screen(gene, if hide { "other" } else { ACMG_SF });
            // A gene on both lists (RYR1, CACNA1S) has one row: the ClinVar
            // screen alone does not make it assessed when its PGx call is
            // missing. On an exome the screen's own limit stays in the note.
            let limited = text(&row, &["reason"]) == Some("assay_cannot_detect");
            if ctx.panels.cpic.contains(gene)
                && (limited || text(&row, &["state"]) == Some("assessed"))
            {
                let pgx = pgx_row(gene);
                if text(&pgx, &["state"]) != Some("assessed") {
                    let why = text(&pgx, &["note"]).unwrap_or("not assessed");
                    let screened = match text(&row, &["note"]) {
                        Some(note) if limited => note.to_owned(),
                        Some(note) => format!("the ClinVar screen read this gene, {note}"),
                        None => "the ClinVar screen read this gene".to_owned(),
                    };
                    put(&mut row, "state", s("partial"));
                    put(&mut row, "reason", s("other"));
                    put(
                        &mut row,
                        "note",
                        s(&clean_text(&format!("{screened}; for its PGx call, {why}"))),
                    );
                }
            }
            rows.push(row);
        }
    }
    for gene in &ctx.panels.cpic {
        if !seen.insert(gene.clone()) {
            continue;
        }
        let row = pgx_row(gene);
        // A call stands on the sites that define it. The rest of a carrier
        // gene is the ClinVar screen's, and a gene step 16b could not read
        // keeps that verdict: neither reads "assessed" on the call alone.
        let rest = if gene.starts_with("HLA-") || (hide && secondary_findings::hides(gene)) {
            None
        } else if ctx.panels.carrier_gene(gene).is_some() {
            Some(screen(gene, "carrier"))
        } else {
            match (unread.get(gene), evidence.unproven_rest(gene)) {
                (Some(e), _) => Some(read_row(gene, "cpic", e)),
                (None, Some((reason, note))) => Some(cov(
                    gene,
                    "cpic",
                    Partial(GapReason::NotMeasured),
                    Some(reason),
                    None,
                    Some(note),
                )),
                (None, None) => None,
            }
        };
        let mut row = row;
        // A rest assessed on the mean depth alone says so in the note only.
        let (read, rest) = match rest {
            Some(r) if text(&r, &["state"]) == Some("assessed") => (Some(r), None),
            r => (None, r),
        };
        if let Some(limit) = read.as_ref().and_then(|r| text(r, &["note"]))
            && matches!(text(&row, &["state"]), Some("assessed" | "partial"))
        {
            let call = text(&row, &["note"])
                .unwrap_or("the PGx call stands on the sites that define it")
                .to_owned();
            let note = format!("{call}; the rest of the gene is {limit}");
            put(&mut row, "note", s(&clean_text(&note)));
        }
        if let Some(rest) = rest
            && let Some(why) = text(&rest, &["note"])
        {
            // An assessed call takes the rest's reason and callable share
            // (step 16b's paralog and 41%, say); a row already partial for
            // its own reason keeps "other", as it has two.
            let (note, from) = match (text(&row, &["state"]), text(&row, &["note"])) {
                (Some("assessed"), _) => (
                    Some(format!(
                        "the PGx call stands on the sites that define it; for the rest of the gene, {why}"
                    )),
                    Some(&rest),
                ),
                (Some("partial"), Some(old)) => (
                    Some(format!("{old}; for the rest of the gene, {why}")),
                    None,
                ),
                _ => (None, None),
            };
            if let Some(note) = note {
                put(&mut row, "state", s("partial"));
                put(
                    &mut row,
                    "reason",
                    s(from.and_then(|r| text(r, &["reason"])).unwrap_or("other")),
                );
                if let Some(f) = from.and_then(|r| get(r, &["fraction_callable"])) {
                    put(&mut row, "fraction_callable", f.clone());
                }
                put(&mut row, "note", s(&clean_text(&note)));
            }
        }
        rows.push(row);
    }
    for c in &ctx.panels.carrier {
        if seen.insert(c.span.gene.clone()) {
            rows.push(screen(&c.span.gene, "carrier"));
        }
    }
    if call.is_none() {
        let (reason, note) = if let Some((reason, why)) = evidence.unusable {
            (
                reason,
                format!("{why}, so hard genes the run could not read are not listed"),
            )
        } else {
            missing(
                summary,
                "callability",
                "gene callability (step 16b) did not run, so hard genes the run could not read are not listed",
            )
        };
        rows.push(obj([
            ("scope", s("panel")),
            ("id", s("callability")),
            ("panel", s("callability")),
            ("state", s("not_assessed")),
            ("reason", s(reason)),
            ("note", s(&note)),
        ]));
    }
    for (gene, e) in unread {
        if seen.insert(gene.clone()) {
            rows.push(read_row(gene, "callability", e));
        }
    }
    // Each gene that PharmCAT's old report calls says why its call is not here,
    // also one that no panel names or whose row has a reason of its own.
    for gene in old_report
        .and(cpic)
        .map_or(&[][..], |c| list(c, &["genes"]))
        .iter()
        .filter(|r| text(r, &["status"]) != Some("not called"))
        .filter_map(|r| text(r, &["gene"]))
        .filter(|g| !g.starts_with("HLA-") && gene_ok(g))
    {
        let why = old_report.unwrap_or_default();
        match rows.iter_mut().find(|r| text(r, &["id"]) == Some(gene)) {
            Some(r) => match text(r, &["note"]).map(str::to_owned) {
                Some(note) if note.contains(why) => {}
                note => {
                    let note = note.map_or_else(String::new, |n| format!("{n}; "));
                    put(r, "note", s(&clean_text(&format!("{note}{why}"))));
                }
            },
            None => {
                seen.insert(gene.to_owned());
                rows.push(cov(
                    gene,
                    "other",
                    NotAssessed(GapReason::Other),
                    Some("other"),
                    None,
                    Some(why.to_owned()),
                ));
            }
        }
    }
    // A gene with a PGx or HLA call that no panel names (CYP3A4 has DPWG
    // guidance only) gets a row; a low-confidence call is partial. A gene
    // with a call never reads "not assessed" beside it (the ClinVar screen
    // could not show CACNA1S was read, but PharmCAT called its sites), nor
    // "assessed" when PharmCAT could not call one allele.
    for f in &ctx.facts {
        let (Some(gene), Some(cat @ ("pgx" | "hla"))) =
            (text(f, &["gene"]), text(f, &["category"]))
        else {
            continue;
        };
        if seen.insert(gene.to_owned()) {
            // An HLA negative is low because it cannot clear a drug, not
            // because the gene went unread: T1K typed it.
            rows.push(match text(f, &["confidence", "level"]) {
                Some("low") if cat == "pgx" => cov(
                    gene,
                    "other",
                    Partial(GapReason::Other),
                    Some("other"),
                    None,
                    text(f, &["confidence", "basis"]).map(str::to_owned),
                ),
                _ => cov(
                    gene,
                    "other",
                    GeneAssessment::dedicated(gene, f),
                    None,
                    None,
                    None,
                ),
            });
        }
        let Some(r) = rows.iter_mut().find(|r| text(r, &["id"]) == Some(gene)) else {
            continue;
        };
        let old = text(r, &["note"]).map(str::to_owned);
        let note = match text(r, &["state"]) {
            Some("not_assessed") => {
                let what = if cat == "pgx" {
                    "PGx call"
                } else {
                    "HLA typing"
                };
                format!(
                    "the {what} stands on the sites that define it; for the rest of the gene, {}",
                    old.as_deref().unwrap_or("not assessed")
                )
            }
            Some("assessed")
                if text(f, &["value", "call_state"]) == Some("no_call")
                    && text(f, &["confidence", "level"]) != Some("unconfirmed") =>
            {
                let why = "PharmCAT could not call one allele";
                old.as_deref()
                    .map_or_else(|| why.to_owned(), |old| format!("{why}; {old}"))
            }
            _ => continue,
        };
        put(r, "state", s("partial"));
        put(r, "reason", s("other"));
        put(r, "note", s(&clean_text(&note)));
    }
    // A call the file leaves out makes its gene partial, never "assessed,
    // no finding"; a gene or locus no panel names gets a row of its own.
    for (id, note) in &ctx.left_out {
        let row = rows
            .iter_mut()
            .find(|r| text(r, &["id"]) == Some(id.as_str()));
        match row {
            Some(r) => {
                // A gene with a call the file left out is partial, never
                // "assessed" nor "not assessed": the call was made.
                if text(r, &["state"]) != Some("partial") {
                    put(r, "state", s("partial"));
                    put(r, "reason", s("other"));
                }
                let n = match text(r, &["note"]) {
                    Some(old) => format!("{old}; {note}"),
                    None => note.clone(),
                };
                put(r, "note", s(&clean_text(&n)));
            }
            None => {
                let mut r = cov(
                    id,
                    "other",
                    Partial(GapReason::Other),
                    Some("other"),
                    None,
                    Some(note.clone()),
                );
                if id.contains(':') {
                    put(&mut r, "scope", s("locus"));
                }
                rows.push(r);
            }
        }
    }
    structural_coverage(ctx, hide, &mut rows);
    // Keep the panel's state and reason. Add the independent coverage facts
    // after the row is built so every panel keeps the same evidence.
    for row in &mut rows {
        let Some(e) = text(row, &["id"]).and_then(|gene| unread.get(gene)) else {
            continue;
        };
        let caller = dedicated_caller_note(summary, &ctx.facts, e);
        let caller_len = caller.as_ref().map_or(0, |note| note.chars().count() + 2);
        let exon = unread_exon_note(e, min_share, MAX_TEXT - caller_len);
        let evidence = [caller, exon]
            .into_iter()
            .flatten()
            .collect::<Vec<_>>()
            .join(". ");
        if evidence.is_empty() {
            continue;
        }
        let room = MAX_TEXT.saturating_sub(evidence.chars().count() + 2);
        let prefix: String = text(row, &["note"])
            .unwrap_or_default()
            .chars()
            .take(room)
            .collect();
        let prefix = prefix.trim_end_matches(|c: char| c == '.' || c.is_whitespace());
        let note = if prefix.is_empty() {
            evidence
        } else {
            format!("{prefix}. {evidence}")
        };
        put(row, "note", s(&clean_text(&note)));
    }
    (rows, outside)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Step 35 left nothing for this run and Paraphase counted the gene: the
    /// note says both, and the step keeps its own status.
    #[test]
    fn a_count_of_paraphase_is_named_whatever_step_35_left() {
        let summary = |older: &str| {
            pycompat::json::loads(&format!(
                r#"{{"sections":{{"paralogs":{{"state":"ok",{older}"data":{{"genes":[
                    {{"gene":"SMN1","status":"called","copy_number":2}},
                    {{"gene":"HBA1","status":"called","copy_number":2}},
                    {{"gene":"HBA2","status":"called","copy_number":2}}
                ]}}}}}}}}"#
            ))
            .unwrap()
        };
        let note = |summary: &Value, gene: &str, owner: &str, status: &str| {
            let row = pycompat::json::loads(&format!(
                r#"{{"gene":"{gene}","owner":"{owner}","owner_step":"35","owner_status":"{status}"}}"#
            ))
            .unwrap();
            dedicated_caller_note(summary, &[], &row).unwrap()
        };
        let (now, old) = (
            summary(""),
            summary(r#""older_files":[{"file":"S_paraphase_copy_number.tsv"}],"#),
        );
        for (gene, owner) in [
            ("SMN1", "parascopy"),
            ("HBA1", "cn_loci:HBA"),
            ("HBA2", "cn_loci:HBA"),
        ] {
            for (status, says) in [
                ("not run", "did not run"),
                ("from an earlier run", "has a result from an earlier run"),
                ("?", "is unknown"),
            ] {
                let got = note(&now, gene, owner, status);
                assert!(got.contains(says), "{got}");
                assert!(got.ends_with(&format!(": {PARAPHASE_COUNTED}")), "{got}");
                // A count of an earlier run is no count of this one.
                let got = note(&old, gene, owner, status);
                assert!(got.ends_with(says), "{got}");
            }
        }
        let got = note(&now, "GBA1", "parascopy", "not run");
        assert!(!got.contains("Paraphase"), "{got}");
    }
}
