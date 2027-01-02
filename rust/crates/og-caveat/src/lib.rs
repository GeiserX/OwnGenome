//! Single-source caveat registry and shared pure caveat evaluation functions.
//!
//! Every surface derives its caveats from the same evidence fields through the
//! pure functions in this crate rather than storing a separate caveat ledger
//! or re-deciding caveat conditions per renderer.

pub mod conformance;

use pycompat::json::Value;
use std::collections::BTreeSet;
use std::sync::LazyLock;

/// Embedded caveat registry table (`assets/caveats.tsv`).
pub const REGISTRY_TSV: &str = include_str!("../../../../assets/caveats.tsv");

/// Embedded surface obligation table (`assets/caveat_surfaces.tsv`).
pub const SURFACES_TSV: &str = include_str!("../../../../assets/caveat_surfaces.tsv");

/// Canonical wording for a known lab-construct site (`clinvar.construct_site`).
pub const CONSTRUCT_CAVEAT: &str = "Lab constructs carry these alleles, but so do real carriers, and in a person's own genome a real carrier is much more likely. The mark means check the reads, not doubt the call.";

/// The wording of `clinvar.construct_site` for a hit that the read check
/// flagged: [`CONSTRUCT_CAVEAT`] says not to doubt the call, and here there is
/// a reason to.
pub const CONSTRUCT_FLAGGED_CAVEAT: &str = "This is a known lab-construct site and the read check flagged this hit, so its reads may come from cDNA or a lab construct, not from this genome. Check the reads before relying on the call.";

/// Canonical default note when the cDNA read check flags a hit without a custom note.
pub const CDNA_FLAG_DEFAULT: &str = "possible cDNA/transgene contamination: check the reads";

/// Canonical wording for an unphased combined allele (`clinvar.unphased_combined`).
pub const UNPHASED_COMBINED_NOTE: &str = "Put together from separate calls that are not phased, so its parts may sit on different copies of the gene.";

/// Canonical wording for the ClinVar population-frequency caveat (`clinvar.freq`).
pub const CLINVAR_FREQ_NOTE: &str = "Check every P/LP hit's population frequency. A hit above 1% in gnomAD argues against a high-penetrance dominant condition, but some recessive and founder alleles are that common (CFTR p.Phe508del, HFE p.Cys282Tyr): read the condition's inheritance and the ClinVar review before setting a hit aside. A hit whose frequency is unknown has not been checked. Some variants once reported as pathogenic were later found to be benign and common in groups that had been studied less; check the condition-specific record and the variant's frequency in the matching population.";

/// Canonical wording for the ClinVar small-variant scope caveat (`clinvar.small_variant_scope`).
pub const CLINVAR_SCOPE_NOTE: &str = "The screen reads only the small variants (single bases and short insertions or deletions) that ClinVar lists as pathogenic or likely pathogenic. No hit is not an all-clear: structural variants, repeat expansions, variants ClinVar does not list and genes that could not be read reliably are not screened. A hit needs clinical confirmation before any decision.";

/// Canonical wording for the CPSR section scope caveat (`cpsr.scope`).
pub const CPSR_NOTE: &str = "CPSR grades variants in cancer predisposition genes with ACMG rules. A pathogenic or likely pathogenic row is something to take to a clinical geneticist, not a diagnosis. No row does not rule out an inherited cancer risk: large deletions, genes outside its panel and family history are not part of this screen.";

/// Prefix and suffix written by step 06 / `og-clinvar` in `combined_allele`
/// for a combined record whose parts are not phased.
const COMBINED_OF: &str = "combined allele of ";
const UNPHASED_PARTS: &str = "; unphased, so the parts may sit on different haplotypes";

/// Scope at which a caveat applies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Scope {
    Run,
    Section,
    Finding,
    View,
}

impl Scope {
    pub fn parse(raw: &str) -> Option<Self> {
        match raw.trim() {
            "run" => Some(Self::Run),
            "section" => Some(Self::Section),
            "finding" => Some(Self::Finding),
            "view" => Some(Self::View),
            _ => None,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Run => "run",
            Self::Section => "section",
            Self::Finding => "finding",
            Self::View => "view",
        }
    }
}

/// Whether a caveat may be emitted at step stdout time or only at report time.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Emission {
    Stdout,
    ReportOnly,
}

impl Emission {
    pub fn parse(raw: &str) -> Option<Self> {
        match raw.trim() {
            "yes" => Some(Self::Stdout),
            "report-only" => Some(Self::ReportOnly),
            _ => None,
        }
    }
}

/// One parsed row of `assets/caveats.tsv`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RegistryEntry {
    pub id: String,
    pub scope: Scope,
    pub kinds: Vec<String>,
    pub evidence_fields: Vec<String>,
    pub context_keys: Vec<String>,
    pub owner: Option<String>,
    pub emission: Emission,
    pub text: String,
    /// The text for a hit that the read check flagged, when it is another one.
    pub text_flagged: Option<String>,
}

fn split_list(raw: &str) -> Vec<String> {
    let trimmed = raw.trim();
    if trimmed.is_empty() || trimmed == "." {
        Vec::new()
    } else {
        trimmed
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(str::to_owned)
            .collect()
    }
}

/// Parse a `caveats.tsv` table into validated entries.
pub fn parse_registry(tsv: &str) -> Result<Vec<RegistryEntry>, String> {
    let mut lines = tsv
        .lines()
        .enumerate()
        .filter(|(_, l)| !l.trim().is_empty() && !l.trim_start().starts_with('#'));
    let Some((_, header)) = lines.next() else {
        return Err("caveats.tsv is empty".to_owned());
    };
    let expected = [
        "id",
        "scope",
        "kinds",
        "evidence_fields",
        "context_keys",
        "owner",
        "stdout",
        "text",
        "text_flagged",
    ];
    let cols: Vec<&str> = header.split('\t').collect();
    if cols != expected {
        return Err(format!(
            "caveats.tsv header mismatch: got {cols:?}, want {expected:?}"
        ));
    }
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();
    for (idx, line) in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 9 {
            return Err(format!(
                "caveats.tsv line {}: expected 9 columns, got {}",
                idx + 1,
                fields.len()
            ));
        }
        let id = fields[0].trim();
        if id.is_empty() {
            return Err(format!("caveats.tsv line {}: empty id", idx + 1));
        }
        if !seen.insert(id.to_owned()) {
            return Err(format!("caveats.tsv line {}: duplicate id {id}", idx + 1));
        }
        let scope = Scope::parse(fields[1]).ok_or_else(|| {
            format!(
                "caveats.tsv line {}: invalid scope '{}'",
                idx + 1,
                fields[1]
            )
        })?;
        let kinds = split_list(fields[2]);
        if kinds.is_empty() {
            return Err(format!("caveats.tsv line {}: empty kinds", idx + 1));
        }
        let evidence_fields = split_list(fields[3]);
        let context_keys = split_list(fields[4]);
        let owner = match fields[5].trim() {
            "" | "." => None,
            s => Some(s.to_owned()),
        };
        let emission = Emission::parse(fields[6]).ok_or_else(|| {
            format!(
                "caveats.tsv line {}: invalid stdout column '{}'",
                idx + 1,
                fields[6]
            )
        })?;
        let text = fields[7].trim();
        if text.is_empty() {
            return Err(format!("caveats.tsv line {}: empty text", idx + 1));
        }
        let text_flagged = match fields[8].trim() {
            "" => return Err(format!("caveats.tsv line {}: empty text_flagged", idx + 1)),
            "." => None,
            s => Some(s.to_owned()),
        };
        out.push(RegistryEntry {
            id: id.to_owned(),
            scope,
            kinds,
            evidence_fields,
            context_keys,
            owner,
            emission,
            text: text.to_owned(),
            text_flagged,
        });
    }
    Ok(out)
}

static REGISTRY: LazyLock<Vec<RegistryEntry>> =
    LazyLock::new(|| parse_registry(REGISTRY_TSV).expect("embedded assets/caveats.tsv is valid"));

/// Every entry in the bundled caveat registry.
pub fn registry() -> &'static [RegistryEntry] {
    &REGISTRY
}

/// Look up the registry text template for `id`.
pub fn text(id: &str) -> Option<&'static str> {
    registry()
        .iter()
        .find(|entry| entry.id == id)
        .map(|entry| entry.text.as_str())
}

/// The registry text of `id` for a flagged hit, when it has one of its own.
pub fn text_flagged(id: &str) -> Option<&'static str> {
    registry()
        .iter()
        .find(|entry| entry.id == id)
        .and_then(|entry| entry.text_flagged.as_deref())
}

/// Sequencing assay class inferred from run metadata or mosdepth coverage spans.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Assay {
    #[default]
    Wgs,
    Exome,
}

/// Shared single-source rule for deciding whether a run is an exome capture.
///
/// A run is an exome when its model type is `WES`, when a capture BED is set,
/// or when mosdepth's `total_region` length is strictly less than half of
/// `total` (500 bp WGS windows tile the full genome; a capture kit covers 1-3%).
pub fn assay_from_evidence(
    model_type: Option<&str>,
    capture_bed: bool,
    mosdepth_total: Option<u64>,
    mosdepth_region: Option<u64>,
) -> Assay {
    let explicit_wes = model_type
        .map(str::trim)
        .is_some_and(|m| m.eq_ignore_ascii_case("WES"));
    if explicit_wes || capture_bed {
        return Assay::Exome;
    }
    if let (Some(total), Some(region)) = (mosdepth_total, mosdepth_region)
        && is_capture_from_mosdepth(total, region)
    {
        return Assay::Exome;
    }
    Assay::Wgs
}

/// Whether mosdepth's `total_region` length indicates a targeted capture rather
/// than whole-genome tiling windows (`total_region * 2 < total`).
pub fn is_capture_from_mosdepth(total: u64, region: u64) -> bool {
    total > 0 && region.saturating_mul(2) < total
}

/// Run-level context shared by step and report caveat evaluation.
///
/// Report-time preferences (such as secondary-findings filtering) are excluded
/// by design and passed only through [`ReportTime`].
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Context {
    pub assay: Assay,
    pub chip: bool,
    pub intervals: bool,
    pub sex: Option<String>,
}

/// Report-time preference keys constructed only from a `summary.json` root.
///
/// Step subcommands cannot fabricate a `ReportTime` from `Context`, keeping
/// report-only caveats out of step stdout.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct ReportTime {
    secondary_findings_filtered: bool,
}

impl ReportTime {
    /// Construct report-time preferences from a parsed `summary.json` root.
    ///
    /// Matches `og_runlog::files::filtered`: `secondary_findings == false`
    /// marks a summary written with secondary-findings filtering enabled.
    pub fn from_summary(root: &Value) -> Self {
        let filtered = matches!(
            root,
            Value::Object(map) if map.get("secondary_findings") == Some(&Value::Bool(false))
        );
        Self {
            secondary_findings_filtered: filtered,
        }
    }

    /// Construct from an already-resolved secondary-findings filter flag.
    pub fn with_secondary_findings_filtered(filtered: bool) -> Self {
        Self {
            secondary_findings_filtered: filtered,
        }
    }

    /// Whether secondary findings are filtered out of this report.
    pub fn secondary_findings_filtered(&self) -> bool {
        self.secondary_findings_filtered
    }
}

/// Read-check evidence for cDNA / lab-construct contamination.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CdnaCheck {
    /// Reads were checked and showed no spliced-cDNA contamination signal.
    Clear,
    /// Reads were not checked (no BAM, table absent, or earlier run).
    NotChecked { reason: Option<String> },
    /// Reads were checked and flagged for possible cDNA/transgene contamination.
    Flagged { note: Option<String> },
}

impl Default for CdnaCheck {
    fn default() -> Self {
        Self::NotChecked { reason: None }
    }
}

impl CdnaCheck {
    /// Partial order on read-check evidence strength: `true` when `other` is
    /// equal to or strictly weaker than `self`.
    ///
    /// `Clear` is the strongest evidence; both `NotChecked` and `Flagged` are
    /// weaker than `Clear`. Within `NotChecked` or `Flagged`, dropping an
    /// explanatory reason/note is weaker than keeping it.
    pub fn weakens_to(&self, other: &Self) -> bool {
        match (self, other) {
            (a, b) if a == b => true,
            (Self::Clear, _) => true,
            (Self::NotChecked { reason: Some(_) }, Self::NotChecked { reason: None }) => true,
            (Self::Flagged { note: Some(_) }, Self::Flagged { note: None }) => true,
            _ => false,
        }
    }

    /// Parse read-check evidence from a summary.json hit object's `cdna` field.
    pub fn from_summary_row(row: &Value) -> Self {
        let Some(cdna) = obj_get(row, "cdna") else {
            return Self::NotChecked { reason: None };
        };
        let note = str_get(cdna, "note").map(str::to_owned);
        match str_get(cdna, "check") {
            Some("clear") => Self::Clear,
            Some("flagged") => Self::Flagged { note },
            _ => Self::NotChecked { reason: note },
        }
    }
}

/// Typed evidence for a single ClinVar hit (`clinvar.hit`).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct ClinvarHit {
    pub construct_site: Option<String>,
    pub cdna_check: CdnaCheck,
    pub low_confidence: bool,
    pub call_doubt: Option<String>,
    pub unphased_combined: bool,
    pub call_evidence: Option<String>,
}

impl ClinvarHit {
    /// Read a `ClinvarHit` from a `summary.json` ClinVar hit object.
    ///
    /// Reads the exact collector-written fields (`cdna.construct`, `cdna.check`,
    /// `cdna.note`, `low_confidence`, `call_doubt`, `combined_allele`, `joined`,
    /// `phase_unresolved`, and `call_evidence`).
    pub fn from_summary_row(row: &Value) -> Self {
        let construct_site = obj_get(row, "cdna")
            .and_then(|c| str_get(c, "construct"))
            .or_else(|| str_get(row, "construct_site"))
            .map(str::to_owned);
        let cdna_check = CdnaCheck::from_summary_row(row);
        let low_confidence = bool_get(row, "low_confidence");
        let call_doubt = str_get(row, "call_doubt").map(str::to_owned);
        let combined_note = str_get(row, "combined_allele");
        let unphased_combined = combined_note
            .is_some_and(|s| s.starts_with(COMBINED_OF) && s.ends_with(UNPHASED_PARTS))
            || (bool_get(row, "joined") && bool_get(row, "phase_unresolved"));
        let call_evidence = str_get(row, "call_evidence").map(str::to_owned);
        Self {
            construct_site,
            cdna_check,
            low_confidence,
            call_doubt,
            unphased_combined,
            call_evidence,
        }
    }

    /// Partial order on ClinVar hit evidence: `true` when `weaker` has weaker
    /// or equal evidence than `self` along every dimension.
    pub fn weakens_to(&self, weaker: &Self) -> bool {
        let opt_weakens = |a: &Option<String>, b: &Option<String>| match (a, b) {
            (None, _) => true,
            (Some(x), Some(y)) => x == y,
            (Some(_), None) => false,
        };
        let doubt_weakens = if !self.low_confidence {
            true
        } else {
            weaker.low_confidence
                && (self.call_doubt == weaker.call_doubt || self.call_doubt.is_none())
        };
        opt_weakens(&self.construct_site, &weaker.construct_site)
            && self.cdna_check.weakens_to(&weaker.cdna_check)
            && (!self.low_confidence || weaker.low_confidence)
            && doubt_weakens
            && (!self.unphased_combined || weaker.unphased_combined)
            && opt_weakens(&self.call_evidence, &weaker.call_evidence)
    }
}

/// Typed evidence for a single CPSR row (`cpsr.row`).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct CpsrRow {
    pub cdna_check: CdnaCheck,
    pub low_confidence: bool,
    pub call_doubt: Option<String>,
}

impl CpsrRow {
    /// Read a `CpsrRow` from a `summary.json` CPSR row object.
    pub fn from_summary_row(row: &Value) -> Self {
        Self {
            cdna_check: CdnaCheck::from_summary_row(row),
            low_confidence: bool_get(row, "low_confidence"),
            call_doubt: str_get(row, "call_doubt").map(str::to_owned),
        }
    }

    /// Partial order on CPSR row evidence.
    pub fn weakens_to(&self, weaker: &Self) -> bool {
        self.cdna_check.weakens_to(&weaker.cdna_check)
            && (!self.low_confidence || weaker.low_confidence)
            && (!self.low_confidence
                || self.call_doubt == weaker.call_doubt
                || self.call_doubt.is_none())
    }
}

/// Typed evidence input for [`evaluate`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Evidence {
    ClinvarHit(ClinvarHit),
    CpsrRow(CpsrRow),
    Section {
        card: &'static str,
        report_time: Option<ReportTime>,
    },
    Run,
}

/// One emitted caveat instance.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Caveat {
    pub id: &'static str,
    pub scope: Scope,
    pub text: String,
}

/// An ordered, deduplicated list of caveats emitted for a result or derived view.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Caveats {
    items: Vec<Caveat>,
}

impl Caveats {
    pub fn new() -> Self {
        Self { items: Vec::new() }
    }

    /// Append `caveat` if an identical `(id, text)` is not already present.
    pub fn push(&mut self, caveat: Caveat) {
        if !self
            .items
            .iter()
            .any(|existing| existing.id == caveat.id && existing.text == caveat.text)
        {
            self.items.push(caveat);
        }
    }

    /// Merge caveats from multiple member results in order, preserving every
    /// unique caveat without dropping any member's caveat.
    pub fn merge(sets: &[&Caveats]) -> Self {
        let mut out = Self::new();
        for set in sets {
            for item in &set.items {
                out.push(item.clone());
            }
        }
        out
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    pub fn len(&self) -> usize {
        self.items.len()
    }

    pub fn as_slice(&self) -> &[Caveat] {
        &self.items
    }

    pub fn iter(&self) -> std::slice::Iter<'_, Caveat> {
        self.items.iter()
    }

    pub fn contains_id(&self, id: &str) -> bool {
        self.items.iter().any(|c| c.id == id)
    }

    pub fn by_id(&self, id: &str) -> Option<&Caveat> {
        self.items.iter().find(|c| c.id == id)
    }

    pub fn ids(&self) -> BTreeSet<&'static str> {
        self.items.iter().map(|c| c.id).collect()
    }

    pub fn texts(&self) -> Vec<&str> {
        self.items.iter().map(|c| c.text.as_str()).collect()
    }

    pub fn into_texts(self) -> Vec<String> {
        self.items.into_iter().map(|c| c.text).collect()
    }
}

/// Evaluate run-level caveats from [`Context`].
pub fn run_caveats(ctx: &Context) -> Caveats {
    let mut out = Caveats::new();
    if ctx.intervals {
        out.push(Caveat {
            id: "run.interval_limited",
            scope: Scope::Run,
            text: text("run.interval_limited")
                .expect("run.interval_limited in registry")
                .to_owned(),
        });
    }
    if ctx.assay == Assay::Exome {
        out.push(Caveat {
            id: "run.exome_capture",
            scope: Scope::Run,
            text: text("run.exome_capture")
                .expect("run.exome_capture in registry")
                .to_owned(),
        });
    }
    if ctx.chip {
        out.push(Caveat {
            id: "run.array_input",
            scope: Scope::Run,
            text: text("run.array_input")
                .expect("run.array_input in registry")
                .to_owned(),
        });
    }
    out
}

/// Evaluate section-level caveats for a card id.
pub fn section_caveats(card: &str, _ctx: &Context, report_time: Option<&ReportTime>) -> Caveats {
    let mut out = Caveats::new();
    match card {
        "clinvar" => {
            out.push(Caveat {
                id: "clinvar.freq",
                scope: Scope::Section,
                text: CLINVAR_FREQ_NOTE.to_owned(),
            });
            out.push(Caveat {
                id: "clinvar.small_variant_scope",
                scope: Scope::Section,
                text: CLINVAR_SCOPE_NOTE.to_owned(),
            });
        }
        "cpsr" => {
            out.push(Caveat {
                id: "cpsr.scope",
                scope: Scope::Section,
                text: CPSR_NOTE.to_owned(),
            });
        }
        "acmg_sf" => {
            if report_time.is_some_and(ReportTime::secondary_findings_filtered) {
                out.push(Caveat {
                    id: "report.secondary_findings_filtered",
                    scope: Scope::Section,
                    text: text("report.secondary_findings_filtered")
                        .expect("report.secondary_findings_filtered in registry")
                        .to_owned(),
                });
            }
        }
        _ => {}
    }
    out
}

/// Evaluate finding-level caveats for a ClinVar hit (`clinvar.hit`).
pub fn clinvar_hit_caveats(hit: &ClinvarHit, ctx: &Context) -> Caveats {
    let mut out = Caveats::new();
    if hit
        .construct_site
        .as_deref()
        .is_some_and(|s| !s.trim().is_empty())
    {
        out.push(Caveat {
            id: "clinvar.construct_site",
            scope: Scope::Finding,
            text: match &hit.cdna_check {
                CdnaCheck::Flagged { .. } => CONSTRUCT_FLAGGED_CAVEAT,
                CdnaCheck::Clear | CdnaCheck::NotChecked { .. } => CONSTRUCT_CAVEAT,
            }
            .to_owned(),
        });
    }
    match &hit.cdna_check {
        CdnaCheck::Clear => {}
        CdnaCheck::Flagged { note } => {
            let detail = note
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .unwrap_or(CDNA_FLAG_DEFAULT);
            out.push(Caveat {
                id: "clinvar.cdna_flagged",
                scope: Scope::Finding,
                text: format!("The cDNA read check flagged this hit: {detail}"),
            });
        }
        CdnaCheck::NotChecked { reason } => {
            let detail = reason
                .as_deref()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .unwrap_or("no read check recorded");
            out.push(Caveat {
                id: "clinvar.cdna_not_checked",
                scope: Scope::Finding,
                text: format!(
                    "Reads were not checked for cDNA or lab-construct contamination ({detail})."
                ),
            });
        }
    }
    if hit.low_confidence {
        let detail = hit
            .call_doubt
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(|s| format!(" ({s})"))
            .unwrap_or_default();
        out.push(Caveat {
            id: "clinvar.low_confidence",
            scope: Scope::Finding,
            text: format!("Low-confidence call{detail}: check the reads."),
        });
    }
    if hit.unphased_combined {
        out.push(Caveat {
            id: "clinvar.unphased_combined",
            scope: Scope::Finding,
            text: UNPHASED_COMBINED_NOTE.to_owned(),
        });
    }
    if let Some(evidence) = hit
        .call_evidence
        .as_deref()
        .map(str::trim)
        .filter(|s| !s.is_empty())
    {
        out.push(Caveat {
            id: "clinvar.call_evidence",
            scope: Scope::Finding,
            text: evidence.to_owned(),
        });
    }
    let run = run_caveats(ctx);
    Caveats::merge(&[&out, &run])
}

/// Evaluate active finding-level caveats for a ClinVar hit (`clinvar.hit`) that
/// every activated surface renders alongside the hit (`clinvar.construct_site`).
pub fn clinvar_hit_active_caveats(hit: &ClinvarHit, ctx: &Context) -> Caveats {
    let all = clinvar_hit_caveats(hit, ctx);
    let mut out = Caveats::new();
    for c in all.iter() {
        if c.id == "clinvar.construct_site" {
            out.push(c.clone());
        }
    }
    out
}

/// Evaluate ClinVar genome chart mark caveats: `clinvar.freq` plus construct-site
/// and cDNA-flagged finding caveats.
pub fn clinvar_chart_mark_caveats(hit: &ClinvarHit, ctx: &Context) -> Caveats {
    let all = clinvar_hit_caveats(hit, ctx);
    let mut out = Caveats::new();
    out.push(Caveat {
        id: "clinvar.freq",
        scope: Scope::Section,
        text: CLINVAR_FREQ_NOTE.to_owned(),
    });
    for c in all.iter() {
        if matches!(c.id, "clinvar.construct_site" | "clinvar.cdna_flagged") {
            out.push(c.clone());
        }
    }
    out
}

/// Evaluate finding-level caveats for a CPSR row (`cpsr.row`).
pub fn cpsr_row_caveats(row: &CpsrRow, ctx: &Context) -> Caveats {
    let mut out = Caveats::new();
    if let CdnaCheck::Flagged { note } = &row.cdna_check {
        let detail = note
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .unwrap_or(CDNA_FLAG_DEFAULT);
        out.push(Caveat {
            id: "cpsr.cdna_flagged",
            scope: Scope::Finding,
            text: format!("The cDNA read check flagged this hit: {detail}"),
        });
    }
    if row.low_confidence {
        let detail = row
            .call_doubt
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(|s| format!(" ({s})"))
            .unwrap_or_default();
        out.push(Caveat {
            id: "cpsr.low_confidence",
            scope: Scope::Finding,
            text: format!("Low-confidence call{detail}: check the reads."),
        });
    }
    let run = run_caveats(ctx);
    Caveats::merge(&[&out, &run])
}

/// Evaluate caveats for any typed [`Evidence`] value.
pub fn evaluate(evidence: &Evidence, ctx: &Context) -> Caveats {
    match evidence {
        Evidence::ClinvarHit(hit) => clinvar_hit_caveats(hit, ctx),
        Evidence::CpsrRow(row) => cpsr_row_caveats(row, ctx),
        Evidence::Section { card, report_time } => section_caveats(card, ctx, report_time.as_ref()),
        Evidence::Run => run_caveats(ctx),
    }
}

/// Format caveat lines for step stdout (`  Caveat: <text>`).
pub fn format_stdout_lines(caveats: &Caveats) -> Vec<String> {
    caveats
        .iter()
        .map(|c| format!("  Caveat: {}", c.text))
        .collect()
}

fn obj_get<'a>(v: &'a Value, key: &str) -> Option<&'a Value> {
    match v {
        Value::Object(map) => map.get(key),
        _ => None,
    }
}

fn str_get<'a>(v: &'a Value, key: &str) -> Option<&'a str> {
    match obj_get(v, key) {
        Some(Value::Str(s)) if !s.trim().is_empty() => Some(s.as_str()),
        _ => None,
    }
}

fn bool_get(v: &Value, key: &str) -> bool {
    matches!(obj_get(v, key), Some(Value::Bool(true)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn registry_constants_match_tsv_verbatim() {
        assert_eq!(text("clinvar.construct_site"), Some(CONSTRUCT_CAVEAT));
        assert_eq!(
            text_flagged("clinvar.construct_site"),
            Some(CONSTRUCT_FLAGGED_CAVEAT)
        );
        assert_eq!(text("clinvar.freq"), Some(CLINVAR_FREQ_NOTE));
        assert_eq!(
            text("clinvar.small_variant_scope"),
            Some(CLINVAR_SCOPE_NOTE)
        );
        assert_eq!(text("cpsr.scope"), Some(CPSR_NOTE));
        assert_eq!(
            text("clinvar.unphased_combined"),
            Some(UNPHASED_COMBINED_NOTE)
        );
    }

    #[test]
    fn assay_rule_matches_manifest_capture_and_mosdepth_fallback() {
        assert_eq!(
            assay_from_evidence(Some("WES"), false, None, None),
            Assay::Exome
        );
        assert_eq!(
            assay_from_evidence(Some("wes"), false, None, None),
            Assay::Exome
        );
        assert_eq!(
            assay_from_evidence(Some("WGS"), true, None, None),
            Assay::Exome
        );
        assert_eq!(
            assay_from_evidence(None, false, Some(3_000_000_000), Some(50_000_000)),
            Assay::Exome
        );
        assert_eq!(
            assay_from_evidence(None, false, Some(3_000_000_000), Some(3_000_000_000)),
            Assay::Wgs
        );
        assert_eq!(
            assay_from_evidence(None, false, Some(100), Some(50)),
            Assay::Wgs
        );
        assert_eq!(
            assay_from_evidence(None, false, Some(100), Some(49)),
            Assay::Exome
        );
        assert!(!is_capture_from_mosdepth(u64::MAX, u64::MAX));
    }

    #[test]
    fn report_time_reads_boolean_secondary_findings_field() {
        let filtered = pycompat::json::loads(r#"{"secondary_findings":false}"#).unwrap();
        let shown = pycompat::json::loads(r#"{"secondary_findings":true}"#).unwrap();
        let absent = pycompat::json::loads(r#"{}"#).unwrap();
        let rt_hide = ReportTime::from_summary(&filtered);
        let rt_show = ReportTime::from_summary(&shown);
        let rt_absent = ReportTime::from_summary(&absent);
        assert!(
            section_caveats("acmg_sf", &Context::default(), Some(&rt_hide))
                .contains_id("report.secondary_findings_filtered")
        );
        assert!(
            !section_caveats("acmg_sf", &Context::default(), Some(&rt_show))
                .contains_id("report.secondary_findings_filtered")
        );
        assert!(
            !section_caveats("acmg_sf", &Context::default(), Some(&rt_absent))
                .contains_id("report.secondary_findings_filtered")
        );
        assert!(
            !section_caveats("acmg_sf", &Context::default(), None)
                .contains_id("report.secondary_findings_filtered")
        );
    }

    #[test]
    fn from_summary_row_reads_collector_unphased_combined_fields() {
        let unphased_note = pycompat::json::loads(
            r#"{
                "combined_allele": "combined allele of chr1:100 A>G and chr1:101 C>T; unphased, so the parts may sit on different haplotypes",
                "joined": true,
                "low_confidence": false,
                "cdna": {"check": "clear", "note": "", "construct": null}
            }"#,
        )
        .unwrap();
        let hit = ClinvarHit::from_summary_row(&unphased_note);
        assert!(hit.unphased_combined);
        assert!(
            clinvar_hit_caveats(&hit, &Context::default()).contains_id("clinvar.unphased_combined")
        );
        // A third nearby call lives in `neighbour`, leaving `combined_allele`
        // pure so `clinvar.unphased_combined` still fires.
        let with_neighbour = pycompat::json::loads(
            r#"{
                "combined_allele": "combined allele of chr1:100 A>G and chr1:101 C>T; unphased, so the parts may sit on different haplotypes",
                "neighbour": "a called variant chr1:105 G>A sits 4 bp away (phase unknown, in the hit's gene); the screen matched the individual change; it is not known whether the nearby change sits on the same copy of the gene, and if it does, it may affect how the ClinVar result is interpreted",
                "joined": true,
                "low_confidence": false,
                "cdna": {"check": "clear", "note": "", "construct": null}
            }"#,
        )
        .unwrap();
        let hit_n = ClinvarHit::from_summary_row(&with_neighbour);
        assert!(hit_n.unphased_combined);
        assert!(
            clinvar_hit_caveats(&hit_n, &Context::default())
                .contains_id("clinvar.unphased_combined")
        );

        let phase_unresolved_row = pycompat::json::loads(
            r#"{
                "combined_allele": "combined allele of chr1:100 A>G and chr1:101 C>T",
                "joined": true,
                "phase_unresolved": true,
                "low_confidence": false,
                "cdna": {"check": "clear", "note": "", "construct": null}
            }"#,
        )
        .unwrap();
        let hit2 = ClinvarHit::from_summary_row(&phase_unresolved_row);
        assert!(hit2.unphased_combined);
        assert!(
            clinvar_hit_caveats(&hit2, &Context::default())
                .contains_id("clinvar.unphased_combined")
        );

        let phased_control = pycompat::json::loads(
            r#"{
                "combined_allele": "combined allele of chr1:100 A>G and chr1:101 C>T",
                "joined": true,
                "low_confidence": false,
                "cdna": {"check": "clear", "note": "", "construct": null}
            }"#,
        )
        .unwrap();
        let hit3 = ClinvarHit::from_summary_row(&phased_control);
        assert!(!hit3.unphased_combined);
        assert!(
            !clinvar_hit_caveats(&hit3, &Context::default())
                .contains_id("clinvar.unphased_combined")
        );
    }
}
