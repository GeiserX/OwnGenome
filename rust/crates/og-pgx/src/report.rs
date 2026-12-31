//! PharmCAT's `report.json`, read into typed gene calls.
//!
//! PharmCAT 3.x writes `genes` as a flat `{gene: GeneReport}` map; 2.x
//! nested it by guidance source (`{source: {gene: GeneReport}}`); older
//! versions used a list, and some a `geneResults` list. All four are read,
//! and a report that holds more than one of them is read as one report.
//! A field of an unexpected JSON type reads as missing, where the Python
//! stopped with a traceback.

use crate::sections::SINGLE_POSITION;
use crate::status::{Status, UNCLEAR, is_non_normal, is_normal};
use pycompat::json::Value;
use pycompat::text::{lower, strip};
use pycompat::value::{py_str, truthy};
use std::collections::HashMap;
use std::ops::RangeInclusive;

/// The genes step 36 (`og pgx outside-calls`) can pass to PharmCAT. Any
/// other outside call, such as MT-RNR1 from step 20's chrM calls, never
/// appears in its table, so the table cannot confirm or refute it.
pub const STEP36_GENES: [&str; 3] = ["CYP2D6", "HLA-A", "HLA-B"];

/// A gene's name in its one form: without the spaces around it and in
/// upper case, as PharmCAT writes a gene. Every entry of the report, in
/// every layout, is filed under this form before anything is asked of the
/// name: whether the gene is one of step 36's, whether two entries are of
/// one gene, and which drug annotations are the gene's. Asked of the name
/// as written, `cyp2d6` was no gene of step 36, so its outside call needed
/// no consensus, and it still met the annotations a report keyed `cyp2d6`.
///
/// PharmCAT writes one gene with small letters, `CYP2C cluster`. It keeps
/// that spelling, which is its one form.
pub fn canonical_gene(name: &str) -> String {
    const CLUSTER: &str = "CYP2C cluster";
    let name = og_steps::pgx_rules::gene_name(name);
    if name.eq_ignore_ascii_case(CLUSTER) {
        CLUSTER.to_owned()
    } else {
        name
    }
}

/// The phenotype of a gene whose diplotype in the report is no resolved
/// call ([`resolved_call`]).
pub const UNRESOLVED_DIPLOTYPE: &str =
    "not called: PharmCAT's report gives a diplotype that is no resolved call";

/// Whether `label`, a diplotype the report gives `gene`, is a resolved
/// call, wherever the report says the call came from. A gene of step 36
/// is asked step 36's own rule for it
/// ([`og_steps::pgx_rules::is_passed_call`]): a CYP2D6 diplotype of star
/// alleles, an HLA result of two allele names. Any other gene's label must
/// not be a no-call text as a whole, and must hold no `N/A` and no
/// `Indeterminate` in the place of an allele: PharmCAT names its alleles
/// in many forms (`Reference`, `c.1905+1G>A`, one name for a gene with one
/// copy, `rs9923231 reference (C)`), so no one grammar fits them. What is
/// asked of them is what any form has: one haplotype or two, and a name in
/// the place of one at least. A label whose haplotypes are all no-call
/// texts (`?/?`, `./.`) names nothing, and a label of three haplotypes or
/// more that are star alleles or no-call texts (`*1/*1/*1`) is no pair.
///
/// A label of such a gene with one allele PharmCAT could not name
/// (`*38/Unknown`, `*1/?`) is still a resolved call here, so the readers
/// keep what was observed of the gene. It is a partial call
/// ([`partial_call`]): it takes no drug guidance, under its own gene or
/// under a gene whose recommendation rests on it too.
///
/// PharmCAT's own call (`MATCHER`) is asked too. Read by its source alone,
/// a CYP2D6 entry with `indeterminate`, `*4/N/A` or `*4/*4/*4` in the
/// place of a diplotype was a call that needed no consensus.
pub fn resolved_call(gene: &str, label: &str) -> bool {
    if STEP36_GENES.contains(&gene) {
        return og_steps::pgx_rules::is_passed_call(gene, label);
    }
    let alleles = label_alleles(label);
    let unnamed = alleles.iter().filter(|a| unnamed_allele(a)).count();
    // `N/A` says the field does not apply: beside an allele it leaves no
    // pair that was observed, as a third part does.
    let not_applicable = alleles.iter().any(|a| a.eq_ignore_ascii_case("n/a"));
    let no_pair = alleles.len() > 2
        && alleles
            .iter()
            .all(|a| unnamed_allele(a) || a.starts_with('*'));
    !og_steps::pgx_rules::no_call_text(label)
        && !not_applicable
        && !lower(label).contains("indeterminate")
        && unnamed < alleles.len()
        && !no_pair
}

/// The alleles of a diplotype label: its parts between `/` and `|` (the
/// separator of a phased pair), each without the spaces around it. `N/A`
/// is one part, with or without spaces in it and after the `*` of a star
/// allele (`*1/ N/A`, `N / A`, `*1/*N/A`): its own `/` is no separator. Every reader that asks something of the alleles
/// of a label splits it here, so no spelling of the separator or of the
/// space around an allele hides one from a rule.
pub fn label_alleles(label: &str) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for part in label.split(['/', '|']).map(|part| strip(part, None)) {
        match out.last_mut() {
            // `N/A` after the `*` of a star allele (`*N/A`) is `N/A` too.
            Some(last)
                if part.eq_ignore_ascii_case("a")
                    && strip(last.strip_prefix('*').unwrap_or(last), None)
                        .eq_ignore_ascii_case("n") =>
            {
                "N/A".clone_into(last);
            }
            _ => out.push(part.to_owned()),
        }
    }
    out
}

/// A text in the place of an allele that names none: a no-call text
/// ([`og_steps::pgx_rules::no_call_text`]: `Unknown`, `?`, `.`, `N/A`,
/// `No Result`, `Indeterminate`, `Not Called`, `Not Evaluated`, nothing,
/// in any case), alone or after the `*` of a star allele (`*?`,
/// `*Unknown`). This is the one vocabulary for an allele: the report
/// reader, the guidance reader and the export all ask it.
pub fn unnamed_allele(allele: &str) -> bool {
    let allele = strip(allele, None);
    og_steps::pgx_rules::no_call_text(allele.strip_prefix('*').unwrap_or(allele))
}

/// Whether every allele of `label` names none ([`label_alleles`],
/// [`unnamed_allele`]): `Unknown/Unknown`, `?|?`, `N/A`, `No Result`,
/// nothing.
pub fn unnamed_label(label: &str) -> bool {
    label_alleles(label).iter().all(|a| unnamed_allele(a))
}

/// Whether `label`, a diplotype the report gives `gene`, is a call with an
/// allele PharmCAT could not name beside one it named (`*38/Unknown`,
/// `*1/?`, `*1|.`, `*1/No Result`): a resolved call ([`resolved_call`])
/// of a gene that is not step 36's, with a no-call text in the place of
/// an allele. What was observed stands, and the genotype is not known, so
/// no recommendation for a genotype or for its phenotype is the sample's.
pub fn partial_call(gene: &str, label: &str) -> bool {
    !STEP36_GENES.contains(&gene)
        && resolved_call(gene, label)
        && label_alleles(label).iter().any(|a| unnamed_allele(a))
}

/// What a reader says of a partial call ([`partial_call`]).
pub const ONE_ALLELE_UNNAMED: &str = "PharmCAT could not call one allele";

/// `str(v)` for a value Python formats into text; a value whose `repr` this
/// port does not carry reads as its JSON-free best effort.
pub fn text(v: &Value) -> String {
    py_str(v).unwrap_or_default()
}

/// `d.get(key)` when `d` is an object.
pub fn field<'a>(d: &'a Value, key: &str) -> Option<&'a Value> {
    match d {
        Value::Object(o) => o.get(key),
        _ => None,
    }
}

/// `d.get(key)` when it is true, as Python's `d.get(key) or ...` reads it.
pub fn truthy_field<'a>(d: &'a Value, key: &str) -> Option<&'a Value> {
    field(d, key).filter(|v| truthy(v))
}

/// The elements of a list field; anything else has none.
pub fn list<'a>(d: &'a Value, key: &str) -> &'a [Value] {
    match field(d, key) {
        Some(Value::Array(a)) => a,
        _ => &[],
    }
}

/// Where PharmCAT's report says a gene's call came from (`callSource`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CallSource {
    /// `MATCHER`: PharmCAT's own call from the VCF.
    Matcher,
    /// `OUTSIDE`: another tool gave the call.
    Outside,
    /// Entries for this gene disagreed on `callSource`, with at least one `OUTSIDE`.
    Conflicting,
    /// `NONE`, no `callSource`, or a value this reader does not know. The
    /// report does not say the call is PharmCAT's own, so it is not read as
    /// one.
    Unknown,
}

impl CallSource {
    /// Reads `callSource` of a gene entry, whatever its case and the spaces
    /// around it.
    fn of(g: &Value) -> CallSource {
        match field(g, "callSource") {
            Some(Value::Str(s)) => match s.trim().to_ascii_uppercase().as_str() {
                "MATCHER" => CallSource::Matcher,
                "OUTSIDE" => CallSource::Outside,
                _ => CallSource::Unknown,
            },
            _ => CallSource::Unknown,
        }
    }
}

/// The phenotype of a gene the report lists more than once with entries
/// that differ (see [`parse_genes`]).
pub const CONFLICTING_ENTRIES: &str =
    "not called: PharmCAT's report lists this gene more than once, with different results";

/// One gene of the report: what PharmCAT called and how to read it.
///
/// `labels` are all the diplotypes PharmCAT lists for the gene. More than
/// one means the data cannot tell them apart (positions missing from the
/// VCF, for example); when their phenotypes differ the gene is ambiguous and
/// its first diplotype must not be read as the result.
#[derive(Debug, Clone, PartialEq)]
pub struct GeneCall {
    pub gene: String,
    /// PharmCAT's `callSource` is `OUTSIDE`: another tool gave the call.
    pub outside: bool,
    /// Where the report says the call came from. `outside` is
    /// `source == CallSource::Outside`.
    pub source: CallSource,
    /// The first diplotype, with `(1 of N possible)` when there are more.
    pub diplotype: String,
    pub phenotype: String,
    pub called: bool,
    pub labels: Vec<String>,
    /// The distinct phenotypes of the possible diplotypes, in order.
    pub phenotypes: Vec<String>,
    /// Where the phenotype came from, when not the gene level.
    pub note: Option<&'static str>,
    /// PharmCAT's `activityScore` of each possible diplotype, when it is a
    /// finite number or a lower bound.
    pub scores: Vec<Option<Score>>,
    /// The positions of a called gene that PharmCAT never read and that
    /// define an allele (see [`unread_positions`]). An allele defined there
    /// could not be called, so the call may hide it.
    pub unread: Vec<String>,
    /// True when PharmCAT flagged an undocumented variation on this gene
    /// (including `treatUndocumentedVariationsAsReference` silent reference replacement).
    pub undocumented: bool,
    /// Defining-site labels flagged with `hasUndocumentedVariations: true` on this gene.
    pub undocumented_sites: Vec<String>,
}

/// How many unread or undocumented positions the phenotype's mark names before `and N more`.
const UNREAD_SHOWN: usize = 3;

/// Prefix of the held phenotype written when PharmCAT flags an undocumented variation.
pub const UNDOCUMENTED_HOLD_PREFIX: &str = "Indeterminate (PharmCAT undocumented variation";

/// Full 3-sentence CYP2C19 rs4244285-A review warning shared between step 27 and saved readers.
pub const CYP2C19_REVIEW_WARNING: &str = "The available diplotype leaves CYP2C19 rs4244285-A evidence unexplained. This splice variant defines the current *2 core allele. Confirm CYP2C19 with a clinical test before making decisions about clopidogrel or other CYP2C19 medicines.";

/// Producer's exact held phenotype formatter for a gene flagged with undocumented variations.
/// Reuses `UNREAD_SHOWN` (3) before `and N more` and is shared by step 27 and the collector.
pub fn format_undocumented_hold(sites: &[String]) -> String {
    if sites.is_empty() {
        format!("{UNDOCUMENTED_HOLD_PREFIX})")
    } else {
        let mut names = sites[..sites.len().min(UNREAD_SHOWN)].join(", ");
        if sites.len() > UNREAD_SHOWN {
            names.push_str(&format!(" and {} more", sites.len() - UNREAD_SHOWN));
        }
        format!("{UNDOCUMENTED_HOLD_PREFIX}: {names})")
    }
}

impl GeneCall {
    /// A call with one possible diplotype.
    pub fn single(gene: String, diplotype: String, phenotype: String, called: bool) -> Self {
        GeneCall {
            gene,
            outside: false,
            source: CallSource::Unknown,
            labels: vec![diplotype.clone()],
            phenotypes: vec![phenotype.clone()],
            diplotype,
            phenotype,
            called,
            note: None,
            scores: Vec::new(),
            unread: Vec::new(),
            undocumented: false,
            undocumented_sites: Vec::new(),
        }
    }

    /// A call held because PharmCAT flagged an undocumented variation on this gene.
    pub fn undocumented_hold(gene: String, sites: Vec<String>) -> Self {
        let phenotype = format_undocumented_hold(&sites);
        let mut call = GeneCall::single(gene, "Unknown/Unknown".to_owned(), phenotype, false);
        call.undocumented = true;
        call.undocumented_sites = sites;
        call
    }

    /// The phenotype as the table and the text show it, with its note, and
    /// `[incomplete: positions not read: ...]` when it is [`incomplete`].
    ///
    /// [`incomplete`]: GeneCall::incomplete
    pub fn shown(&self) -> String {
        let mut s = match self.note {
            Some(note) => format!("{} [{note}]", self.phenotype),
            None => self.phenotype.clone(),
        };
        if self.incomplete() {
            let mut names = self.unread[..self.unread.len().min(UNREAD_SHOWN)].join(", ");
            if self.unread.len() > UNREAD_SHOWN {
                names.push_str(&format!(" and {} more", self.unread.len() - UNREAD_SHOWN));
            }
            s.push_str(&format!(" [incomplete: positions not read: {names}]"));
        }
        s
    }

    /// Called, with possible diplotypes of different phenotypes.
    pub fn ambiguous(&self) -> bool {
        self.called && self.phenotypes.len() > 1
    }

    /// Called, with a possible diplotype that has an allele PharmCAT could
    /// not name ([`partial_call`]). The call keeps what was observed and
    /// takes no drug guidance.
    pub fn partial(&self) -> bool {
        self.called
            && self
                .labels
                .iter()
                .any(|label| partial_call(&self.gene, label))
    }

    /// Called with one result that rests on positions PharmCAT never read.
    /// It is [`Status::Incomplete`] unless its phenotype names a changed
    /// function, which stays non-normal with its drug list.
    pub fn incomplete(&self) -> bool {
        self.called && !self.ambiguous() && !self.unread.is_empty()
    }

    pub fn status(&self) -> Status {
        if self.outside && !self.called && self.phenotype.starts_with(UNCLEAR) {
            Status::Unclear
        } else if !self.called {
            Status::NotCalled
        } else if self.ambiguous() {
            Status::Ambiguous
        } else if self.incomplete() && !is_non_normal(&self.phenotype) {
            Status::Incomplete
        } else if is_normal(&self.phenotype) {
            Status::Normal
        } else if is_non_normal(&self.phenotype) {
            Status::NonNormal
        } else {
            Status::Unclassified
        }
    }

    /// An outside entry for a step 36 gene. Step 27 checks for the
    /// consensus table even when the entry gives no resolved call.
    pub fn step36_outside(&self) -> bool {
        self.outside && STEP36_GENES.contains(&self.gene.as_str())
    }

    /// A call of a step 36 gene that only step 36's consensus table can
    /// confirm: an outside call, or a call whose source the report does not
    /// give as PharmCAT's own (`callSource` is `NONE`, missing or unknown).
    /// Only `MATCHER` says the call is PharmCAT's own from the VCF.
    pub fn needs_step36(&self) -> bool {
        self.called
            && self.source != CallSource::Matcher
            && STEP36_GENES.contains(&self.gene.as_str())
    }

    /// The same evidence in two entries of one gene: where the call came
    /// from, whether there is one, its possible diplotypes with their
    /// phenotypes and scores, and the positions not read.
    ///
    /// A score that was not given is no evidence: an entry with a list of
    /// diplotypes that carry no `activityScore` and an entry in a layout
    /// with no such list say the same of the scores. Scores that were
    /// given are compared as they are.
    fn same_entry(&self, other: &GeneCall) -> bool {
        let given = |call: &GeneCall| {
            if call.scores.iter().all(Option::is_none) {
                Vec::new()
            } else {
                call.scores.clone()
            }
        };
        let rest = |call: &GeneCall| GeneCall {
            scores: Vec::new(),
            ..call.clone()
        };
        given(self) == given(other) && rest(self) == rest(other)
    }

    /// The call that stands for a gene whose entries differ: no result.
    fn conflicting(gene: String) -> GeneCall {
        GeneCall::single(
            gene,
            "conflicting entries".to_owned(),
            CONFLICTING_ENTRIES.to_owned(),
            false,
        )
    }
}

/// One activity score. PharmCAT gives a diplotype with an allele of three
/// or more copies (`x≥3`) only a lower bound, such as `≥4.0`: the true
/// score is that value or more.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Score {
    pub value: f64,
    /// The score is `value` or more.
    pub at_least: bool,
}

/// `float(value)` of an activity score, when it is a finite number (a NaN
/// would fall into the ultrarapid band), or a lower bound written `≥X`.
pub fn score(v: &Value) -> Option<Score> {
    let mut at_least = false;
    let x = match v {
        Value::Bool(b) => f64::from(u8::from(*b)),
        // An activity score is a small number; Python's float() of a huge
        // int is inf or an error, neither of which converts.
        #[allow(clippy::cast_precision_loss)]
        Value::Int(i) => *i as f64,
        Value::Float(x) => *x,
        Value::Str(s) => {
            let t = s.trim();
            let t = match t.strip_prefix('≥').or_else(|| t.strip_prefix(">=")) {
                Some(rest) => {
                    at_least = true;
                    rest
                }
                None => t,
            };
            pycompat::num::parse_float(t).ok()?
        }
        _ => return None,
    };
    x.is_finite().then_some(Score { value: x, at_least })
}

/// The note on a VKORC1 phenotype step 27 derives itself.
pub const VKORC1_DERIVED_NOTE: &str =
    "derived from the called rs9923231 genotype; PharmCAT 3.3 and later assign VKORC1 no phenotype";

/// The VKORC1 `-1639` genotype of a PharmCAT label made of two of
/// `rs9923231 reference (C)` and `rs9923231 variant (T)`: `-1639 GG`, `GA`
/// or `AA`. PharmCAT 3.3.0 dropped its VKORC1 phenotype file, so 3.4.0
/// writes `phenotypes: []` for every VKORC1 call; the warfarin rule needs
/// the genotype (CPIC warfarin guideline, Johnson et al. 2017).
fn vkorc1_phenotype(label: &str) -> Option<String> {
    let sp = SINGLE_POSITION.iter().find(|s| s.gene == "VKORC1")?;
    let reference = format!("{} reference ({})", sp.rsid, sp.reference);
    let variant = format!("{} variant ({})", sp.rsid, sp.variant);
    let alleles: Vec<&str> = label.split(['/', '|']).map(str::trim).collect();
    if alleles.len() != 2 || alleles.iter().any(|a| *a != reference && *a != variant) {
        return None;
    }
    let n = alleles.iter().filter(|a| **a == variant).count();
    Some((sp.spell)(n))
}

/// The name of each allele a diplotype object holds: the name, or "" for
/// an allele that is given and has no name (an object with a missing or
/// null name, an empty object, a value that is no object). PharmCAT writes
/// `"allele2": null` beside the label of a diplotype with one allele
/// (MT-RNR1 `1555A>G`, G6PD of one copy), so a `null` beside a label is no
/// allele. Without a label the names are all there is: an allele key that
/// is there and names nothing is then an allele without a name, and only a
/// key that is not there is no allele.
fn allele_names(dip: &Value) -> Vec<String> {
    let labelled = truthy_field(dip, "label").is_some();
    ["allele1", "allele2"]
        .iter()
        .filter_map(|key| field(dip, key))
        .filter(|allele| !(labelled && matches!(allele, Value::Null)))
        .map(|allele| {
            field(allele, "name")
                .filter(|n| truthy(n))
                .map(text)
                .unwrap_or_default()
        })
        .collect()
}

/// (label, phenotype, called) of one diplotype object.
fn one_diplotype(dip: &Value) -> (String, String, bool) {
    let names = allele_names(dip);
    let label = match truthy_field(dip, "label") {
        Some(l) => text(l),
        None => {
            let joined = names
                .iter()
                .map(|n| if n.is_empty() { "?" } else { n.as_str() })
                .collect::<Vec<_>>()
                .join("/");
            if joined.is_empty() {
                "?".to_owned()
            } else {
                joined
            }
        }
    };
    // An outside call with a phenotype and no allele has the phenotype as its
    // label: an unclear result names no diplotype.
    let unclear = names.is_empty() && label.starts_with(UNCLEAR);
    let label = if unclear { "Unknown".to_owned() } else { label };
    let called = if names.is_empty() {
        !lower(&label).starts_with("unknown")
    } else {
        names.iter().any(|n| !unnamed_allele(n))
    };
    let phenos: Vec<String> = match field(dip, "phenotypes") {
        Some(Value::Array(a)) => a.iter().filter(|p| truthy(p)).map(text).collect(),
        // Python iterates a string by its characters.
        Some(Value::Str(s)) => s.chars().map(String::from).collect(),
        Some(Value::Object(o)) => o.keys().filter(|k| !k.is_empty()).cloned().collect(),
        _ => Vec::new(),
    };
    let mut phenotype = if !phenos.is_empty() {
        phenos.join("; ")
    } else if let Some(p) = truthy_field(dip, "phenotype") {
        text(p)
    } else if called {
        "no phenotype assigned".to_owned()
    } else {
        "No Result".to_owned()
    };
    if !called && matches!(lower(strip(&phenotype, None)).as_str(), "no result" | "n/a") {
        phenotype = "No Result".to_owned();
    }
    (label, phenotype, called)
}

/// The positions of a gene object's `variants` that PharmCAT never read and
/// that define an allele: no `call` (PharmCAT 3.4.0 writes `"call": null`; a
/// missing field, a blank string and a genotype with a no-call text in the
/// place of a base, such as `./.` or `A/.`, are read the same way) and a non-empty
/// `alleles`, the alleles PharmCAT's definitions place there. Each is named
/// by its rsID, else `chromosome:position`, else its position, once, in the
/// report's order.
pub fn unread_positions(g: &Value) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for v in list(g, "variants") {
        if !matches!(v, Value::Object(_)) {
            continue;
        }
        // A genotype with a part that names no base (`./.`, `.|.`, `A/.`,
        // `N/A`, `No Result`, nothing) was not read, by the rule every
        // reader asks of an allele ([`unnamed_allele`]).
        let read = truthy_field(v, "call")
            .map(text)
            .is_some_and(|call| !label_alleles(&call).iter().any(|base| unnamed_allele(base)));
        let defines = list(v, "alleles").iter().any(truthy);
        if read || !defines {
            continue;
        }
        let pos = truthy_field(v, "position").map(text);
        let name = match (
            truthy_field(v, "dbSnpId"),
            truthy_field(v, "chromosome"),
            pos,
        ) {
            (Some(id), _, _) => text(id),
            (None, Some(chr), Some(pos)) => format!("{}:{pos}", text(chr)),
            (None, _, Some(pos)) => pos,
            (None, _, None) => "a position with no name".to_owned(),
        };
        if !out.contains(&name) {
            out.push(name);
        }
    }
    out
}

pub const CYP2C19_REVIEW: &str = "Indeterminate (CYP2C19 rs4244285-A needs diplotype review)";

pub(crate) fn cyp2c19_review_call() -> GeneCall {
    GeneCall::single(
        "CYP2C19".to_owned(),
        "Indeterminate".to_owned(),
        CYP2C19_REVIEW.to_owned(),
        false,
    )
}

/// PharmCAT lists the bases read at a variant even if its allele matcher
/// could not name a diplotype. This is review evidence only. The JSON
/// carries no GQ and cannot independently establish the full haplotypes.
///
/// A complete diploid call counts its A copies, including zero. With one
/// base unread, either dosage in the resulting range is possible.
fn cyp2c19_row_dosage(call: Option<&str>) -> CoreEvidence {
    // A row with no genotype is a position that was not read: it is no
    // evidence, and [`unread_positions`] names it.
    let Some(call) = call.filter(|call| !unnamed_label(call)) else {
        return CoreEvidence::Absent;
    };
    let bases = label_alleles(call);
    let copies = bases.iter().filter(|b| *b == "A").count();
    let unread = bases
        .iter()
        .filter(|base| !matches!(base.as_str(), "A" | "C" | "G" | "T"))
        .count();
    if bases.len() == 2 && unread < 2 {
        CoreEvidence::Dosage(copies..=copies + unread)
    } else {
        // A genotype that is there and cannot be read is no proof of no A.
        CoreEvidence::Conflict
    }
}

/// The evidence of every rs4244285 row of one CYP2C19 entry together
/// ([`CoreEvidence::with`]).
fn cyp2c19_entry_evidence(gene: &Value) -> CoreEvidence {
    list(gene, "variants")
        .iter()
        .filter(|v| variant_has_rsid(v, "rs4244285"))
        .map(|v| match field(v, "call") {
            Some(Value::Str(call)) => cyp2c19_row_dosage(Some(call)),
            Some(other) if truthy(other) => CoreEvidence::Conflict,
            _ => cyp2c19_row_dosage(None),
        })
        .fold(CoreEvidence::Absent, CoreEvidence::with)
}

/// The rs4244285-A evidence of every CYP2C19 entry of a report together.
#[derive(Debug, Clone, PartialEq)]
enum CoreEvidence {
    /// No entry reads the marker.
    Absent,
    /// The entries that read the marker agree on this dosage range.
    Dosage(RangeInclusive<usize>),
    /// Two reads report different dosages, or one cannot be read.
    Conflict,
}

impl CoreEvidence {
    /// Two reads of the marker together. Every row of every entry is a
    /// read of the same sample: reads of one dosage keep it, a row with no
    /// genotype adds nothing, and reads that differ, or one that cannot be
    /// read, leave a conflict, in any order.
    fn with(self, other: CoreEvidence) -> CoreEvidence {
        match (self, other) {
            (CoreEvidence::Absent, other) => other,
            (this, CoreEvidence::Absent) => this,
            (CoreEvidence::Dosage(a), CoreEvidence::Dosage(b)) if a == b => CoreEvidence::Dosage(a),
            _ => CoreEvidence::Conflict,
        }
    }
}

/// Each entry of `gene` (in its one form, [`canonical_gene`]) in a report,
/// in every collection it holds: the `genes` section, in any layout, and
/// the `geneResults` list. What PharmCAT read at a position belongs to the
/// sample, so an entry of one collection is held to the bases an entry of
/// the other one read.
fn visit_entries_of(data: &Value, gene: &str, mut visit: impl FnMut(&Value)) {
    let known_genes = collect_report_known_genes(data);
    if let Some(genes) = field(data, "genes") {
        visit_gene_entries(genes, &known_genes, |name, entry| {
            if name == gene {
                visit(entry);
            }
        });
    }
    if let Some(Value::Array(results)) = field(data, "geneResults") {
        for entry in results.iter().filter(|g| matches!(g, Value::Object(_))) {
            if let Some(names) = two_gene_names(entry) {
                // It is an entry of the genes it names, and of no other.
                if names.iter().any(|name| canonical_gene(name) == gene) {
                    visit(&Value::Null);
                }
            } else if result_gene_name(entry) == gene {
                visit(entry);
            }
        }
    }
}

/// Each CYP2C19 entry of a report ([`visit_entries_of`]).
fn visit_cyp2c19_entries(data: &Value, visit: impl FnMut(&Value)) {
    visit_entries_of(data, "CYP2C19", visit);
}

/// The gene of a `geneResults` entry: `gene` names it, else `geneSymbol`.
/// A `gene` that names nothing does not hide the other field.
fn result_gene_name(entry: &Value) -> String {
    own_gene_names(entry).last().map_or_else(
        || canonical_gene(&field(entry, "gene").map_or_else(|| "Unknown".to_owned(), text)),
        |name| canonical_gene(name),
    )
}

/// The marker evidence belongs to the sample. Check each CYP2C19 entry
/// against the dosage reported across all its guidance sources and both
/// collections ([`visit_cyp2c19_entries`]).
fn cyp2c19_report_evidence(data: &Value) -> CoreEvidence {
    let mut evidence = CoreEvidence::Absent;
    visit_cyp2c19_entries(data, |entry| {
        evidence = evidence.clone().with(cyp2c19_entry_evidence(entry));
    });
    evidence
}

/// A partial PharmCAT call cannot corroborate an independent dosage.
pub(crate) fn cyp2c19_core_matches(data: &Value, copies: usize) -> bool {
    let mut found = false;
    let mut matches = true;
    visit_cyp2c19_entries(data, |entry| {
        found = true;
        matches &= cyp2c19_entry_evidence(entry) == CoreEvidence::Dosage(copies..=copies);
    });
    found && matches
}

/// Deduplicated canonical gene names declared directly on an entry via
/// `geneSymbol` and/or `gene` (never returns a placeholder like `"UNKNOWN"`).
fn distinct_own_gene_names(entry: &Value) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for name in own_gene_names(entry) {
        let canon = canonical_gene(name);
        if !canon.is_empty() && !out.contains(&canon) {
            out.push(canon);
        }
    }
    out
}

/// Collects canonical gene names referenced anywhere in a PharmCAT report
/// (`geneResults`, `genes`, and `drugs`), so ambiguous containers under ANY
/// source name (not just hardcoded source keys) are recognized structurally.
fn collect_report_known_genes(data: &Value) -> std::collections::BTreeSet<String> {
    use std::collections::BTreeSet;
    fn push_gene(out: &mut BTreeSet<String>, raw: &str) {
        let canon = canonical_gene(raw);
        if !canon.is_empty() && !is_gene_entry_key(raw) && !is_source_container_key(&canon) {
            out.insert(canon);
        }
    }
    fn walk_genes(v: &Value, out: &mut BTreeSet<String>, depth: usize) {
        if depth > 4 {
            return;
        }
        match v {
            Value::Object(map) => {
                for g in distinct_own_gene_names(v) {
                    push_gene(out, &g);
                }
                for (k, cv) in map {
                    if !is_gene_entry_key(k)
                        && !is_source_container_key(&canonical_gene(k))
                        && is_gene_entry_obj(cv)
                    {
                        push_gene(out, k);
                    }
                    walk_genes(cv, out, depth + 1);
                }
            }
            Value::Array(arr) => {
                for item in arr {
                    walk_genes(item, out, depth + 1);
                }
            }
            _ => {}
        }
    }
    let mut out = BTreeSet::new();
    let Value::Object(top) = data else {
        return out;
    };
    if let Some(Value::Array(results)) = top.get("geneResults") {
        for item in results {
            for g in distinct_own_gene_names(item) {
                push_gene(&mut out, &g);
            }
        }
    }
    if let Some(genes) = top.get("genes") {
        walk_genes(genes, &mut out, 0);
    }
    if let Some(Value::Object(drugs_by_src)) = top.get("drugs") {
        for drugs in drugs_by_src.values() {
            let Value::Object(drug_map) = drugs else {
                continue;
            };
            for drug in drug_map.values() {
                let Some(Value::Array(guidelines)) = field(drug, "guidelines") else {
                    continue;
                };
                for g in guidelines {
                    let Some(Value::Array(anns)) = field(g, "annotations") else {
                        continue;
                    };
                    for ann in anns {
                        if let Some(Value::Object(phenos)) = field(ann, "phenotypes") {
                            for k in phenos.keys() {
                                push_gene(&mut out, k);
                            }
                        }
                        if let Some(Value::Object(impls)) = field(ann, "implications") {
                            for k in impls.keys() {
                                push_gene(&mut out, k);
                            }
                        }
                        if let Some(Value::Array(gts)) = field(ann, "genotypes") {
                            for gt in gts {
                                if let Some(Value::Array(dips)) = field(gt, "diplotypes") {
                                    for d in dips {
                                        if let Some(Value::Str(gn)) = field(d, "gene") {
                                            push_gene(&mut out, gn);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    out
}

/// Each gene entry of a `genes` section, in any layout [`parse_genes`]
/// reads gene objects from: a map (3.x or 2.x) or a list.
fn visit_gene_entries(
    genes: &Value,
    known_genes: &std::collections::BTreeSet<String>,
    mut visit: impl FnMut(&str, &Value),
) {
    match genes {
        Value::Object(_) => visit_gene_objects(genes, known_genes, visit),
        Value::Array(entries) => {
            for entry in entries {
                visit_list_item(entry, known_genes, &mut visit, 0);
            }
        }
        _ => {}
    }
}

/// The two genes of a list entry that names one in `geneSymbol` and
/// another one in `gene` (`cyp2d6` is no other gene than `CYP2D6`). A list
/// entry has no key, so its own names are all that say which gene it is
/// of, and with two of them nothing says which. Such an entry is a call of
/// neither gene, as an entry of a map filed under one gene that names
/// another one is ([`visit_gene_objects`]). Every list layout reads it so:
/// with one field read before the other, the entry gave the first gene a
/// call that the second field denied.
fn two_gene_names(entry: &Value) -> Option<[&str; 2]> {
    match own_gene_names(entry).as_slice() {
        [symbol, gene] if !symbol.eq_ignore_ascii_case(gene) => Some([symbol, gene]),
        _ => None,
    }
}

/// The gene names an entry gives itself: `geneSymbol` and `gene`, each
/// without the spaces around it. A value that names nothing (`null`, a
/// text of spaces, a value that is no text) is no name, so it does not
/// stand in front of the other field.
fn own_gene_names(entry: &Value) -> Vec<&str> {
    ["geneSymbol", "gene"]
        .into_iter()
        .filter_map(|key| match field(entry, key) {
            Some(Value::Str(name)) => Some(strip(name, None)),
            _ => None,
        })
        .filter(|name| !name.is_empty())
        .collect()
}

/// The genes an entry names itself ([`own_gene_names`]) that are another
/// gene than `key`, the one the entry is filed under (`cyp2d6` is no other
/// gene than `CYP2D6`). PharmCAT files an entry under its own name, so a
/// name that differs is found only in a damaged report, and nothing says
/// which of the genes the entry is of. Both fields are read: with
/// `geneSymbol` read first, a `null` or a blank there hid another gene in
/// `gene`.
fn other_gene_names(key: &str, entry: &Value) -> Vec<String> {
    let mut others: Vec<String> = Vec::new();
    for name in own_gene_names(entry) {
        if !name.eq_ignore_ascii_case(key) && !others.iter().any(|o| o.eq_ignore_ascii_case(name)) {
            others.push(name.to_owned());
        }
    }
    others
}

/// Each named value of a `genes` map, in PharmCAT's 3.x layout (gene names
/// at the top) or its 2.x layout (gene names under each guidance source).
///
/// A name is read in the gene's one form ([`canonical_gene`]), so
/// `" CYP2D6 "` and `cyp2d6` are entries of CYP2D6. A name whose value is no gene entry (`"CYP2D6": null`, a text,
/// an object with no result in it) is visited too, with that value: the
/// report names the gene and gives no result for it, which is not the same
/// as a report that does not name it.
///
/// A key whose value is an object with no diplotype list can be a guidance
/// source of the 2.x layout or a gene with no result, and nothing in the
/// value says which: a gene entry with no result may hold other objects
/// (`"metadata": {}`), as a source section does. So the value is visited
/// both ways. It is an entry of the key, and each of its members is an
/// entry of the member's name. A name that is no gene (`CPIC`, `metadata`)
/// then gets an entry with no result, which lists no gene and meets no
/// other entry.
///
/// An entry filed under one gene that names another one in `geneSymbol`
/// or in `gene` is a call of none of them: one entry must never give two genes a call, which
/// is all a recommendation for the two together needs. Both names get an
/// entry with no result. Alone it lists no gene, and beside an entry that
/// calls one of the two it is a result that differs, in either order.
/// True when an object carries PharmCAT gene-report keys rather than acting as
/// a source container (`CPIC`, `DPWG`, ...) holding gene entries.
fn is_gene_entry_key(key: &str) -> bool {
    matches!(
        key,
        "sourceDiplotypes"
            | "recommendationDiplotypes"
            | "variants"
            | "variantsOfInterest"
            | "hasUndocumentedVariations"
            | "treatUndocumentedVariationsAsReference"
            | "callSource"
            | "geneSymbol"
            | "gene"
            | "messages"
            | "diplotype"
            | "phenotype"
            | "relatedDrugs"
    )
}

fn is_source_container_key(key: &str) -> bool {
    matches!(
        key.to_ascii_uppercase().as_str(),
        "CPIC" | "DPWG" | "FDA" | "FDALABEL" | "FDA_LABEL" | "PRO" | "CLINPGX" | "PHARMGKB"
    )
}

fn is_gene_entry_obj(entry: &Value) -> bool {
    let Value::Object(map) = entry else {
        return false;
    };
    map.keys().any(|k| is_gene_entry_key(k))
}

/// Unified layout classification for an object value under `genes[k]`, shared
/// between `visit_gene_objects` and `scan_report_undocumented` so source-level
/// metadata (such as `genes.CPIC.messages`) can never hide nested gene entries
/// or null/scalar children under a source container.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum GenesChildLayout {
    /// PharmCAT 3.x (or flag-only) gene entry object with no nested gene-shaped children.
    GeneEntry,
    /// PharmCAT 2.x source container (`genes.CPIC.{GENE}`) with no gene-entry keys on itself.
    SourceContainer,
    /// Ambiguous container holding gene-entry metadata keys beside nested gene-shaped
    /// children, or a known source container key carrying gene-entry metadata keys.
    AmbiguousContainer,
}

fn value_has_known_gene_child(
    value: &Value,
    known_genes: &std::collections::BTreeSet<String>,
) -> bool {
    let Value::Object(map) = value else {
        return false;
    };
    map.keys()
        .any(|ck| !is_gene_entry_key(ck) && known_genes.contains(&canonical_gene(ck)))
}

/// The depth to which a report's objects and lists are searched for gene
/// entries. What lies deeper is not read, and [`parse_genes`] then gives no
/// call of the report ([`Parsed::TooDeep`]).
const WALK_DEPTH: usize = 4;

/// The lists of a gene entry whose items name their gene too: its diplotypes
/// and its variants. The items are no gene entries.
fn is_gene_payload_list(key: &str) -> bool {
    matches!(
        key,
        "sourceDiplotypes"
            | "recommendationDiplotypes"
            | "matcherComponentHaplotypes"
            | "variants"
            | "variantsOfInterest"
    )
}

/// True when gene entries lie below `value`, directly or inside further
/// objects and lists (`genes.CPIC.wrapper.TPMT`). A gene entry holds none, so
/// its place in the report is then not one that PharmCAT writes. True also when
/// `value` goes deeper than the search does: nothing is known of what is there.
fn holds_gene_entries(value: &Value, known_genes: &std::collections::BTreeSet<String>) -> bool {
    holds_entries_below(value, known_genes, 0)
}

fn holds_entries_below(
    value: &Value,
    known_genes: &std::collections::BTreeSet<String>,
    depth: usize,
) -> bool {
    let Value::Object(map) = value else {
        return false;
    };
    if depth > WALK_DEPTH {
        return !map.is_empty();
    }
    value_has_known_gene_child(value, known_genes)
        || map
            .iter()
            .any(|(key, child)| child_holds_entries(key, child, known_genes, depth))
}

/// Whether the member `key` of an object is a gene entry, or holds one where
/// PharmCAT writes none.
fn child_holds_entries(
    key: &str,
    child: &Value,
    known_genes: &std::collections::BTreeSet<String>,
    depth: usize,
) -> bool {
    match child {
        Value::Object(_) => {
            is_gene_entry_obj(child) || holds_entries_below(child, known_genes, depth + 1)
        }
        Value::Array(_) if is_gene_payload_list(key) => false,
        Value::Array(items) => items
            .iter()
            .any(|item| item_holds_entries(key, item, known_genes, depth)),
        _ => false,
    }
}

/// [`child_holds_entries`] for one item of the list `key`.
fn item_holds_entries(
    key: &str,
    item: &Value,
    known_genes: &std::collections::BTreeSet<String>,
    depth: usize,
) -> bool {
    match item {
        // A message of PharmCAT names a gene in the rule that it matches.
        Value::Object(message) if key == "messages" => {
            is_gene_entry_obj(item)
                || message.iter().any(|(name, child)| {
                    name != "matches"
                        && (!is_gene_entry_key(name) && known_genes.contains(&canonical_gene(name))
                            || child_holds_entries(name, child, known_genes, depth + 1))
                })
        }
        Value::Object(_) => {
            is_gene_entry_obj(item) || holds_entries_below(item, known_genes, depth + 1)
        }
        Value::Array(items) => {
            depth >= WALK_DEPTH
                || items
                    .iter()
                    .any(|item| item_holds_entries(key, item, known_genes, depth + 1))
        }
        _ => false,
    }
}

fn classify_genes_child(
    key: &str,
    value: &Value,
    known_genes: &std::collections::BTreeSet<String>,
) -> Option<GenesChildLayout> {
    if !matches!(value, Value::Object(_)) {
        return None;
    }
    let looks_gene = is_gene_entry_obj(value);
    if !looks_gene {
        return Some(GenesChildLayout::SourceContainer);
    }
    if holds_gene_entries(value, known_genes) || is_source_container_key(key) {
        Some(GenesChildLayout::AmbiguousContainer)
    } else {
        Some(GenesChildLayout::GeneEntry)
    }
}

fn entry_of(key: &str, value: &Value, visit: &mut impl FnMut(&str, &Value)) {
    let others = other_gene_names(key, value);
    if others.is_empty() {
        visit(key, value);
    } else {
        visit(key, &Value::Null);
        for other in &others {
            visit(&canonical_gene(other), &Value::Null);
        }
    }
}

/// Visits one element of a `genes` array or source-level array (`genes.<SRC>: [...]`),
/// handling legitimate directly named entries, conflicting dual-named entries, and
/// unnamed wrappers holding nested gene entries or null/scalar/array children.
fn visit_list_item(
    entry: &Value,
    known_genes: &std::collections::BTreeSet<String>,
    visit: &mut impl FnMut(&str, &Value),
    depth: usize,
) {
    if depth > WALK_DEPTH {
        return;
    }
    if let Value::Array(items) = entry {
        for item in items {
            visit_list_item(item, known_genes, visit, depth + 1);
        }
        return;
    }
    let Value::Object(map) = entry else {
        return;
    };
    let own = distinct_own_gene_names(entry);
    let holds_entries = holds_gene_entries(entry, known_genes);
    match own.as_slice() {
        [single] if !holds_entries => {
            visit(single, entry);
        }
        [single] => {
            visit(single, entry);
            visit_nested_children(entry, false, known_genes, visit, depth + 1);
        }
        many if many.len() > 1 => {
            for g in many {
                visit(g, &Value::Null);
            }
            visit_nested_children(entry, false, known_genes, visit, depth + 1);
        }
        _ => {
            // Never synthesize a placeholder "UNKNOWN" call from a list item
            // that lacks a nonblank `geneSymbol`/`gene`. Keep inspecting any
            // nested wrapper children so wrapped holds/conflicts still surface.
            let has_non_meta = map.keys().any(|ck| !is_gene_entry_key(ck));
            if holds_entries || has_non_meta {
                visit_nested_children(entry, true, known_genes, visit, depth + 1);
            }
        }
    }
}

fn visit_nested_children(
    obj: &Value,
    treat_as_source: bool,
    known_genes: &std::collections::BTreeSet<String>,
    visit: &mut impl FnMut(&str, &Value),
    depth: usize,
) {
    if depth > WALK_DEPTH {
        return;
    }
    let Value::Object(map) = obj else {
        return;
    };
    for (gene, gv) in map {
        let gkey = canonical_gene(gene);
        let is_known_slot = !is_gene_entry_key(gene) && known_genes.contains(&gkey);
        let holds_entries = holds_gene_entries(gv, known_genes);
        let is_slot = child_holds_entries(gene, gv, known_genes, 0)
            || (treat_as_source && !is_gene_entry_key(gene))
            || is_known_slot;
        if !is_slot {
            continue;
        }
        match gv {
            Value::Object(_) => {
                entry_of(&gkey, gv, visit);
                if holds_entries {
                    visit_nested_children(
                        gv,
                        is_source_container_key(&gkey) || !is_gene_entry_obj(gv),
                        known_genes,
                        visit,
                        depth + 1,
                    );
                }
            }
            Value::Array(sub) => {
                visit(&gkey, &Value::Null);
                for item in sub {
                    visit_list_item(item, known_genes, visit, depth + 1);
                }
            }
            _ => {
                entry_of(&gkey, gv, visit);
            }
        }
    }
}

fn visit_gene_objects(
    genes: &Value,
    known_genes: &std::collections::BTreeSet<String>,
    mut visit: impl FnMut(&str, &Value),
) {
    let Value::Object(genes) = genes else { return };
    for (key, value) in genes {
        // The key under the gene's one name ([`canonical_gene`]).
        let key = &canonical_gene(key);
        match value {
            Value::Object(entry) => match classify_genes_child(key, value, known_genes).unwrap() {
                GenesChildLayout::GeneEntry => {
                    // PharmCAT 3.x (or flag-only gene object): the key names the gene.
                    entry_of(key, value, &mut visit);
                }
                GenesChildLayout::SourceContainer => {
                    // PharmCAT 2.x: the key names the guidance source (or an empty object).
                    entry_of(key, value, &mut visit);
                    for (gene, gv) in entry {
                        let gkey = canonical_gene(gene);
                        if let Value::Array(sub) = gv {
                            visit(&gkey, &Value::Null);
                            for item in sub {
                                visit_list_item(item, known_genes, &mut visit, 1);
                            }
                        } else {
                            entry_of(&gkey, gv, &mut visit);
                            if holds_gene_entries(gv, known_genes) {
                                visit_nested_children(
                                    gv,
                                    !is_gene_entry_obj(gv),
                                    known_genes,
                                    &mut visit,
                                    1,
                                );
                            }
                        }
                    }
                }
                GenesChildLayout::AmbiguousContainer => {
                    // Inspect outer entry when not a known source key; when a known
                    // source key directly names a gene in `geneSymbol`/`gene`, pass each
                    // named gene as empty so a clean `geneResults` sibling cannot stand.
                    // Also inspect nested gene-shaped, known-gene, and source children.
                    let src_key = is_source_container_key(key);
                    if src_key {
                        for named in distinct_own_gene_names(value) {
                            visit(&named, &Value::Null);
                        }
                    } else {
                        entry_of(key, value, &mut visit);
                    }
                    visit_nested_children(value, src_key, known_genes, &mut visit, 1);
                }
            },
            Value::Array(entries) => {
                // Source container whose value is a list of gene entries.
                for entry in entries {
                    visit_list_item(entry, known_genes, &mut visit, 0);
                }
            }
            _ => entry_of(key, value, &mut visit),
        }
    }
}

/// Extracts undocumented-variation evidence from one PharmCAT gene entry object
/// and validates evidence field types (`hasUndocumentedVariations`,
/// `treatUndocumentedVariationsAsReference`, `variants`, `messages`).
/// Returns `(flagged, sites, malformed)`. Keeps `variantsOfInterest` strictly
/// separate from defining `variants`.
fn entry_undocumented_evidence(entry: &Value) -> (bool, Vec<String>, bool) {
    if !matches!(entry, Value::Object(_)) {
        return (false, Vec::new(), true);
    }
    let source = CallSource::of(entry);
    let mut malformed = false;
    let gene_flag = match field(entry, "hasUndocumentedVariations") {
        None => false,
        Some(Value::Bool(b)) => *b,
        Some(_) => {
            malformed = true;
            false
        }
    };
    if let Some(v) = field(entry, "treatUndocumentedVariationsAsReference")
        && !matches!(v, Value::Bool(_))
    {
        malformed = true;
    }
    let mut sites = Vec::new();
    match field(entry, "variants") {
        None => {}
        Some(Value::Array(arr)) => {
            for v in arr {
                if !matches!(v, Value::Object(_)) {
                    malformed = true;
                    continue;
                }
                match field(v, "hasUndocumentedVariations") {
                    None | Some(Value::Bool(false)) => {}
                    Some(Value::Bool(true)) => {
                        let label = truthy_field(v, "dbSnpId")
                            .map(text)
                            .or_else(|| {
                                truthy_field(v, "position").map(|pos| {
                                    match truthy_field(v, "chromosome") {
                                        Some(chr) => format!("{}:{}", text(chr), text(pos)),
                                        None => text(pos),
                                    }
                                })
                            })
                            .unwrap_or_else(|| "position".to_owned());
                        if !sites.contains(&label) {
                            sites.push(label);
                        }
                    }
                    Some(_) => malformed = true,
                }
            }
        }
        Some(_) => malformed = true,
    }
    if let Some(v) = field(entry, "messages")
        && !matches!(v, Value::Array(_))
    {
        malformed = true;
    }
    if gene_flag {
        return (true, sites, malformed);
    }
    if malformed {
        // Malformed structured evidence cannot prove the gene clean: hold the
        // gene in step 27 and reject the report for collector proof/HTML.
        return (true, sites, true);
    }
    if source != CallSource::Outside {
        if !sites.is_empty() {
            return (true, sites, false);
        }
        let no_structured = field(entry, "hasUndocumentedVariations").is_none()
            && field(entry, "treatUndocumentedVariationsAsReference").is_none();
        if no_structured {
            for m in list(entry, "messages") {
                let msg = truthy_field(m, "message")
                    .or(Some(m))
                    .map(text)
                    .unwrap_or_default()
                    .to_ascii_lowercase();
                if msg.contains("replaced with reference") || msg.contains("undocumented variation")
                {
                    return (true, sites, false);
                }
            }
        }
    }
    (false, Vec::new(), false)
}

/// Scans all layouts (`genes` in all 4 shapes + `geneResults`) for undocumented
/// variation evidence per canonical gene, and tracks any malformed/null/contradictory
/// gene entries for strict collector validation.
struct UndocScan {
    undoc: std::collections::BTreeMap<String, std::collections::BTreeSet<String>>,
    /// Unique `CallSource` seen per canonical gene across all layouts; `None`
    /// if entries disagreed on `callSource`. Preserves `OUTSIDE` provenance
    /// even for flag-only entries lacking `sourceDiplotypes`.
    sources: std::collections::BTreeMap<String, Option<CallSource>>,
    /// Canonical genes where at least one scanned entry declared `callSource: OUTSIDE`.
    saw_outside: std::collections::BTreeSet<String>,
    malformed: bool,
    /// The report goes deeper than the scan does ([`WALK_DEPTH`]).
    too_deep: bool,
}

fn scan_report_undocumented(data: &Value) -> UndocScan {
    use std::collections::{BTreeMap, BTreeSet};
    struct Acc {
        undoc: BTreeMap<String, BTreeSet<String>>,
        sources: BTreeMap<String, Option<CallSource>>,
        saw_outside: BTreeSet<String>,
        malformed: bool,
        too_deep: bool,
    }
    impl Acc {
        fn record(&mut self, gene: String, entry: &Value) -> bool {
            if gene.is_empty() {
                return false;
            }
            let src = CallSource::of(entry);
            if src == CallSource::Outside {
                self.saw_outside.insert(gene.clone());
            }
            self.sources
                .entry(gene.clone())
                .and_modify(|prev| {
                    if *prev != Some(src) {
                        *prev = None;
                    }
                })
                .or_insert(Some(src));
            let (flagged, sites, entry_malformed) = entry_undocumented_evidence(entry);
            if flagged {
                self.undoc.entry(gene).or_default().extend(sites);
            }
            !entry_malformed
        }

        fn scan_nested(
            &mut self,
            obj: &Value,
            treat_as_source: bool,
            known_genes: &BTreeSet<String>,
            depth: usize,
        ) {
            if depth > WALK_DEPTH {
                self.malformed = true;
                self.too_deep = true;
                return;
            }
            let Value::Object(map) = obj else {
                return;
            };
            for (gk, gv) in map {
                let gkey = canonical_gene(gk);
                let is_known_slot = !is_gene_entry_key(gk) && known_genes.contains(&gkey);
                let holds_entries = holds_gene_entries(gv, known_genes);
                let is_slot = child_holds_entries(gk, gv, known_genes, 0)
                    || (treat_as_source && !is_gene_entry_key(gk))
                    || is_known_slot;
                if !is_slot {
                    continue;
                }
                match gv {
                    Value::Object(_) => {
                        let own = distinct_own_gene_names(gv);
                        let src_child = is_source_container_key(&gkey);
                        if src_child {
                            self.malformed = true;
                            if own.len() == 1 {
                                let _ = self.record(own[0].clone(), gv);
                            }
                        } else if other_gene_names(&gkey, gv).is_empty() {
                            if !self.record(gkey.clone(), gv) {
                                self.malformed = true;
                            }
                        } else {
                            self.malformed = true;
                            if own.len() == 1 {
                                let _ = self.record(own[0].clone(), gv);
                            }
                        }
                        if holds_entries {
                            self.malformed = true;
                            let as_source = src_child || !is_gene_entry_obj(gv);
                            self.scan_nested(gv, as_source, known_genes, depth + 1);
                        }
                    }
                    Value::Array(sub) => {
                        self.malformed = true;
                        for item in sub {
                            self.scan_list_item(item, known_genes, depth + 1);
                        }
                    }
                    _ => {
                        self.malformed = true;
                    }
                }
            }
        }

        fn scan_list_item(&mut self, item: &Value, known_genes: &BTreeSet<String>, depth: usize) {
            if depth > WALK_DEPTH {
                self.malformed = true;
                self.too_deep = true;
                return;
            }
            if let Value::Array(items) = item {
                self.malformed = true;
                for item in items {
                    self.scan_list_item(item, known_genes, depth + 1);
                }
                return;
            }
            if !matches!(item, Value::Object(_)) {
                self.malformed = true;
                return;
            }
            let own = distinct_own_gene_names(item);
            let holds_entries = holds_gene_entries(item, known_genes);
            match own.as_slice() {
                [single] if !holds_entries => {
                    if !self.record(single.clone(), item) {
                        self.malformed = true;
                    }
                }
                [single] => {
                    self.malformed = true;
                    let _ = self.record(single.clone(), item);
                    self.scan_nested(item, false, known_genes, depth + 1);
                }
                many if many.len() > 1 => {
                    self.malformed = true;
                    self.scan_nested(item, false, known_genes, depth + 1);
                }
                _ => {
                    // Missing or blank geneSymbol/gene: never accept an "UNKNOWN" placeholder.
                    self.malformed = true;
                    self.scan_nested(item, true, known_genes, depth + 1);
                }
            }
        }
    }

    let mut acc = Acc {
        undoc: BTreeMap::new(),
        sources: BTreeMap::new(),
        saw_outside: BTreeSet::new(),
        malformed: false,
        too_deep: false,
    };
    let Value::Object(top) = data else {
        acc.malformed = true;
        return UndocScan {
            undoc: acc.undoc,
            sources: acc.sources,
            saw_outside: acc.saw_outside,
            malformed: acc.malformed,
            too_deep: acc.too_deep,
        };
    };
    let known_genes = collect_report_known_genes(data);
    if let Some(genes) = top.get("genes") {
        match genes {
            Value::Object(map) => {
                for (k, v) in map {
                    let key = canonical_gene(k);
                    match v {
                        Value::Object(inner) => {
                            match classify_genes_child(&key, v, &known_genes).unwrap() {
                                GenesChildLayout::GeneEntry => {
                                    let own = distinct_own_gene_names(v);
                                    if !other_gene_names(&key, v).is_empty() {
                                        acc.malformed = true;
                                        if own.len() == 1 {
                                            let _ = acc.record(own[0].clone(), v);
                                        }
                                    } else if !acc.record(key, v) {
                                        acc.malformed = true;
                                    }
                                }
                                GenesChildLayout::SourceContainer => {
                                    for (gk, gv) in inner {
                                        let gkey = canonical_gene(gk);
                                        match gv {
                                            Value::Object(_) => {
                                                let own = distinct_own_gene_names(gv);
                                                if !other_gene_names(&gkey, gv).is_empty() {
                                                    acc.malformed = true;
                                                    if own.len() == 1 {
                                                        let _ = acc.record(own[0].clone(), gv);
                                                    }
                                                } else if !acc.record(gkey, gv) {
                                                    acc.malformed = true;
                                                }
                                                if holds_gene_entries(gv, &known_genes) {
                                                    acc.malformed = true;
                                                    acc.scan_nested(
                                                        gv,
                                                        !is_gene_entry_obj(gv),
                                                        &known_genes,
                                                        1,
                                                    );
                                                }
                                            }
                                            Value::Array(sub) => {
                                                acc.malformed = true;
                                                for item in sub {
                                                    acc.scan_list_item(item, &known_genes, 1);
                                                }
                                            }
                                            _ => acc.malformed = true,
                                        }
                                    }
                                }
                                GenesChildLayout::AmbiguousContainer => {
                                    acc.malformed = true;
                                    let src_key = is_source_container_key(&key);
                                    let own = distinct_own_gene_names(v);
                                    if src_key {
                                        // Source object directly naming a single gene (e.g.
                                        // `genes.CPIC = {"geneSymbol":"TPMT",...}`): retain
                                        // its undocumented evidence for the hold.
                                        if own.len() == 1 {
                                            let _ = acc.record(own[0].clone(), v);
                                        }
                                    } else if other_gene_names(&key, v).is_empty() {
                                        let _ = acc.record(key.clone(), v);
                                    } else if own.len() == 1 {
                                        let _ = acc.record(own[0].clone(), v);
                                    }
                                    acc.scan_nested(v, src_key, &known_genes, 1);
                                }
                            }
                        }
                        Value::Array(arr) => {
                            for item in arr {
                                acc.scan_list_item(item, &known_genes, 0);
                            }
                        }
                        _ => acc.malformed = true,
                    }
                }
            }
            Value::Array(arr) => {
                for item in arr {
                    acc.scan_list_item(item, &known_genes, 0);
                }
            }
            _ => acc.malformed = true,
        }
    }
    if let Some(results) = top.get("geneResults") {
        match results {
            Value::Array(arr) => {
                for item in arr {
                    acc.scan_list_item(item, &known_genes, 0);
                }
            }
            _ => acc.malformed = true,
        }
    }
    UndocScan {
        undoc: acc.undoc,
        sources: acc.sources,
        saw_outside: acc.saw_outside,
        malformed: acc.malformed,
        too_deep: acc.too_deep,
    }
}

/// The pinned PharmCAT 3.4.0 translation lists `*2` as the only named
/// CYP2C19 allele carrying rs4244285-A. Check the reported haplotypes,
/// regardless of which phenotype PharmCAT assigned.
fn explains_cyp2c19_core(dip: Option<&Value>, label: &str, dosage: &RangeInclusive<usize>) -> bool {
    let names = ["allele1", "allele2"].map(|key| {
        match dip
            .and_then(|d| field(d, key))
            .and_then(|allele| field(allele, "name"))
        {
            Some(Value::Str(name)) => Some(name.as_str()),
            _ => None,
        }
    });
    let (first, second) = match names {
        [Some(a), Some(b)] => (a, b),
        [None, None] => match label.split_once(['/', '|']) {
            Some(names) => names,
            None => return false,
        },
        _ => return false,
    };
    let names = [strip(first, None), strip(second, None)];
    let copies = names.iter().filter(|name| **name == "*2").count();
    names
        .iter()
        .all(|name| !unnamed_allele(name) && !name.contains(['/', '|', ';']))
        && *dosage == (copies..=copies)
}

/// Read the diplotype array, using the scalar fields as a fallback for list
/// entries. Hold CYP2C19 when the observed dosage conflicts or does not
/// establish the copy count required by its diplotypes.
fn diplotype_call(
    name: String,
    g: &Value,
    core: &CoreEvidence,
    allow_scalar: bool,
    held_call: &mut Option<GeneCall>,
) -> Option<GeneCall> {
    if !matches!(g, Value::Object(_)) {
        return None;
    }
    let source =
        truthy_field(g, "sourceDiplotypes").or_else(|| truthy_field(g, "recommendationDiplotypes"));
    let (dips, malformed): (Vec<&Value>, usize) = match source {
        Some(Value::Array(a)) => {
            let dips: Vec<&Value> = a.iter().filter(|d| matches!(d, Value::Object(_))).collect();
            let malformed = a.len() - dips.len();
            (dips, malformed)
        }
        _ => (Vec::new(), 0),
    };
    let mut parsed: Vec<_> = dips.iter().map(|d| one_diplotype(d)).collect();
    // An entry of the list that is no diplotype object (`null`, a text) is
    // a possible diplotype that cannot be read: it stands in the list as
    // one that is no call, after the ones that can be read, so it leaves
    // the gene with no result as an empty object does.
    parsed.extend(std::iter::repeat_n(
        ("?".to_owned(), UNRESOLVED_DIPLOTYPE.to_owned(), false),
        malformed,
    ));
    // A called VKORC1 that PharmCAT gave no phenotype takes its -1639
    // genotype, which the non-normal rule reads.
    let mut derived = false;
    if name == "VKORC1" {
        for (label, phenotype, called) in &mut parsed {
            if *called
                && phenotype == "no phenotype assigned"
                && let Some(p) = vkorc1_phenotype(label)
            {
                *phenotype = p;
                derived = true;
            }
        }
    }
    if allow_scalar && parsed.is_empty() {
        let label = field(g, "diplotype").map_or_else(|| "N/A".to_owned(), text);
        let phenotype = field(g, "phenotype").map_or_else(|| "N/A".to_owned(), text);
        if label != "N/A" || phenotype != "N/A" {
            let called = label != "N/A" && label != "Unknown/Unknown";
            parsed.push((label, phenotype, called));
        }
    }
    // The allele names of a diplotype are asked too, of every gene: a
    // label that reads as a call must not stand over names that say
    // another thing. A gene of step 36 needs names that are a call of it,
    // and any gene needs names that are the alleles of the label
    // ([`names_contradict_label`]).
    let named_unresolved = dips.iter().any(|dip| {
        let names = allele_names(dip);
        !names.is_empty()
            && ((STEP36_GENES.contains(&name.as_str()) && !resolved_call(&name, &names.join("/")))
                || names_contradict_label(&name, dip, &names))
    });
    withhold_unresolved(&name, &mut parsed, named_unresolved);
    let needs_review = cyp2c19_needs_review(&name, core, &parsed, &dips);

    let source = build_gene_call(name, g, &dips, parsed).map(|mut c| {
        if derived {
            c.note = Some(VKORC1_DERIVED_NOTE);
        }
        c
    });
    if needs_review {
        // Keep the first held source that named a diplotype, even if an
        // earlier entry supplied only marker evidence.
        if held_call.is_none() {
            *held_call = source.filter(|call| call.called && !call.ambiguous());
        }
        Some(cyp2c19_review_call())
    } else {
        source
    }
}

/// Whether the report's own marker evidence holds a CYP2C19 entry for
/// review: the bases read at rs4244285 across the report conflict, or
/// they show a dosage that the entry's diplotypes (`parsed`, with the
/// diplotype objects `dips` when the layout has them) do not explain.
/// Every layout asks this one rule of its entries, a scalar entry of
/// `geneResults` as an entry of `genes`.
fn cyp2c19_needs_review(
    name: &str,
    core: &CoreEvidence,
    parsed: &[(String, String, bool)],
    dips: &[&Value],
) -> bool {
    name == "CYP2C19"
        && match core {
            CoreEvidence::Absent => false,
            CoreEvidence::Conflict => true,
            CoreEvidence::Dosage(dosage) => {
                // A complete G/G read shows no A copy, so a no-call leaves
                // nothing unexplained: it stays an ordinary no-call.
                let zero = *dosage == (0..=0);
                (parsed.is_empty() && !zero)
                    || parsed
                        .iter()
                        .enumerate()
                        .any(|(index, (label, _, called))| {
                            if *called {
                                !explains_cyp2c19_core(dips.get(index).copied(), label, dosage)
                            } else {
                                !zero
                            }
                        })
            }
        }
}

/// Whether the allele names of a diplotype object say another thing than
/// its `label`. Two things are asked, and each is one a label cannot
/// answer for the names:
///
/// - The label must show as many alleles that name none
///   ([`unnamed_allele`]) as the names do. A label of `*1/*1` over the
///   names `*1` and `Unknown` hides an allele PharmCAT could not name.
/// - A name is one allele. A star allele name with a `/` or a `|` in it
///   (`*1/*1` as the name of one allele) is a diplotype in the place of an
///   allele, so the names do not say what the label says.
/// - When the label and the names are all star alleles, they must be as
///   many, and the same alleles, in either order. A label of `*4/*4` over
///   `*1` and `*1` is a damaged entry: nothing says which of the two is
///   the result. For CYP2D6, two names that spell the two haplotypes of
///   the label in another way (`*36x2+*10` and `*36+*36+*10`) are the
///   same alleles, by the comparator step 36 compares its callers with.
///
/// PharmCAT does not always write the label from the names (CFTR's
/// `Reference/Reference` stands over two long allele names), so a label
/// in other words than its names is no contradiction. A diplotype without
/// a label or without a name has nothing to compare.
fn names_contradict_label(gene: &str, dip: &Value, names: &[String]) -> bool {
    let Some(label) = truthy_field(dip, "label").map(text) else {
        return false;
    };
    if names.is_empty() {
        return false;
    }
    let unnamed = |alleles: &[String]| alleles.iter().filter(|a| unnamed_allele(a)).count();
    let shown = label_alleles(&label);
    if unnamed(&shown) != unnamed(names) {
        return true;
    }
    let named: Vec<String> = names.iter().map(|n| strip(n, None).to_owned()).collect();
    let star = |allele: &String| allele.starts_with('*');
    if named
        .iter()
        .any(|n| star(n) && !unnamed_allele(n) && n.contains(['/', '|']))
    {
        return true;
    }
    if !(shown.iter().all(star) && named.iter().all(star)) {
        return false;
    }
    if shown.len() != named.len() {
        return true;
    }
    let sorted = |alleles: &[String]| {
        let mut alleles = alleles.to_vec();
        alleles.sort();
        alleles
    };
    if sorted(&shown) == sorted(&named) {
        return false;
    }
    // Two haplotypes, each given on its own, in two spellings of their
    // repeated copies. The slots are joined only here, after the count.
    !(gene == "CYP2D6"
        && shown.len() == 2
        && og_steps::pgx_rules::same_diplotype(&shown.join("/"), &named.join("/")))
}

/// Makes every diplotype of a gene no call when one of them that reads as
/// a call is no resolved call ([`resolved_call`]), when `named_unresolved`
/// says that the allele names of one are none or speak against its label,
/// or when one of them is a call and another one is none. The diplotypes
/// of one entry are one result, so one of them that cannot be read leaves
/// none to stand for the gene. Every one of them is asked, whatever its
/// place in the list, so the result is the same in any order.
fn withhold_unresolved(gene: &str, parsed: &mut [(String, String, bool)], named_unresolved: bool) {
    let called = parsed.iter().any(|(_, _, called)| *called);
    let uncalled = parsed.iter().any(|(_, _, called)| !*called);
    if (called && (named_unresolved || uncalled))
        || parsed
            .iter()
            .any(|(label, _, called)| *called && !resolved_call(gene, label))
    {
        for (_, phenotype, called) in parsed.iter_mut() {
            *called = false;
            *phenotype = UNRESOLVED_DIPLOTYPE.to_owned();
        }
    }
}

fn build_gene_call(
    name: String,
    g: &Value,
    dips: &[&Value],
    parsed: Vec<(String, String, bool)>,
) -> Option<GeneCall> {
    let (first_label, first_phenotype, called) = parsed.first()?.clone();
    if dips.is_empty() {
        let mut call = GeneCall::single(name, first_label, first_phenotype, called);
        provenance(&mut call, g);
        return Some(call);
    }
    let mut phenotypes: Vec<String> = Vec::new();
    for (_, p, _) in &parsed {
        if !phenotypes.contains(p) {
            phenotypes.push(p.clone());
        }
    }
    let mut label = first_label;
    let mut phenotype = first_phenotype;
    if parsed.len() > 1 {
        label = format!("{label} (1 of {} possible)", parsed.len());
        if phenotypes.len() > 1 {
            let more = if phenotypes.len() > 5 { ", ..." } else { "" };
            phenotype = format!(
                "ambiguous: one of {}{more}",
                phenotypes[..phenotypes.len().min(5)].join(", ")
            );
        }
    }
    let source = CallSource::of(g);
    let outside = source == CallSource::Outside;
    // An outside call reads no position; PharmCAT marks none of its
    // positions missing either.
    let unread = if called && !outside {
        unread_positions(g)
    } else {
        Vec::new()
    };
    Some(GeneCall {
        gene: name,
        outside,
        source,
        unread,
        diplotype: label,
        phenotype,
        called,
        labels: parsed.into_iter().map(|p| p.0).collect(),
        phenotypes,
        note: None,
        scores: dips
            .iter()
            .map(|d| field(d, "activityScore").and_then(score))
            .collect(),
        undocumented: false,
        undocumented_sites: Vec::new(),
    })
}

/// Where a call written in a layout without a diplotype list came from, and
/// which of its positions were not read: the same two facts the list layout
/// gives ([`build_gene_call`]). Without them an outside call of step 36 would
/// read as PharmCAT's own, and a call that may hide an allele as complete.
fn provenance(call: &mut GeneCall, g: &Value) {
    call.source = CallSource::of(g);
    call.outside = call.source == CallSource::Outside;
    // The entry's own activity score, when it gives one: the score of its
    // one diplotype, as a diplotype of the list layout carries it.
    if let Some(score) = field(g, "activityScore").and_then(score) {
        call.scores = vec![Some(score)];
    }
    // An outside call reads no position; PharmCAT marks none of its
    // positions missing either.
    if call.called && !call.outside {
        call.unread = unread_positions(g);
    }
}

/// What [`parse_genes`] found.
#[derive(Debug, Clone, PartialEq)]
pub enum Parsed {
    /// The gene calls, one per gene, in the report's order.
    Ok(Vec<GeneCall>),
    /// A gene section in a known layout, but no gene diplotype in it.
    Empty,
    /// No gene section in any known layout.
    UnknownFormat,
    /// Objects or lists nested deeper than the search for gene entries goes.
    /// An entry there could speak against any call, so there is none.
    TooDeep,
}

/// The gene calls of a report.
pub fn parse_genes(data: &Value) -> Parsed {
    parse_genes_with_core_hold(data).0
}

/// The reconciled calls and, when available, the source CYP2C19 diplotype
/// that PharmCAT's own marker evidence held for review.
pub(crate) fn parse_genes_with_core_hold(data: &Value) -> (Parsed, Option<GeneCall>) {
    let Value::Object(top) = data else {
        return (Parsed::UnknownFormat, None);
    };
    let mut calls = Vec::new();
    // The genes of entries that give no diplotype at all.
    let mut empty: Vec<String> = Vec::new();
    let mut held_call = None;
    let core = cyp2c19_report_evidence(data);
    let known_genes = collect_report_known_genes(data);
    let scan = scan_report_undocumented(data);
    if scan.too_deep {
        return (Parsed::TooDeep, None);
    }
    let undoc_by_gene = scan.undoc;
    let undoc_sources = scan.sources;
    let undoc_saw_outside = scan.saw_outside;
    // Every collection the report holds is read, and their entries are
    // reconciled together below: a report with a `genes` section and a
    // `geneResults` list is one report, so an entry of one that differs
    // from an entry of the other leaves the gene with no result. With
    // `geneResults` read only when there was no `genes`, a call in `genes`
    // stood beside a `geneResults` entry that spoke against it.
    let mut known = false;
    match top.get("genes") {
        Some(genes @ Value::Object(_)) => {
            known = true;
            visit_gene_objects(genes, &known_genes, |name, value| {
                match diplotype_call(name.to_owned(), value, &core, false, &mut held_call) {
                    Some(call) => calls.push(call),
                    None => empty.push(name.to_owned()),
                }
            });
        }
        Some(Value::Array(entries)) => {
            known = true;
            for entry in entries {
                visit_list_item(
                    entry,
                    &known_genes,
                    &mut |name, value| match diplotype_call(
                        name.to_owned(),
                        value,
                        &core,
                        true,
                        &mut held_call,
                    ) {
                        Some(call) => calls.push(call),
                        None => empty.push(name.to_owned()),
                    },
                    0,
                );
            }
        }
        _ => {}
    }
    if let Some(Value::Array(results)) = top.get("geneResults") {
        known = true;
        for gr in results.iter().filter(|g| matches!(g, Value::Object(_))) {
            if let Some(names) = two_gene_names(gr) {
                empty.extend(names.map(canonical_gene));
                continue;
            }
            if distinct_own_gene_names(gr).is_empty() {
                // Never construct a placeholder "UNKNOWN" call from an unnamed
                // `geneResults` item; still inspect any wrapped nested children.
                if holds_gene_entries(gr, &known_genes) {
                    visit_nested_children(
                        gr,
                        true,
                        &known_genes,
                        &mut |name, _| empty.push(name.to_owned()),
                        1,
                    );
                }
                continue;
            }
            let get = |k: &str, d: &str| field(gr, k).map_or_else(|| d.to_owned(), text);
            let name = result_gene_name(gr);
            let dl = get("diplotype", "N/A");
            let called = dl != "N/A" && dl != "Unknown/Unknown";
            let mut parsed = vec![(dl, get("phenotype", "N/A"), called)];
            withhold_unresolved(&name, &mut parsed, false);
            // The same marker check an entry of `genes` gets.
            let needs_review = cyp2c19_needs_review(&name, &core, &parsed, &[]);
            let (dl, phenotype, called) = parsed.remove(0);
            let mut call = GeneCall::single(name, dl, phenotype, called);
            provenance(&mut call, gr);
            if needs_review {
                if held_call.is_none() && call.called {
                    held_call = Some(call);
                }
                calls.push(cyp2c19_review_call());
            } else {
                calls.push(call);
            }
        }
    }
    if !known {
        return (Parsed::UnknownFormat, None);
    }
    // Every entry of a gene is read before one stands for it, so the result
    // does not depend on their order. A CYP2C19 entry that holds the gene
    // for review holds it wherever it is: an entry without the position
    // read must not hide another entry's unexplained A. Entries that differ
    // (in source, call, diplotypes, phenotypes or positions not read) leave
    // the gene with no result: neither can be chosen over the other.
    let review = |c: &GeneCall| c.gene == "CYP2C19" && !c.called && c.phenotype == CYP2C19_REVIEW;
    let mut out: Vec<GeneCall> = Vec::with_capacity(calls.len());
    let mut differ: Vec<String> = Vec::new();
    for c in calls {
        match out
            .iter_mut()
            .find(|o| o.gene.eq_ignore_ascii_case(&c.gene))
        {
            None => out.push(c),
            Some(o) if review(&c) && !review(o) => *o = c,
            Some(o) if review(o) || o.same_entry(&c) => {}
            Some(_) => differ.push(c.gene),
        }
    }
    // An entry of a gene with no diplotype (an empty or null list and no
    // scalar call, or a name with `null` or another value that is no entry)
    // says the gene has no call there. Alone it lists no gene, as before.
    // Beside an entry that calls the gene it is a second result that
    // differs, in either order. The entries of a gene are the ones under
    // its name in any case: `cyp2d6` is no other gene than CYP2D6.
    for gene in empty {
        if out
            .iter()
            .any(|o| o.gene.eq_ignore_ascii_case(&gene) && o.called)
        {
            differ.push(gene);
        }
    }
    for o in &mut out {
        if differ.iter().any(|d| d.eq_ignore_ascii_case(&o.gene)) && !review(o) {
            *o = GeneCall::conflicting(o.gene.clone());
        }
    }
    // Apply accumulated canonical-gene undocumented holds across all layouts.
    // Suppresses held_comparison_call for an undocumented CYP2C19 so comparison
    // never restores the raw PharmCAT diplotype or phenotype.
    if undoc_by_gene.contains_key("CYP2C19") {
        held_call = None;
    }
    for (ugene, sites) in &undoc_by_gene {
        let sites_vec: Vec<String> = sites.iter().cloned().collect();
        let unanimous_outside = undoc_sources.get(ugene) == Some(&Some(CallSource::Outside));
        let mixed_outside = !unanimous_outside && undoc_saw_outside.contains(ugene);
        if let Some(existing) = out.iter_mut().find(|o| o.gene.eq_ignore_ascii_case(ugene)) {
            if review(existing) {
                existing.diplotype = "Unknown/Unknown".to_owned();
                existing.labels = vec!["Unknown/Unknown".to_owned()];
                existing.undocumented = true;
                existing.undocumented_sites = sites_vec;
            } else {
                let prev_source = existing.source;
                *existing = GeneCall::undocumented_hold(existing.gene.clone(), sites_vec);
                if unanimous_outside {
                    existing.source = CallSource::Outside;
                    existing.outside = true;
                } else if mixed_outside {
                    existing.source = CallSource::Conflicting;
                    existing.outside = false;
                } else if prev_source != CallSource::Outside {
                    existing.source = prev_source;
                }
            }
        } else if ugene == "CYP2C19" && cyp2c19_needs_review("CYP2C19", &core, &[], &[]) {
            let mut call = cyp2c19_review_call();
            call.diplotype = "Unknown/Unknown".to_owned();
            call.labels = vec!["Unknown/Unknown".to_owned()];
            call.undocumented = true;
            call.undocumented_sites = sites_vec;
            out.push(call);
        } else {
            let mut call = GeneCall::undocumented_hold(ugene.clone(), sites_vec);
            if unanimous_outside {
                call.source = CallSource::Outside;
                call.outside = true;
            } else if mixed_outside {
                call.source = CallSource::Conflicting;
                call.outside = false;
            }
            out.push(call);
        }
    }
    let parsed = if out.is_empty() {
        Parsed::Empty
    } else {
        Parsed::Ok(out)
    };
    (parsed, held_call)
}

/// Strict collector-side validation of a PharmCAT report JSON.
#[derive(Debug, Clone)]
pub struct PharmcatValidation {
    pub calls: Vec<GeneCall>,
    pub undocumented_genes: Vec<String>,
    /// Canonical gene -> exact held phenotype produced by `format_undocumented_hold`
    /// (or `CYP2C19_REVIEW` when the report itself mandates CYP2C19 review).
    pub expected_held_phenotypes: std::collections::BTreeMap<String, String>,
    pub cyp2c19_report_review: bool,
}

/// Validates a PharmCAT report JSON strictly for the summary collector:
/// rejects malformed/null/contradictory gene entries (even beside valid siblings)
/// and computes exact expected held phenotypes for every undocumented gene.
pub fn validate_pharmcat_report(data: &Value) -> Result<PharmcatValidation, String> {
    let scan = scan_report_undocumented(data);
    if scan.malformed {
        return Err("PharmCAT report contains malformed or contradictory gene entries".to_owned());
    }
    let calls = match parse_genes(data) {
        Parsed::Ok(calls) => calls,
        Parsed::Empty => return Err("PharmCAT report contains no readable gene entries".to_owned()),
        Parsed::UnknownFormat => {
            return Err("PharmCAT report has no gene results in any known layout".to_owned());
        }
        Parsed::TooDeep => {
            return Err("PharmCAT report holds gene entries too deep to be read".to_owned());
        }
    };
    let cyp2c19_report_review = calls
        .iter()
        .any(|c| c.gene == "CYP2C19" && !c.called && c.phenotype == CYP2C19_REVIEW);
    let mut expected_held_phenotypes = std::collections::BTreeMap::new();
    let mut undocumented_genes = Vec::new();
    for (gene, sites) in scan.undoc {
        let sites_vec: Vec<String> = sites.into_iter().collect();
        let expected = if gene == "CYP2C19" && cyp2c19_report_review {
            CYP2C19_REVIEW.to_owned()
        } else {
            format_undocumented_hold(&sites_vec)
        };
        undocumented_genes.push(gene.clone());
        expected_held_phenotypes.insert(gene, expected);
    }
    Ok(PharmcatValidation {
        calls,
        undocumented_genes,
        expected_held_phenotypes,
        cyp2c19_report_review,
    })
}

/// `{gene: [drug]}` from each gene's `relatedDrugs` (PharmCAT's gene-drug
/// links).
pub fn related_drugs(data: &Value) -> HashMap<String, Vec<String>> {
    let Some(Value::Object(genes)) = field(data, "genes") else {
        return HashMap::new();
    };
    genes
        .iter()
        .filter_map(|(name, g)| {
            let Some(Value::Array(rel)) = field(g, "relatedDrugs") else {
                return None;
            };
            let names: Vec<String> = rel
                .iter()
                .filter(|d| matches!(d, Value::Object(_)))
                .filter_map(|d| truthy_field(d, "name"))
                .map(text)
                .collect();
            (!names.is_empty()).then(|| (canonical_gene(name), names))
        })
        .collect()
}

/// What a report read at one position of a gene, over every `variants` row
/// for it in every entry of the gene ([`position_genotype`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum PositionRead {
    /// The report lists no row for the position.
    Absent,
    /// Every row gives the same complete genotype: its two bases, and the
    /// genotype as the first row writes it, without spaces.
    Read { bases: [String; 2], shown: String },
    /// The rows do not give one complete genotype: one has no genotype,
    /// one has a part that names no base, one is no pair, or two differ.
    /// Each row's genotype as written, "" for none.
    Unclear(Vec<String>),
}

/// The genotype a report read at `rsid` of `gene`. Every row for the
/// position is asked, in every entry of the gene and in every collection
/// and layout (`visit_entries_of`): the `genes` map, by gene or by
/// source, the `genes` list, and `geneResults`. The rows are reads of one
/// sample, so they give a genotype only when all of them give the same
/// pair of bases, whatever their order and the order of the two bases. A
/// row without a complete genotype, or two rows that differ, give none.
pub fn position_genotype(data: &Value, gene: &str, rsid: &str) -> PositionRead {
    let mut calls: Vec<String> = Vec::new();
    visit_entries_of(data, &canonical_gene(gene), |entry| {
        for v in list(entry, "variants") {
            if variant_has_rsid(v, rsid) {
                calls.push(match field(v, "call") {
                    Some(Value::Str(call)) => strip(call, None).to_owned(),
                    Some(other) if truthy(other) => text(other),
                    _ => String::new(),
                });
            }
        }
    });
    let pair = |call: &String| -> Option<[String; 2]> {
        let mut bases = label_alleles(call);
        if bases.len() != 2 || bases.iter().any(|base| unnamed_allele(base)) {
            return None;
        }
        bases.sort();
        let second = bases.pop()?;
        Some([bases.pop()?, second])
    };
    let Some(first) = calls.first() else {
        return PositionRead::Absent;
    };
    match pair(first) {
        Some(bases) if calls.iter().all(|call| pair(call).as_ref() == Some(&bases)) => {
            let separator = if first.contains('|') { "|" } else { "/" };
            PositionRead::Read {
                bases,
                shown: label_alleles(first).join(separator),
            }
        }
        _ => PositionRead::Unclear(calls),
    }
}

fn variant_has_rsid(variant: &Value, rsid: &str) -> bool {
    matches!(variant, Value::Object(_))
        && truthy_field(variant, "dbSnpId")
            .map(text)
            .unwrap_or_default()
            .split(|c: char| c == ';' || c == ',' || pycompat::text::is_space(c))
            .any(|id| id == rsid)
}

#[cfg(test)]
mod tests {
    use super::*;
    use pycompat::json::loads;

    fn calls(json: &str) -> Vec<GeneCall> {
        match parse_genes(&loads(json).unwrap()) {
            Parsed::Ok(c) => c,
            other => panic!("{other:?}"),
        }
    }

    fn dip(a1: &str, a2: &str, phen: &str) -> String {
        format!(
            r#"{{"sourceDiplotypes": [{{"allele1": {{"name": "{a1}"}}, "allele2": {{"name": "{a2}"}}, "label": "{a1}/{a2}", "phenotypes": ["{phen}"]}}]}}"#
        )
    }

    #[test]
    fn every_layout_parses() {
        let g2 = format!(
            r#"{{"CYP2C19": {}, "CYP2D6": {}}}"#,
            dip("*1", "*2", "Intermediate Metabolizer"),
            dip("*1", "*1", "Normal Metabolizer")
        );
        assert_eq!(calls(&format!(r#"{{"genes": {g2}}}"#)).len(), 2);
        assert_eq!(
            calls(&format!(r#"{{"genes": {{"CPIC": {g2}, "DPWG": {g2}}}}}"#)).len(),
            2
        );
        let one = dip("*1", "*2", "Intermediate Metabolizer");
        let listed = format!(
            r#"{{"genes": [{}, "gene": "CYP2C19"}}]}}"#,
            &one[..one.len() - 1]
        );
        assert_eq!(calls(&listed)[0].gene, "CYP2C19");
        let rec = r#"{"genes": {"DPYD": {"recommendationDiplotypes": [{"label": "c.1905+1G>A/Reference", "phenotypes": ["Intermediate Metabolizer"]}]}}}"#;
        let c = &calls(rec)[0];
        assert_eq!(
            (c.diplotype.as_str(), c.status()),
            ("c.1905+1G>A/Reference", Status::NonNormal)
        );
        let old = r#"{"geneResults": [{"gene": "TPMT", "diplotype": "*1/*3A", "phenotype": "Intermediate Metabolizer"}, {"gene": "X", "diplotype": "Unknown/Unknown"}]}"#;
        let c = calls(old);
        assert!(c[0].called && !c[1].called);
        assert_eq!(c[1].phenotype, "N/A");
    }

    #[test]
    fn a_layout_without_a_diplotype_list_keeps_the_call_source_and_the_unread_positions() {
        // The two facts of a gene object that no diplotype carries: where
        // the call came from, and which defining positions were not read.
        let entries = r#"{"gene": "CYP2D6", "diplotype": "*1/*4",
                "phenotype": "Intermediate Metabolizer", "callSource": "OUTSIDE",
                "variants": [{"position": 9, "dbSnpId": "rs3892097", "call": null, "alleles": ["*4"]}]},
            {"gene": "NUDT15", "diplotype": "*1/*2",
                "phenotype": "Intermediate Metabolizer", "callSource": "MATCHER",
                "variants": [
                    {"position": 1, "dbSnpId": "rs116855232", "call": null, "alleles": ["*3"]},
                    {"position": 2, "dbSnpId": "rs746071566", "call": "G/G", "alleles": ["*2"]}]},
            {"gene": "TPMT", "diplotype": "*1/*3A", "phenotype": "Intermediate Metabolizer"}"#;
        for layout in ["genes", "geneResults"] {
            let c = calls(&format!(r#"{{"{layout}": [{entries}]}}"#));
            assert_eq!(c.len(), 3, "{layout}");
            // An outside call of a step 36 gene is known as one, and reads
            // no position.
            assert!(c[0].outside && c[0].step36_outside(), "{layout}");
            assert!(c[0].unread.is_empty(), "{layout}");
            // PharmCAT's own call with a defining position not read.
            assert!(!c[1].outside, "{layout}");
            assert_eq!(c[1].unread, ["rs116855232"], "{layout}");
            assert!(c[1].incomplete(), "{layout}");
            // The control: nothing said, nothing marked.
            assert!(!c[2].outside && c[2].unread.is_empty(), "{layout}");
            assert!(!c[2].incomplete(), "{layout}");
        }
    }

    #[test]
    fn step36_lists_an_outside_hla_entry_even_when_it_lacks_a_second_allele() {
        let report = r#"{"genes":{"HLA-B":{"callSource":"OUTSIDE","sourceDiplotypes":[{
            "label":"*57:01","phenotypes":["n/a"],"allele1":{"name":"*57:01"},"allele2":null
        }]}}}"#;
        for (source, listed) in [("OUTSIDE", true), ("MATCHER", false)] {
            let entries = calls(&report.replace("OUTSIDE", source));
            assert_eq!(entries.len(), 1);
            let entry = &entries[0];
            assert_eq!(entry.gene, "HLA-B");
            assert!(!entry.called && !entry.needs_step36(), "{source}");
            assert_eq!(entry.step36_outside(), listed, "{source}");
        }
    }

    /// `callSource` is read whatever its case and the spaces around it, and
    /// only `MATCHER` says a call is PharmCAT's own: a called step 36 gene
    /// with any other source needs step 36 behind it.
    #[test]
    fn only_a_matcher_source_makes_a_step36_gene_pharmcats_own_call() {
        use CallSource::{Matcher, Outside, Unknown};
        let entry = dip("*4", "*4", "Poor Metabolizer");
        let with = |source: &str| {
            let json = format!(
                r#"{{"genes": {{"CYP2D6": {}, {source}}}, "TPMT": {}, {source}}}}}}}"#,
                &entry[..entry.len() - 1],
                &entry[..entry.len() - 1],
            );
            calls(&json)
        };
        for (source, want) in [
            (r#""callSource": "MATCHER""#, Matcher),
            (r#""callSource": " matcher ""#, Matcher),
            (r#""callSource": "OUTSIDE""#, Outside),
            (r#""callSource": "OUTSIDE ""#, Outside),
            (r#""callSource": "outside""#, Outside),
            (r#""callSource": "NONE""#, Unknown),
            (r#""callSource": "INFERRED""#, Unknown),
            (r#""callSource": """#, Unknown),
            (r#""callSource": null"#, Unknown),
            (r#""callSource": 7"#, Unknown),
            // No source at all.
            (r#""pad": 0"#, Unknown),
        ] {
            let c = with(source);
            assert_eq!(c[0].source, want, "{source}");
            assert_eq!(c[0].outside, want == Outside, "{source}");
            assert_eq!(c[0].step36_outside(), want == Outside, "{source}");
            assert_eq!(c[0].needs_step36(), want != Matcher, "{source}");
            // TPMT is not a gene of step 36: its source asks for nothing.
            assert!(
                c[0].called && c[1].called && !c[1].needs_step36(),
                "{source}"
            );
        }
        // The layout without a diplotype list reads the source the same way.
        let listed = |source: &str| {
            calls(&format!(
                r#"{{"geneResults": [{{"gene": "CYP2D6", "diplotype": "*4/*4", "phenotype": "Poor Metabolizer"{source}}}]}}"#
            ))
        };
        assert_eq!(listed("")[0].source, Unknown);
        assert_eq!(listed(r#", "callSource": "outside ""#)[0].source, Outside);
        assert_eq!(listed(r#", "callSource": "Matcher""#)[0].source, Matcher);
        // A gene with no call needs nothing confirmed.
        let none = calls(
            r#"{"genes": {"CYP2D6": {"callSource": "NONE", "sourceDiplotypes": [{"label": "Unknown/Unknown", "phenotypes": []}]}}}"#,
        );
        assert!(!none[0].called && !none[0].needs_step36());
    }

    /// Two entries of one gene that differ leave the gene with no result,
    /// whichever comes first. The first one must not stand for the gene: a
    /// `MATCHER` entry before an `OUTSIDE` one would pass an outside call
    /// off as PharmCAT's own.
    #[test]
    fn entries_of_a_gene_that_differ_leave_no_call_in_either_order() {
        let entry = |source: &str, a2: &str, phenotype: &str| {
            let d = dip("*4", a2, phenotype);
            format!(r#"{}, "callSource": "{source}"}}"#, &d[..d.len() - 1])
        };
        let matcher = entry("MATCHER", "*4", "Poor Metabolizer");
        let outside = entry("OUTSIDE", "*4", "Poor Metabolizer");
        let another = entry("MATCHER", "*10", "Intermediate Metabolizer");
        let phenotype = entry("MATCHER", "*4", "Intermediate Metabolizer");
        let nested = |first: &str, second: &str| {
            format!(
                r#"{{"genes": {{"CPIC": {{"CYP2D6": {first}}}, "DPWG": {{"CYP2D6": {second}}}}}}}"#
            )
        };
        let listed = |first: &str, second: &str| {
            let e = |e: &str| format!(r#"{}, "gene": "CYP2D6"}}"#, &e[..e.len() - 1]);
            format!(r#"{{"genes": [{}, {}]}}"#, e(first), e(second))
        };
        for (what, other) in [
            ("source", &outside),
            ("diplotype", &another),
            ("phenotype", &phenotype),
        ] {
            for (first, second) in [(&matcher, other), (other, &matcher)] {
                for json in [nested(first, second), listed(first, second)] {
                    let c = calls(&json);
                    assert_eq!(c.len(), 1, "{what}: {json}");
                    assert!(
                        !c[0].called
                            && c[0].phenotype == CONFLICTING_ENTRIES
                            && c[0].status() == crate::Status::NotCalled
                            && !c[0].needs_step36(),
                        "{what}: {:?}",
                        c[0]
                    );
                }
            }
        }
        // The control: the same entry twice is one call.
        for json in [nested(&matcher, &matcher), listed(&outside, &outside)] {
            let c = calls(&json);
            assert!(
                c.len() == 1 && c[0].called && c[0].diplotype == "*4/*4",
                "{c:?}"
            );
        }
    }

    /// An entry of a gene with no diplotype (an empty list, `null`, or no
    /// list at all) says the gene has no call there. Beside an entry that
    /// calls the gene it is a second result that differs, so the called
    /// entry must not stand for the gene, whichever comes first.
    #[test]
    fn an_entry_without_a_diplotype_differs_from_a_called_one_in_either_order() {
        let d = dip("*4", "*4", "Poor Metabolizer");
        let called = format!(r#"{}, "callSource": "MATCHER"}}"#, &d[..d.len() - 1]);
        let nested = |first: &str, second: &str| {
            format!(
                r#"{{"genes": {{"CPIC": {{"CYP2D6": {first}}}, "DPWG": {{"CYP2D6": {second}}}}}}}"#
            )
        };
        let listed = |first: &str, second: &str| {
            let e = |e: &str| format!(r#"{}, "gene": "CYP2D6"}}"#, &e[..e.len() - 1]);
            format!(r#"{{"genes": [{}, {}]}}"#, e(first), e(second))
        };
        for empty in [
            r#"{"callSource": "NONE", "sourceDiplotypes": []}"#,
            r#"{"callSource": "NONE", "sourceDiplotypes": null}"#,
            r#"{"callSource": "NONE"}"#,
            r#"{"callSource": "NONE", "sourceDiplotypes": [], "recommendationDiplotypes": []}"#,
        ] {
            for (first, second) in [(called.as_str(), empty), (empty, called.as_str())] {
                for json in [nested(first, second), listed(first, second)] {
                    let c = calls(&json);
                    assert_eq!(c.len(), 1, "{json}");
                    assert!(
                        !c[0].called
                            && c[0].phenotype == CONFLICTING_ENTRIES
                            && c[0].status() == crate::Status::NotCalled,
                        "{json}: {:?}",
                        c[0]
                    );
                }
            }
            // Alone, or twice, the entry lists no gene, as before.
            for json in [
                nested(empty, empty),
                format!(r#"{{"genes": {{"CPIC": {{"CYP2D6": {empty}}}}}}}"#),
            ] {
                assert_eq!(parse_genes(&loads(&json).unwrap()), Parsed::Empty, "{json}");
            }
            // And it takes nothing from another gene's call.
            let other = format!(
                r#"{{"genes": {{"CPIC": {{"CYP2D6": {called}}}, "DPWG": {{"CYP2C19": {empty}}}}}}}"#
            );
            let c = calls(&other);
            assert!(
                c.len() == 1 && c[0].called && c[0].diplotype == "*4/*4",
                "{c:?}"
            );
        }
    }

    /// A gene's name is read without the spaces around it, and a name whose
    /// value is no entry (`null`, a text, a number, a list, an object with
    /// no entry in it) says the report names the gene and gives no result
    /// for it. Beside an entry that calls the gene, each is a second result
    /// that differs, so the called entry must not stand for the gene,
    /// whichever comes first.
    #[test]
    fn a_name_with_no_entry_or_with_spaces_differs_from_a_called_entry_in_either_order() {
        let d = dip("*4", "*4", "Poor Metabolizer");
        let called = format!(r#"{}, "callSource": "MATCHER"}}"#, &d[..d.len() - 1]);
        let empty = r#"{"callSource": "NONE", "sourceDiplotypes": []}"#;
        let conflict = |json: &str| {
            let c = calls(json);
            assert_eq!(c.len(), 1, "{json}");
            assert!(
                c[0].gene == "CYP2D6"
                    && !c[0].called
                    && c[0].phenotype == CONFLICTING_ENTRIES
                    && c[0].status() == crate::Status::NotCalled,
                "{json}: {:?}",
                c[0]
            );
        };
        // PharmCAT 2.x: the genes under each guidance source.
        let nested = |a: (&str, &str), b: (&str, &str)| {
            format!(
                r#"{{"genes": {{"CPIC": {{"{}": {}}}, "DPWG": {{"{}": {}}}}}}}"#,
                a.0, a.1, b.0, b.1
            )
        };
        // PharmCAT 3.x: the genes at the top.
        let flat = |a: (&str, &str), b: (&str, &str)| {
            format!(r#"{{"genes": {{"{}": {}, "{}": {}}}}}"#, a.0, a.1, b.0, b.1)
        };
        let own = ("CYP2D6", called.as_str());
        for other in [
            ("CYP2D6", "null"),
            ("CYP2D6", r#""no result""#),
            ("CYP2D6", "0"),
            ("CYP2D6", "false"),
            ("CYP2D6", "[]"),
            ("CYP2D6", "{}"),
            ("CYP2D6", r#"{"phenotype": "Poor Metabolizer"}"#),
            (" CYP2D6 ", empty),
            ("CYP2D6 ", "null"),
            (" CYP2D6", r#"{"callSource": "NONE"}"#),
            ("\\tCYP2D6\\n", empty),
        ] {
            conflict(&nested(own, other));
            conflict(&nested(other, own));
            // One JSON object holds a name once: the flat layout can hold
            // the gene twice only under names that differ in their spaces.
            if other.0 != "CYP2D6" {
                conflict(&flat(own, other));
                conflict(&flat(other, own));
            }
        }
        // A list entry is named by its `gene`, read the same way.
        let listed = |first: &str, second: &str| format!(r#"{{"genes": [{first}, {second}]}}"#);
        let entry = |e: &str, name: &str| format!(r#"{}, "gene": "{name}"}}"#, &e[..e.len() - 1]);
        let (a, b) = (entry(&called, "CYP2D6"), entry(empty, " CYP2D6 "));
        conflict(&listed(&a, &b));
        conflict(&listed(&b, &a));
        // The controls. Entries that call the gene the same under names
        // that differ in their spaces are one call of the gene.
        for json in [
            nested(own, (" CYP2D6 ", &called)),
            flat(own, ("CYP2D6 ", &called)),
            flat((" CYP2D6", &called), own),
            r#"{"geneResults": [{"gene": " CYP2D6 ", "diplotype": "*4/*4", "phenotype": "Poor Metabolizer"}]}"#
                .to_owned(),
        ] {
            let c = calls(&json);
            assert!(
                c.len() == 1 && c[0].gene == "CYP2D6" && c[0].called && c[0].diplotype == "*4/*4",
                "{json}: {c:?}"
            );
        }
        // Alone, a name with no entry lists no gene, as before.
        for json in [
            r#"{"genes": {"CPIC": {"CYP2D6": null}}}"#,
            r#"{"genes": {"CYP2D6": null}}"#,
            r#"{"genes": {"CPIC": null, "DPWG": {}}}"#,
        ] {
            assert_eq!(parse_genes(&loads(json).unwrap()), Parsed::Empty, "{json}");
        }
        // And it takes nothing from another gene's call.
        for other in [("CYP2C19", "null"), ("DPWG", "null"), ("note", r#""text""#)] {
            let c = calls(&flat(own, other));
            assert!(
                c.len() == 1 && c[0].called && c[0].diplotype == "*4/*4",
                "{other:?}: {c:?}"
            );
        }
    }

    #[test]
    fn nothing_parsed_is_not_an_all_clear() {
        assert_eq!(
            parse_genes(&loads(r#"{"metadata": {}}"#).unwrap()),
            Parsed::UnknownFormat
        );
        assert_eq!(parse_genes(&loads("[]").unwrap()), Parsed::UnknownFormat);
        assert_eq!(
            parse_genes(&loads(r#"{"genes": {"CYP2D6": {"geneSymbol": "CYP2D6"}}}"#).unwrap()),
            Parsed::Empty
        );
    }

    #[test]
    fn possible_diplotypes_with_different_phenotypes_are_ambiguous() {
        let c = &calls(
            r#"{"genes": {"CYP2C19": {"sourceDiplotypes": [
              {"allele1": {"name": "*1"}, "allele2": {"name": "*1"}, "label": "*1/*1", "phenotypes": ["Normal Metabolizer"]},
              {"allele1": {"name": "*1"}, "allele2": {"name": "*2"}, "label": "*1/*2", "phenotypes": ["Intermediate Metabolizer"]}]}}}"#,
        )[0];
        assert_eq!(c.status(), Status::Ambiguous);
        assert_eq!(c.diplotype, "*1/*1 (1 of 2 possible)");
        assert_eq!(
            c.phenotype,
            "ambiguous: one of Normal Metabolizer, Intermediate Metabolizer"
        );
        assert_eq!(c.labels, ["*1/*1", "*1/*2"]);
    }

    #[test]
    fn one_diplotype_reads_no_call_names_and_missing_phenotypes() {
        let v = loads(
            r#"{"allele1": {"name": "Unknown"}, "allele2": {"name": " n/a "}, "phenotypes": []}"#,
        )
        .unwrap();
        assert_eq!(
            one_diplotype(&v),
            ("Unknown/ n/a ".to_owned(), "No Result".to_owned(), false)
        );
        // Without a label, a second allele that is given and names nothing
        // is an allele without a name; only a key that is not there is no
        // allele. Beside a label, `null` is PharmCAT's diplotype of one
        // allele.
        let v = loads(r#"{"allele1": {"name": "*1"}, "allele2": null}"#).unwrap();
        assert_eq!(
            one_diplotype(&v),
            ("*1/?".to_owned(), "no phenotype assigned".to_owned(), true)
        );
        for one in [
            r#"{"allele1": {"name": "*1"}}"#,
            r#"{"label": "*1", "allele1": {"name": "*1"}, "allele2": null}"#,
        ] {
            assert_eq!(
                one_diplotype(&loads(one).unwrap()),
                ("*1".to_owned(), "no phenotype assigned".to_owned(), true)
            );
        }
        let v = loads(r#"{"label": "Unknown/Unknown", "phenotype": "n/a"}"#).unwrap();
        assert_eq!(
            one_diplotype(&v),
            ("Unknown/Unknown".to_owned(), "No Result".to_owned(), false)
        );
        let v = loads(r#"{"allele1": {"name": null}, "allele2": {}}"#).unwrap();
        // An empty allele object is an allele without a name.
        assert_eq!(one_diplotype(&v).0, "?/?");
    }

    #[test]
    fn activity_scores_are_finite_numbers_or_lower_bounds() {
        let exact = |value| {
            Some(Score {
                value,
                at_least: false,
            })
        };
        let bound = |value| {
            Some(Score {
                value,
                at_least: true,
            })
        };
        for (v, want) in [
            ("1", exact(1.0)),
            ("1.5", exact(1.5)),
            ("\"1.0\"", exact(1.0)),
            // PharmCAT's score of a diplotype with an x>=3 allele.
            ("\"\u{2265}3\"", bound(3.0)),
            ("\"\u{2265}4.0\"", bound(4.0)),
            ("\">=5.0\"", bound(5.0)),
            ("\"\u{2265}\"", None),
            ("\"NaN\"", None),
            ("\"\u{2265}NaN\"", None),
            ("null", None),
            ("true", exact(1.0)),
            ("[1]", None),
        ] {
            assert_eq!(score(&loads(v).unwrap()), want, "{v}");
        }
    }

    /// A CYP2C19 entry with one diplotype and, when `call` is given, the
    /// rs4244285 position read as `call`.
    fn cyp2c19(a1: &str, a2: &str, call: Option<&str>) -> String {
        let one = dip(a1, a2, "Some Metabolizer");
        match call {
            None => one,
            Some(call) => format!(
                r#"{}, "variants": [{{"dbSnpId": "rs4244285", "call": "{call}", "alleles": ["*2"]}}]}}"#,
                &one[..one.len() - 1]
            ),
        }
    }

    fn cyp2c19_call(json: &str) -> GeneCall {
        let c = calls(json);
        let mut c = c.into_iter().filter(|c| c.gene == "CYP2C19");
        let one = c.next().unwrap();
        assert!(c.next().is_none());
        one
    }

    fn held(c: &GeneCall) -> bool {
        !c.called && c.phenotype == CYP2C19_REVIEW
    }

    #[test]
    fn rs4244285_a_counts_whatever_the_other_called_base_is() {
        for (call, star2) in [
            ("A/C", "*17"),
            ("C/A", "*17"),
            ("A|T", "*17"),
            ("A/G", "*17"),
            ("A/A", "*2"),
            ("A/.", "*17"),
            ("A/", "*17"),
            ("A/.", "*2"),
            ("G/G", "*2"),
            ("G/.", "*17"),
        ] {
            let flat = format!(
                r#"{{"genes": {{"CYP2C19": {}}}}}"#,
                cyp2c19("*1", star2, Some(call))
            );
            assert!(held(&cyp2c19_call(&flat)), "{call} with *1/{star2}");
        }
        for (call, a1, a2) in [
            ("A/C", "*2", "*17"),
            ("T|A", "*1", "*2"),
            ("A/A", "*2", "*2"),
            ("G/G", "*1", "*17"),
            ("C/T", "*1", "*17"),
            ("./.", "*1", "*17"),
        ] {
            let flat = format!(
                r#"{{"genes": {{"CYP2C19": {}}}}}"#,
                cyp2c19(a1, a2, Some(call))
            );
            let c = cyp2c19_call(&flat);
            assert!(
                c.called && c.diplotype == format!("{a1}/{a2}"),
                "{call} with {a1}/{a2}"
            );
        }
    }

    #[test]
    fn a_no_call_with_zero_a_copies_is_an_ordinary_no_call() {
        let flat = |call: &str| {
            format!(
                r#"{{"genes": {{"CYP2C19": {}}}}}"#,
                cyp2c19("Unknown", "Unknown", Some(call))
            )
        };
        let c = cyp2c19_call(&flat("G/G"));
        assert!(!c.called && !held(&c), "G/G no-call: {c:?}");
        // An A copy, or a read that leaves one possible, still needs review.
        for call in ["A/G", "G/.", "A/A"] {
            assert!(held(&cyp2c19_call(&flat(call))), "{call} no-call");
        }
        // Two sources that disagree on the marker still need review.
        let conflict = format!(
            r#"{{"genes": {{"CPIC": {{"CYP2C19": {}}}, "DPWG": {{"CYP2C19": {}}}}}}}"#,
            cyp2c19("Unknown", "Unknown", Some("G/G")),
            cyp2c19("Unknown", "Unknown", Some("A/G"))
        );
        let c = calls(&conflict);
        assert!(c.iter().any(|c| c.gene == "CYP2C19" && held(c)), "{c:?}");
    }

    #[test]
    fn a_partial_observation_does_not_establish_two_a_copies() {
        let flat = format!(
            r#"{{"genes": {{"CYP2C19": {}}}}}"#,
            cyp2c19("*2", "*2", Some(".|A"))
        );
        assert!(held(&cyp2c19_call(&flat)));
    }

    #[test]
    fn only_a_complete_call_corroborates_an_exact_dosage() {
        let flat = |call: &str| {
            loads(&format!(
                r#"{{"genes": {{"CYP2C19": {}}}}}"#,
                cyp2c19("*1", "*2", Some(call))
            ))
            .unwrap()
        };
        assert!(cyp2c19_core_matches(&flat("A/C"), 1));
        assert!(cyp2c19_core_matches(&flat("G|A"), 1));
        assert!(cyp2c19_core_matches(&flat("A/A"), 2));
        assert!(cyp2c19_core_matches(&flat("G/G"), 0));
        assert!(!cyp2c19_core_matches(&flat("A/C"), 2));
        for partial in ["A/.", "./A", "A/", "A", "G/.", "./.", "N/N"] {
            for copies in 0..=2 {
                assert!(
                    !cyp2c19_core_matches(&flat(partial), copies),
                    "{partial} {copies}"
                );
            }
        }
    }

    #[test]
    fn a_listed_cyp2c19_entry_corroborates_like_a_mapped_one() {
        let one = cyp2c19("*1", "*2", Some("G/A"));
        let listed = format!(
            r#"{{"genes": [{}, "geneSymbol": "CYP2C19"}}]}}"#,
            &one[..one.len() - 1]
        );
        let c = cyp2c19_call(&listed);
        assert!(c.called && c.diplotype == "*1/*2", "{c:?}");
        let data = loads(&listed).unwrap();
        assert!(cyp2c19_core_matches(&data, 1));
        assert!(!cyp2c19_core_matches(&data, 2));
        // `gene` names an entry without `geneSymbol`.
        let by_gene = listed.replace("geneSymbol", "gene");
        assert!(cyp2c19_core_matches(&loads(&by_gene).unwrap(), 1));
        // A listed entry with a partial call corroborates nothing.
        let partial = listed.replace("G/A", "A/.");
        assert!(!cyp2c19_core_matches(&loads(&partial).unwrap(), 1));
        // A result that names two other genes says nothing of CYP2C19. One
        // that names CYP2C19 and another gene is no result of either.
        let beside = |symbol: &str, gene: &str| {
            let results =
                format!(r#""geneResults": [{{"geneSymbol": "{symbol}", "gene": "{gene}"}}]}}"#);
            let report = format!("{}, {results}", &listed[..listed.len() - 1]);
            cyp2c19_core_matches(&loads(&report).unwrap(), 1)
        };
        assert!(beside("TPMT", "NUDT15"));
        assert!(!beside("CYP2C19", "NUDT15"));
        assert!(!beside("TPMT", " cyp2c19 "));
        // Control: another gene's entry is not CYP2C19's.
        let other = listed.replace("CYP2C19", "CYP2C9");
        assert!(!cyp2c19_core_matches(&loads(&other).unwrap(), 1));
    }

    #[test]
    fn listed_scalar_diplotypes_are_checked_against_marker_evidence() {
        let listed = |label: &str, marker: &str| {
            format!(
                r#"{{"genes": [{{"geneSymbol": "CYP2C19", "diplotype": "{label}",
                "phenotype": "Some Metabolizer", "variants": [{{"dbSnpId": "rs4244285",
                "call": "{marker}"}}]}}]}}"#
            )
        };
        for (label, marker) in [("*1/*2", "G/A"), ("*1/*17", "G/G")] {
            let call = cyp2c19_call(&listed(label, marker));
            assert!(call.called && call.diplotype == label, "{call:?}");
        }
        for (label, marker) in [("*1/*2", "G/G"), ("*1/*17", "G/A"), ("*2/*2", "A/.")] {
            assert!(
                held(&cyp2c19_call(&listed(label, marker))),
                "{label}: {marker}"
            );
        }
    }

    #[test]
    fn a_source_without_the_position_cannot_hide_an_unexplained_a() {
        let nested = |cpic: &str, dpwg: &str| {
            format!(
                r#"{{"genes": {{"CPIC": {{"CYP2C19": {cpic}}}, "DPWG": {{"CYP2C19": {dpwg}}}}}}}"#
            )
        };
        let unread = cyp2c19("*1", "*17", None);
        let unexplained = cyp2c19("*1", "*17", Some("G/A"));
        assert!(held(&cyp2c19_call(&nested(&unread, &unexplained))));
        assert!(held(&cyp2c19_call(&nested(&unexplained, &unread))));
        // The A is the sample's: it holds a source that names another
        // diplotype even when the source reading it explains it.
        let explained = cyp2c19("*1", "*2", Some("G/A"));
        assert!(held(&cyp2c19_call(&nested(&unread, &explained))));
        // Sources that report different dosages are held.
        let two = cyp2c19("*2", "*2", Some("A/A"));
        let one = cyp2c19("*1", "*2", Some("G/A"));
        assert!(held(&cyp2c19_call(&nested(&one, &two))));
        let zero = cyp2c19("*1", "*2", Some("G/G"));
        assert!(held(&cyp2c19_call(&nested(&one, &zero))));
        assert!(held(&cyp2c19_call(&nested(&zero, &one))));
        // The same in a list.
        let entry = |e: &str| format!(r#"{}, "gene": "CYP2C19"}}"#, &e[..e.len() - 1]);
        let listed = format!(
            r#"{{"genes": [{}, {}]}}"#,
            entry(&unread),
            entry(&unexplained)
        );
        assert!(held(&cyp2c19_call(&listed)));
        // Without a reason for review, sources that give one call stand.
        let c = cyp2c19_call(&nested(&explained, &cyp2c19("*1", "*2", None)));
        assert!(c.called && c.diplotype == "*1/*2", "{c:?}");
        // Sources that give two calls leave no call, whichever comes first.
        for (first, second) in [("*1", "*17"), ("*17", "*1")] {
            let c = cyp2c19_call(&nested(
                &cyp2c19("*1", first, None),
                &cyp2c19("*1", second, None),
            ));
            assert!(
                !c.called && c.phenotype == CONFLICTING_ENTRIES,
                "{first} {second}: {c:?}"
            );
        }
        // A later held entry replaces an accepted first one, in its place.
        let mixed = format!(
            r#"{{"genes": {{"CPIC": {{"CYP2C19": {}, "CYP2D6": {}}}, "DPWG": {{"CYP2C19": {unexplained}}}}}}}"#,
            cyp2c19("*1", "*2", None),
            dip("*1", "*1", "Normal Metabolizer")
        );
        let c = calls(&mixed);
        assert_eq!(
            c.iter().map(|c| c.gene.as_str()).collect::<Vec<_>>(),
            ["CYP2C19", "CYP2D6"]
        );
        assert!(held(&c[0]));
    }

    #[test]
    fn a_position_is_found_by_its_rsid() {
        let d = loads(
            r#"{"genes": {"CYP4F2": {"variants": [{"dbSnpId": "rs1; rs2108622", "call": "C/T"}, {"dbSnpId": "rs2108622x"}]}}}"#,
        )
        .unwrap();
        assert_eq!(
            position_genotype(&d, "CYP4F2", "rs2108622"),
            PositionRead::Read {
                bases: ["C".to_owned(), "T".to_owned()],
                shown: "C/T".to_owned()
            }
        );
        assert_eq!(position_genotype(&d, "CYP4F2", "rs2"), PositionRead::Absent);
        assert_eq!(
            position_genotype(&d, "VKORC1", "rs9923231"),
            PositionRead::Absent
        );
    }
}
