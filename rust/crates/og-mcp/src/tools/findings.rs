//! `og_findings`: what the report says, by level or gene, through the
//! visibility rule. Rows are hidden first; counts, totals, pages and
//! related lists are built only from the rows that pass.

use super::status::{Scope, scope};
use super::{Env, RESPONSE_CAP, ToolError, clean, is_child, opened, sample_of, sf_of, summary};
use crate::policy::{Ctx, Sf, visible};
use crate::root::ReadError;
use crate::server::size;
use og_facts::build::{self, GapReason, GeneAssessment, State};
use og_live::results::FindingView;
use og_lookup::why::{CLOSED, Why};
use pycompat::json::Value;
use rmcp::model::CallToolResult;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

/// The same line on every answer at this level.
pub const NOTICE: &str = "Research readings of this person's own files, not a diagnosis. Confirm any finding with a clinical test before acting on it. Results closed by this server's settings are not listed and not counted.";

/// What og_findings leaves out by design: the sections that give cards and no
/// finding rows, and the rows no setting shows. The same words whatever the
/// data are, so that they never say that a card or a closed result exists. In
/// every answer, the tool's description, og_status and `docs/mcp.md`.
pub const NOT_COVERED: &str = "Read the report or the live site for these parts, which og_findings never covers, so that a total of 0 says nothing about them: mitochondrial variants, mobile element insertions, mosaic loss, gain or imbalance of chromosome Y or X, an unusual sex-chromosome pattern, sample identity and the other quality values, the full list of genes that could not be read, variant counts, prioritized variants, rows and gene lists that the report could not read, repeat loci with no flag because they could not be sized or assessed, flagged RFC1 loci whose repeat motif is benign (also when the call did not pass its filter), paralog genes other than SMN1, the couple screen, PharmCAT's own report, CYP2D6 callers that disagree, HLA types, the Locityper second opinion, ancestry and haplogroups, runs of homozygosity and uniparental disomy, traits, polygenic scores (including group and PCA-adjusted percentiles and weight coverage), blood groups, telomere content, viral DNA and the raw-data export.";

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Level {
    Act,
    Medicine,
    Review,
    Carrier,
    Trust,
}

impl Level {
    pub const ALL: [Level; 5] = [
        Level::Act,
        Level::Medicine,
        Level::Review,
        Level::Carrier,
        Level::Trust,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Level::Act => "act",
            Level::Medicine => "medicine",
            Level::Review => "review",
            Level::Carrier => "carrier",
            Level::Trust => "trust",
        }
    }
}

#[derive(Debug, Default, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FindingsInput {
    /// The sample's alias; needed when several samples are configured.
    #[serde(default)]
    pub sample: Option<String>,
    /// Only findings of this level.
    #[serde(default)]
    pub level: Option<Level>,
    /// Only findings in this gene (an HGNC symbol, upper case).
    #[serde(default)]
    #[schemars(regex(pattern = r"^[A-Z0-9][A-Z0-9-]{0,19}$"))]
    pub gene: Option<String>,
    /// An rsID (rs and digits): the answer says why the report has no finding
    /// for it. It does not filter the findings.
    #[serde(default)]
    #[schemars(regex(pattern = r"^rs[0-9]{1,12}$"))]
    pub rsid: Option<String>,
    /// How many findings to return, 1 to 50 (default 10).
    #[serde(default)]
    #[schemars(range(min = 1, max = 50))]
    pub limit: Option<u32>,
    /// Where to start: the next_offset of the previous answer (default 0).
    #[serde(default)]
    #[schemars(range(min = 0))]
    pub offset: Option<u32>,
    /// Require the same basis.generated_utc as an earlier page.
    #[serde(default)]
    pub expected_generated_utc: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Basis {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub generated_utc: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub clinvar_release: Option<String>,
    /// Version recorded by the report, or "unknown" for a legacy report.
    pub og_version: String,
    /// Version of the server answering this request.
    pub server_version: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Evidence {
    pub label: String,
    pub value: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Item {
    pub id: String,
    pub level: Level,
    pub level_words: String,
    /// The report section the finding comes from.
    pub section: String,
    pub title: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gene: Option<String>,
    pub text: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub detail: Option<String>,
    pub evidence: Vec<Evidence>,
    /// Visible evidence entries omitted to keep the response within its size budget.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub evidence_omitted: Option<usize>,
    /// The first sentence of the section's caveat.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub caveat_first: Option<String>,
    /// Finding-specific caveats that apply to this result.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub caveats: Vec<String>,
    /// Other shown findings of the same section or gene, at most 6.
    pub related: Vec<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum AssessmentStatus {
    Assessed,
    PartlyAssessed,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct Assessment {
    pub status: AssessmentStatus,
    /// Run-specific gaps and standing limits travel with every page.
    pub not_run: Vec<String>,
    pub not_assessed: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub scope: Option<Scope>,
    /// Callability for the requested gene only. A closed result reveals no reads.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gene_status: Option<String>,
    /// For a gene that was `not_read`: its coding exon with the lowest share of
    /// readable bases. Absent for a closed gene and when no exon was measured.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub unread_exon: Option<UnreadExon>,
    /// For the requested gene or rsID: why the report has no finding for it,
    /// from what the run read. Always the same words while a setting closes
    /// results of this sample.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub why: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct UnreadExon {
    /// The gene and the exon's number in its MANE Select transcript, for
    /// example `TP53:exon5`.
    pub exon: String,
    /// The share of the exon's bases, 0 to 1, with 10 or more reads of mapping
    /// quality 20 or more.
    pub callable_share: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, JsonSchema)]
pub struct FindingsOutput {
    pub sample: String,
    pub basis: Basis,
    pub notice: String,
    /// The kinds of result closed by this server's settings for this sample.
    pub closed: Vec<String>,
    /// The kinds no setting opens for this sample.
    pub withheld: Vec<String>,
    /// Shown findings per level, for the levels that are not closed. Sent
    /// with the first page only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub counts: Option<BTreeMap<String, u32>>,
    pub items: Vec<Item>,
    /// Full section-level caveats for each section represented in `items`,
    /// listed once per section to avoid repeating shared text across rows.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub section_caveats: BTreeMap<String, Vec<String>>,
    /// Shown findings that match the filters.
    pub total: u32,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub next_offset: Option<u32>,
    /// True when the answer holds fewer items than asked, to stay under its
    /// size limit.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub truncated: bool,
    /// How many findings of this page are not in `items`, because the answer
    /// would go over its size limit.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub left_out: Option<u32>,
    /// The id of a finding that goes over the size limit by itself. The next
    /// page starts after it. It is on the live site and in the report.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub too_large: Option<String>,
    pub assessment: Assessment,
}

fn strings(v: &Value, key: &str) -> Vec<String> {
    match v {
        Value::Object(o) => match o.get(key) {
            Some(Value::Array(a)) => a
                .iter()
                .filter_map(|x| match x {
                    Value::Str(s) if !s.is_empty() => Some(clean(s)),
                    _ => None,
                })
                .collect(),
            _ => Vec::new(),
        },
        _ => Vec::new(),
    }
}

fn str_at<'a>(v: &'a Value, path: &[&str]) -> Option<&'a str> {
    let mut cur = v;
    for k in path {
        cur = match cur {
            Value::Object(o) => o.get(*k)?,
            _ => return None,
        };
    }
    match cur {
        Value::Str(s) if !s.is_empty() => Some(s),
        _ => None,
    }
}

fn level_of(name: &str) -> Option<Level> {
    Level::ALL.into_iter().find(|l| l.name() == name)
}

/// Whether the row's gene field names `gene`.
fn has_gene(row: &FindingView, gene: &str) -> bool {
    crate::policy::genes(row)
        .iter()
        .any(|g| g.eq_ignore_ascii_case(gene))
}

fn first_sentence(s: &str) -> String {
    let end = s.match_indices(". ").next().map_or(s.len(), |(i, _)| i + 1);
    clean(&s[..end])
}

fn item(row: &FindingView, shown: &[FindingView]) -> Item {
    let related = shown
        .iter()
        .filter(|o| {
            o.id != row.id
                && (o.section == row.section || (row.gene.is_some() && o.gene == row.gene))
        })
        .take(6)
        .map(|o| clean(&o.id))
        .collect();
    let mut evidence = Vec::new();
    let mut budget = RESPONSE_CAP / 4;
    for (label, value) in &row.evidence {
        let entry = Evidence {
            label: clean(label),
            // Cut short, a list of called neighbours would lose the last ones
            // and the sentence that says what they mean. The budget below
            // still holds, and counts a line it leaves out.
            value: if label == og_live::results::NEARBY_CALL {
                value.chars().filter(|c| !c.is_control()).collect()
            } else {
                clean(value)
            },
        };
        let size = part_size(&entry) + 2;
        if size > budget {
            break;
        }
        evidence.push(entry);
        budget -= size;
    }
    let omitted = row.evidence.len() - evidence.len();
    Item {
        id: clean(&row.id),
        level: level_of(row.level).unwrap_or(Level::Review),
        level_words: row.level_words.to_owned(),
        section: row.section.to_owned(),
        title: clean(&row.title),
        gene: row.gene.as_deref().map(clean),
        text: clean(&row.text),
        detail: row.detail.as_deref().map(clean),
        evidence,
        evidence_omitted: (omitted > 0).then_some(omitted),
        caveat_first: row
            .caveat
            .first()
            .map(|c| first_sentence(c))
            .filter(|c| !c.is_empty()),
        caveats: row
            .finding_caveats
            .iter()
            .map(|c| c.chars().filter(|ch| !ch.is_control()).collect::<String>())
            .filter(|c| !c.is_empty())
            .collect(),
        related,
    }
}

fn read_error(e: ReadError) -> ToolError {
    match e {
        ReadError::Missing => ToolError::new(
            "not_ready",
            "This sample has no report yet.",
            &["Call og_status to see where its run stands."],
        ),
        ReadError::TooLarge => ToolError::new(
            "too_large",
            "The report is larger than this server reads.",
            &["Read the report on the live site or in the report file."],
        ),
        ReadError::Updating => ToolError::new(
            "updating",
            "The report changed while it was read; it is probably being written.",
            &["Try again in a minute."],
        ),
        ReadError::Unreadable | ReadError::Malformed => ToolError::new(
            "not_ready",
            "The report cannot be read right now.",
            &["Call og_status to see where its run stands."],
        ),
    }
}

/// The bytes a part of an answer takes in it: once in the object and once in
/// the text copy, where each quote and backslash is escaped again.
fn part_size<T: Serialize>(part: &T) -> usize {
    let encoded =
        serde_json::to_string(part).and_then(|s| Ok((s.len(), serde_json::to_string(&s)?)));
    // The text copy's own two quotes are not the part's.
    encoded.map_or(usize::MAX, |(object, text)| object + text.len() - 2)
}

/// The size of an answer as the server sends it: the whole tool result, with
/// the object, its text copy and the fields around them. The JSON-RPC message
/// that carries the result is not counted.
fn answer_size<T: Serialize>(out: &T) -> usize {
    serde_json::to_value(out).map_or(usize::MAX, |v| size(&CallToolResult::structured(v)))
}

fn report_version(value: &Value) -> String {
    if let Some(v) = str_at(value, &["og_version"]) {
        return clean(v);
    }
    if let Value::Object(root) = value
        && let Some(Value::Array(rows)) = root.get("manifest")
    {
        for row in rows {
            if let Value::Array(fields) = row
                && let [Value::Str(kind), Value::Str(key), Value::Str(version)] = fields.as_slice()
                && kind == "run"
                && key == "pipeline_version"
                && !version.is_empty()
            {
                return clean(version);
            }
        }
    }
    "unknown".to_owned()
}

/// The callability gate depends only on settings. The spans used to filter
/// findings can include neighbours from a hidden row. Using those spans here
/// would let a query for the neighbour disclose that the row exists.
fn closed_by_settings(ctx: &Ctx) -> bool {
    ctx.act_closed || ctx.sensitive_closed || ctx.sf != Sf::Shown
}

/// Why the report has no finding for the requested gene and rsID. While the
/// settings close any result, that is the one closed answer, before the
/// report is read.
fn why(ctx: &Ctx, value: &Value, gene: Option<&str>, rsid: Option<&str>) -> Vec<String> {
    if gene.is_none() && rsid.is_none() {
        return Vec::new();
    }
    if closed_by_settings(ctx) {
        return vec![CLOSED.to_owned()];
    }
    let why = Why::without_paths(value);
    let mut lines = Vec::new();
    if let Some(gene) = gene {
        lines.extend(why.gene(gene));
    }
    if let Some(rsid) = rsid {
        for line in why.rsid(rsid, false) {
            if !lines.contains(&line) {
                lines.push(line);
            }
        }
    }
    lines.iter().map(|line| clean(line)).collect()
}

fn gene_status(ctx: &Ctx, value: &Value, gene: &str) -> GeneAssessment {
    if closed_by_settings(ctx) {
        return GeneAssessment::Closed;
    }
    build::gene_assessment(value, gene)
}

fn assessment(value: &Value, ctx: &Ctx, gene: Option<&str>, rsid: Option<&str>) -> Assessment {
    let verdict = gene.map(|g| gene_status(ctx, value, g));
    let gene_status = verdict.as_ref().map(|v| {
        match v {
            GeneAssessment::NotAssessed(GapReason::NotRead) => "not_read",
            GeneAssessment::NotAssessed(GapReason::OutsideScope) => "outside_scope",
            GeneAssessment::NotAssessed(GapReason::Unreadable(_)) => "unreadable",
            GeneAssessment::Partial(GapReason::NotMeasured) => "not_measured",
            GeneAssessment::Closed
            | GeneAssessment::Assessed(_)
            | GeneAssessment::NotAssessed(_)
            | GeneAssessment::Partial(_) => v.word(),
        }
        .to_owned()
    });
    // A closed gene has the verdict `Closed`, so nothing is looked up for it.
    let unread_exon = match (&verdict, gene) {
        (Some(GeneAssessment::NotAssessed(GapReason::NotRead)), Some(gene)) => {
            build::unread_exon(value, gene).map(|x| UnreadExon {
                exon: x.exon,
                callable_share: x.share,
            })
        }
        _ => None,
    };
    let mut not_run = strings(value, "not_run");
    let not_assessed = strings(value, "not_assessed");
    let scope = scope(value);
    let mut partial = scope.as_ref().is_some_and(|s| s.partial)
        || not_assessed
            .iter()
            .any(|s| !build::NOT_ASSESSED.contains(&s.as_str()))
        || matches!(
            verdict,
            Some(GeneAssessment::Partial(_) | GeneAssessment::NotAssessed(_))
        );
    if let Value::Object(root) = value
        && let Some(Value::Object(sections)) = root.get("sections")
    {
        for (key, sec) in sections {
            match build::state(value, key) {
                State::Ok => {}
                State::Missing | State::Stale | State::Failed => partial = true,
                State::Unreadable => {
                    // Older collectors did not include unreadable sections.
                    // Only use a known title, never the file's diagnostic.
                    let title = str_at(sec, &["title"]).unwrap_or(key);
                    if !not_run.contains(&format!("{} (unreadable)", clean(title))) {
                        let label = og_render::chapters::section_of(key)
                            .map_or("Report section", |s| s.title);
                        not_run.push(format!("{label} (unreadable)"));
                    }
                }
            }
        }
    }
    let status = if partial || !not_run.is_empty() {
        AssessmentStatus::PartlyAssessed
    } else {
        AssessmentStatus::Assessed
    };
    Assessment {
        status,
        not_run,
        not_assessed,
        scope,
        gene_status,
        unread_exon,
        why: why(ctx, value, gene, rsid),
    }
}

/// The number of shown findings at each open level.
fn level_counts(shown: &[FindingView], closed: &[String]) -> BTreeMap<String, u32> {
    let mut counts: BTreeMap<String, u32> = Level::ALL
        .into_iter()
        .filter(|l| !closed.iter().any(|c| c == l.name()))
        .map(|l| (l.name().to_owned(), 0))
        .collect();
    for r in shown {
        if let Some(n) = counts.get_mut(r.level) {
            *n += 1;
        }
    }
    counts
}

/// Put the findings of one page into `out`. An answer over the size limit
/// loses whole findings from the end of the page and says how many. A finding
/// is never sent without one of its caveats, so one that is too large by
/// itself is named and passed over.
fn fill_page(
    out: &mut FindingsOutput,
    matching: &[&FindingView],
    shown: &[FindingView],
    offset: usize,
    limit: usize,
    sensitive_closed: bool,
) {
    let page: Vec<&FindingView> = matching.iter().skip(offset).take(limit).copied().collect();
    for take in (0..=page.len()).rev() {
        let sent = &page[..take];
        out.items = sent.iter().map(|r| item(r, shown)).collect();
        out.section_caveats = section_caveats(sent, sensitive_closed);
        out.truncated = take < page.len();
        out.left_out = out.truncated.then_some((page.len() - take) as u32);
        let mut end = offset + take;
        if take == 0
            && let Some(first) = page.first()
        {
            out.too_large = Some(clean(&first.id));
            end += 1;
        }
        out.next_offset = (end < matching.len()).then_some(end as u32);
        if answer_size(out) <= RESPONSE_CAP {
            break;
        }
    }
}

/// The caveats of each section with a finding in `sent`, without the ones
/// that are a finding's own.
fn section_caveats(sent: &[&FindingView], sensitive_closed: bool) -> BTreeMap<String, Vec<String>> {
    let mut out: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for r in sent {
        if sensitive_closed && r.section == "clinical-filter" {
            continue;
        }
        out.entry(r.section.to_owned()).or_insert_with(|| {
            r.caveat
                .iter()
                .filter(|c| !r.finding_caveats.contains(c))
                .map(|c| c.chars().filter(|ch| !ch.is_control()).collect::<String>())
                .filter(|c| !c.is_empty())
                .collect()
        });
    }
    out.retain(|_, v| !v.is_empty());
    out
}

pub fn run(env: &Env, input: FindingsInput) -> Result<FindingsOutput, ToolError> {
    if let Some(g) = &input.gene {
        let ok = !g.is_empty()
            && g.len() <= 20
            && g.starts_with(|c: char| c.is_ascii_uppercase() || c.is_ascii_digit())
            && g.chars()
                .all(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || c == '-');
        if !ok {
            return Err(ToolError::new(
                "invalid_argument",
                "gene must be an HGNC symbol in upper case, for example CYP2C19.",
                &[],
            ));
        }
    }
    if let Some(r) = &input.rsid {
        let ok = r.strip_prefix("rs").is_some_and(|digits| {
            (1..=12).contains(&digits.len()) && digits.bytes().all(|b| b.is_ascii_digit())
        });
        if !ok {
            return Err(ToolError::new(
                "invalid_argument",
                "rsid must be rs and digits, for example rs4988235.",
                &[],
            ));
        }
    }
    let limit = input.limit.unwrap_or(10);
    if !(1..=50).contains(&limit) {
        return Err(ToolError::new(
            "invalid_argument",
            "limit must be between 1 and 50.",
            &[],
        ));
    }
    let offset = input.offset.unwrap_or(0) as usize;
    let (alias, folder) = sample_of(env, input.sample.as_deref())?;
    let lists = env
        .lists
        .as_ref()
        .ok_or_else(|| ToolError::new("not_ready", "The gene lists are not loaded.", &[]))?;
    let mut value = summary(env, &folder).map_err(read_error)?;
    let generated_utc = str_at(&value, &["generated_utc"]);
    if let Some(expected) = input.expected_generated_utc.as_deref()
        && Some(expected) != generated_utc
    {
        return Err(ToolError::new(
            "report_changed",
            "The report generation does not match the requested page.",
            &["Restart from the first page of og_findings."],
        ));
    }
    let generated_utc = generated_utc.map(clean);
    // A file of an earlier run can hold any name the sample had: hidden
    // before a finding can take it up.
    let sample = str_at(&value, &["sample"]).unwrap_or_default().to_owned();
    og_live::results::hide_older_names(&mut value, &[&folder, &sample], &alias);
    let sf = sf_of(env, &folder);
    let unreadable = |_| read_error(ReadError::Unreadable);
    let (open, child) = (opened(env, &alias), is_child(env, &folder));
    Ctx::close_linked_calls(lists, &open, child, sf, &mut value);
    let mut rows = og_live::results::findings(&value).map_err(unreadable)?;
    let mut ctx = Ctx::new(lists, &open, child, sf, &rows);
    while ctx.close_hidden_calls(&mut value) {
        rows = og_live::results::findings(&value).map_err(unreadable)?;
        ctx = Ctx::new(lists, &open, child, sf, &rows);
    }
    let hidden: BTreeSet<&str> = rows
        .iter()
        .filter(|r| !visible(r, &ctx))
        .map(|r| &r.id[..])
        .collect();
    // What is hidden is decided on the whole summary, and the shown rows are
    // built without it, so that no text of theirs tells of it.
    let ((), mut shown) = og_live::results::grouped_findings(
        &ctx.without_hidden(&value),
        |_| (),
        |row, ()| !hidden.contains(&row.id[..]) && visible(row, &ctx),
    )
    .map_err(unreadable)?;
    shown.retain(|row| visible(row, &ctx));
    let closed = ctx.closed();
    let counts = level_counts(&shown, &closed);
    // The planted mistake of the red control: a closed result is counted.
    #[cfg(feature = "planted-count-closed")]
    let counts = {
        let mut counts = counts;
        if !hidden.is_empty()
            && let Some(n) = counts.values_mut().next()
        {
            *n += 1;
        }
        counts
    };
    let matching: Vec<&FindingView> = shown
        .iter()
        .filter(|r| input.level.is_none_or(|l| l.name() == r.level))
        .filter(|r| input.gene.as_deref().is_none_or(|g| has_gene(r, g)))
        .collect();
    let first = offset == 0;
    let mut out = FindingsOutput {
        sample: alias,
        basis: Basis {
            generated_utc,
            clinvar_release: str_at(&value, &["databases", "clinvar_release"]).map(clean),
            og_version: report_version(&value),
            server_version: env.version.clone(),
        },
        notice: format!("{NOTICE} {NOT_COVERED}"),
        closed,
        withheld: ctx.withheld(),
        counts: first.then_some(counts),
        items: Vec::new(),
        section_caveats: BTreeMap::new(),
        total: matching.len() as u32,
        next_offset: None,
        truncated: false,
        left_out: None,
        too_large: None,
        assessment: assessment(&value, &ctx, input.gene.as_deref(), input.rsid.as_deref()),
    };
    fill_page(
        &mut out,
        &matching,
        &shown,
        offset,
        limit as usize,
        ctx.sensitive_closed,
    );
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oversized_visible_evidence_reports_the_omitted_count() {
        let row = FindingView {
            id: "item".to_owned(),
            level: "review",
            level_words: "Review",
            section: "clinvar",
            title: "Synthetic finding".to_owned(),
            text: String::new(),
            gene: None,
            genes: Vec::new(),
            detail: None,
            evidence: (0..24)
                .map(|index| (format!("Field {index}"), "🧪".repeat(512)))
                .collect(),
            caveat: Vec::new(),
            finding_caveats: Vec::new(),
            plan: &[],
            viewer: None,
            close_with_act: false,
            variant_key: None,
        };
        let result = serde_json::to_value(item(&row, &[])).unwrap();
        let kept = result["evidence"].as_array().unwrap();
        let omitted = result["evidence_omitted"].as_u64().unwrap() as usize;
        assert!(!kept.is_empty());
        assert_eq!(kept.len() + omitted, row.evidence.len());
        assert!(answer_size(&result) <= RESPONSE_CAP);
    }

    use crate::policy::tests::{lists, row};
    use crate::policy::{Ctx, Sf, visible};

    fn answer(rows: &[FindingView], ctx: &Ctx, offset: usize, limit: usize) -> FindingsOutput {
        let shown: Vec<FindingView> = rows.iter().filter(|r| visible(r, ctx)).cloned().collect();
        let matching: Vec<&FindingView> = shown.iter().collect();
        let closed = ctx.closed();
        let mut out = FindingsOutput {
            sample: "me".to_owned(),
            basis: Basis {
                generated_utc: None,
                clinvar_release: None,
                og_version: "unknown".to_owned(),
                server_version: "unknown".to_owned(),
            },
            notice: NOTICE.to_owned(),
            counts: Some(level_counts(&shown, &closed)),
            closed,
            withheld: ctx.withheld(),
            items: Vec::new(),
            section_caveats: BTreeMap::new(),
            total: matching.len() as u32,
            next_offset: None,
            truncated: false,
            left_out: None,
            too_large: None,
            assessment: assessment(
                &pycompat::json::loads(r#"{"sections": {}}"#).unwrap(),
                ctx,
                None,
                None,
            ),
        };
        fill_page(
            &mut out,
            &matching,
            &shown,
            offset,
            limit,
            ctx.sensitive_closed,
        );
        out
    }

    /// The bytes of the tool result that carries this answer.
    fn sent_size(out: &FindingsOutput) -> usize {
        let result = CallToolResult::structured(serde_json::to_value(out).unwrap());
        serde_json::to_string(&result).unwrap().len()
    }

    /// The text copy escapes each quote and backslash a second time, so a
    /// text full of them takes more room than two copies of the object.
    #[test]
    fn a_page_full_of_quotes_stays_under_the_limit() {
        let mut fullest = 0;
        for size in (500..4_000).step_by(50) {
            let rows: Vec<FindingView> = (0..10)
                .map(|i| {
                    let mut r = row(&format!("cv-{i}"), "review", Some("CFTR"), "A change");
                    r.finding_caveats = vec!["\"\\".repeat(size / 2)];
                    r
                })
                .collect();
            let ctx = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Shown, &rows);
            let out = answer(&rows, &ctx, 0, 10);
            assert!(!out.items.is_empty());
            assert!(
                sent_size(&out) <= RESPONSE_CAP,
                "{size}: {}",
                sent_size(&out)
            );
            fullest = fullest.max(sent_size(&out));
        }
        assert!(fullest > RESPONSE_CAP * 9 / 10, "{fullest}");
    }

    /// Evidence full of quotes is cut to its share of the answer, so it does
    /// not push out a finding that fits with less of it.
    #[test]
    fn evidence_full_of_quotes_does_not_push_out_its_finding() {
        let mut r = row("cv-1", "review", Some("CFTR"), "A change");
        r.evidence = (0..24)
            .map(|i| (format!("Field {i}"), "\"".repeat(400)))
            .collect();
        r.finding_caveats = vec!["word ".repeat(4_400)];
        let rows = [r];
        let ctx = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Shown, &rows);
        let out = answer(&rows, &ctx, 0, 10);
        assert_eq!(out.too_large, None);
        assert!(!out.items[0].evidence.is_empty());
        assert!(out.items[0].evidence_omitted.is_some());
        assert!(sent_size(&out) <= RESPONSE_CAP);
    }

    /// Two genomes that differ only in a closed result whose gene stands in
    /// one of its caveats and nowhere else. The answers are the same as with
    /// no such result.
    #[test]
    fn a_closed_gene_named_only_in_a_caveat_leaves_no_trace() {
        let genome = |named: Option<&str>| {
            let mut rows = vec![
                row("cv-1", "review", Some("CFTR"), "Pathogenic change in CFTR"),
                row("cv-3", "review", Some("GJB2"), "Pathogenic change in GJB2"),
            ];
            if let Some(gene) = named {
                let mut r = row("cv-2", "review", None, "A change to look at");
                r.finding_caveats = vec![format!("The reads may come from {gene} cDNA.")];
                rows.insert(1, r);
            }
            for r in &mut rows {
                r.caveat = [
                    vec!["The section reads CFTR, BRCA1 and APOE.".to_owned()],
                    r.finding_caveats.clone(),
                ]
                .concat();
            }
            rows
        };
        let said = |named, offset| {
            let rows = genome(named);
            let ctx = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Shown, &rows);
            serde_json::to_string(&answer(&rows, &ctx, offset, 1)).unwrap()
        };
        for offset in 0..3 {
            let none = said(None, offset);
            for gene in ["BRCA1", "APOE"] {
                assert_eq!(said(Some(gene), offset), none, "{gene} at {offset}");
            }
        }
        // An open gene in a caveat hides nothing, and neither does a closed
        // one in the text that the whole section has.
        let rows = genome(Some("GJB2"));
        let ctx = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Shown, &rows);
        assert_eq!(answer(&rows, &ctx, 0, 50).items.len(), 3);
        for text in [
            og_caveat::CONSTRUCT_CAVEAT,
            og_caveat::CONSTRUCT_FLAGGED_CAVEAT,
        ] {
            let mut r = row("cv-4", "review", Some("CFTR"), "Pathogenic change in CFTR");
            r.finding_caveats = vec![text.to_owned()];
            assert!(visible(&r, &ctx), "{text}");
        }
    }

    #[test]
    fn an_answer_over_its_size_leaves_out_whole_findings_and_no_caveat() {
        let caveats = |i: usize, size: usize| {
            vec![
                format!("First caveat of finding {i}."),
                format!("{} end of finding {i}.", "word ".repeat(size / 5)),
            ]
        };
        let mut rows: Vec<FindingView> = (0..20)
            .map(|i| {
                let mut r = row(&format!("cv-{i}"), "review", Some("CFTR"), "A change");
                // The 8th is over the limit by itself.
                r.finding_caveats = caveats(i, if i == 7 { RESPONSE_CAP } else { 6_000 });
                r
            })
            .collect();
        for r in &mut rows {
            r.caveat = r.finding_caveats.clone();
        }
        let ctx = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Shown, &rows);
        let (mut offset, mut sent, mut too_large, mut pages) = (0, Vec::new(), Vec::new(), 0);
        loop {
            let out = answer(&rows, &ctx, offset, 10);
            assert!(sent_size(&out) <= RESPONSE_CAP);
            for item in &out.items {
                let row = rows.iter().find(|r| r.id == item.id).unwrap();
                assert_eq!(item.caveats, row.finding_caveats, "{}", item.id);
            }
            let asked = 10.min(rows.len() - offset);
            let left = out.left_out.unwrap_or(0) as usize;
            assert_eq!(out.items.len() + left, asked, "at {offset}");
            assert_eq!(out.truncated, left > 0);
            sent.extend(out.items.iter().map(|i| i.id.clone()));
            too_large.extend(out.too_large.clone());
            pages += 1;
            assert!(pages <= rows.len(), "the pages do not end");
            match out.next_offset {
                Some(next) => {
                    assert!(next as usize > offset);
                    offset = next as usize;
                }
                None => break,
            }
        }
        assert_eq!(too_large, ["cv-7"]);
        let expected: Vec<String> = rows
            .iter()
            .map(|r| r.id.clone())
            .filter(|id| id != "cv-7")
            .collect();
        assert_eq!(sent, expected);
        // A page that fits says nothing of this.
        let fits = serde_json::to_value(answer(&rows, &ctx, 0, 2)).unwrap();
        for key in ["truncated", "left_out", "too_large"] {
            assert!(fits.get(key).is_none(), "{key}");
        }
    }

    #[test]
    fn og_findings_keeps_nearby_call_and_unphased_combined_caveat() {
        let neighbour = "a called variant chr22:30000405 A>G sits 2 bp away (phase unknown, in the hit's gene); the screen matched the individual change; it is not known whether the nearby change sits on the same copy of the gene, and if it does, it may affect how the ClinVar result is interpreted";
        let joined_note = "combined allele of chr22:30000401 C>T + chr22:30000403 G>C; unphased, so the parts may sit on different haplotypes";
        let summary = pycompat::json::loads(&format!(
            r#"{{"sections":{{"clinvar":{{"state":"ok","data":{{"count":1,"hits":[{{
                "chrom":"chr22","pos":30000401,"ref":"CAG","alt":"TAC","genotype":"het",
                "gene":"SYNTH2","significance":"Pathogenic","stars":1,"dp":35,"gq":60,
                "low_confidence":false,"joined":true,
                "combined_allele":"{joined_note}","neighbour":"{neighbour}"}}]}}}}}}}}"#
        ))
        .unwrap();
        let views = og_live::results::findings(&summary).unwrap();
        let ctx = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Off, &views);
        let out = answer(&views, &ctx, 0, 10);
        assert_eq!(out.items.len(), 1);
        let finding = &out.items[0];
        assert!(
            finding
                .text
                .contains("We do not know whether both changes are on the same copy of the gene."),
            "{finding:?}"
        );
        assert!(
            finding
                .evidence
                .iter()
                .any(|e| e.label == "Nearby call" && e.value == neighbour),
            "{finding:?}"
        );
        let call_ev = finding
            .evidence
            .iter()
            .find(|e| e.label == "Call")
            .expect("expected Call evidence on joined finding");
        assert!(
            call_ev
                .value
                .contains("unphased, so the parts may sit on different haplotypes"),
            "Call evidence lost unphased combined note: {call_ev:?}"
        );
        assert!(
            !call_ev.value.contains(neighbour),
            "Call evidence must not duplicate Nearby call: {call_ev:?}"
        );
    }

    /// The sentence that says what the nearby calls mean is the last one.
    #[test]
    fn og_findings_gives_a_long_nearby_call_note_whole() {
        let tag: Vec<String> = (1..=9)
            .map(|i| format!("chr22:{}:C:T:{i}:unknown:same_gene", 30_000_210 + i))
            .collect();
        let note =
            og_summary::collect::clinvar::neighbour_note_for_gene(tag.join("|").as_bytes(), None)
                .unwrap();
        assert!(note.len() > 700);
        let summary = pycompat::json::loads(&format!(
            r#"{{"sections":{{"clinvar":{{"state":"ok","data":{{"count":1,"hits":[{{
                "chrom":"chr22","pos":30000210,"ref":"C","alt":"T","genotype":"het",
                "gene":"SYNTH2","significance":"Pathogenic","stars":1,"dp":35,"gq":60,
                "low_confidence":false,"neighbour":"{note}"}}]}}}}}}}}"#
        ))
        .unwrap();
        let views = og_live::results::findings(&summary).unwrap();
        let ctx = Ctx::new(&lists(), &BTreeSet::new(), false, Sf::Off, &views);
        let out = answer(&views, &ctx, 0, 10);
        assert!(
            out.items[0]
                .evidence
                .iter()
                .any(|e| e.label == "Nearby call" && e.value == note),
            "{:?}",
            out.items[0]
        );
    }

    #[test]
    fn first_sentences() {
        assert_eq!(first_sentence("One. Two."), "One.");
        assert_eq!(first_sentence("Only one"), "Only one");
    }
}
