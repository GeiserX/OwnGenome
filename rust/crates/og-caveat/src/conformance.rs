//! Static and surface completeness checks for the caveat registry, active
//! surface obligations, and exhaustive section `State` matching.

use crate::{RegistryEntry, split_list};
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

/// A surface tracked in `assets/caveat_surfaces.tsv`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Surface {
    OgBam,
    OgRender,
    OgLive,
    OgLookup,
    OgFacts,
    OgMcp,
}

impl Surface {
    pub fn parse(raw: &str) -> Option<Self> {
        match raw.trim() {
            "og-bam" => Some(Self::OgBam),
            "og-render" => Some(Self::OgRender),
            "og-live" => Some(Self::OgLive),
            "og-lookup" => Some(Self::OgLookup),
            "og-facts" => Some(Self::OgFacts),
            "og-mcp" => Some(Self::OgMcp),
            _ => None,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::OgBam => "og-bam",
            Self::OgRender => "og-render",
            Self::OgLive => "og-live",
            Self::OgLookup => "og-lookup",
            Self::OgFacts => "og-facts",
            Self::OgMcp => "og-mcp",
        }
    }
}

/// A concrete presentation path on one surface.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Presentation {
    CdnaStdout,
    ClinvarText,
    ClinvarHtml,
    GenomeChartMark,
    CpsrText,
    CpsrHtml,
    FindingView,
    FindingLineJs,
    ClinvarTable,
    SectionCard,
    ClinvarSummary,
    ClinvarFact,
    TransPairFact,
    FindingItem,
}

impl Presentation {
    pub fn parse(raw: &str) -> Option<Self> {
        match raw.trim() {
            "cdna-stdout" => Some(Self::CdnaStdout),
            "clinvar-text" => Some(Self::ClinvarText),
            "clinvar-html" => Some(Self::ClinvarHtml),
            "genome-chart-mark" => Some(Self::GenomeChartMark),
            "cpsr-text" => Some(Self::CpsrText),
            "cpsr-html" => Some(Self::CpsrHtml),
            "finding-view" => Some(Self::FindingView),
            "finding-line-js" => Some(Self::FindingLineJs),
            "clinvar-table" => Some(Self::ClinvarTable),
            "section-card" => Some(Self::SectionCard),
            "clinvar-summary" => Some(Self::ClinvarSummary),
            "clinvar-fact" => Some(Self::ClinvarFact),
            "trans-pair-fact" => Some(Self::TransPairFact),
            "finding-item" => Some(Self::FindingItem),
            _ => None,
        }
    }

    pub fn surface(self) -> Surface {
        match self {
            Self::CdnaStdout => Surface::OgBam,
            Self::ClinvarText
            | Self::ClinvarHtml
            | Self::GenomeChartMark
            | Self::CpsrText
            | Self::CpsrHtml => Surface::OgRender,
            Self::FindingView | Self::FindingLineJs | Self::ClinvarTable | Self::SectionCard => {
                Surface::OgLive
            }
            Self::ClinvarSummary => Surface::OgLookup,
            Self::ClinvarFact | Self::TransPairFact => Surface::OgFacts,
            Self::FindingItem => Surface::OgMcp,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::CdnaStdout => "cdna-stdout",
            Self::ClinvarText => "clinvar-text",
            Self::ClinvarHtml => "clinvar-html",
            Self::GenomeChartMark => "genome-chart-mark",
            Self::CpsrText => "cpsr-text",
            Self::CpsrHtml => "cpsr-html",
            Self::FindingView => "finding-view",
            Self::FindingLineJs => "finding-line-js",
            Self::ClinvarTable => "clinvar-table",
            Self::SectionCard => "section-card",
            Self::ClinvarSummary => "clinvar-summary",
            Self::ClinvarFact => "clinvar-fact",
            Self::TransPairFact => "trans-pair-fact",
            Self::FindingItem => "finding-item",
        }
    }
}

/// One row of `assets/caveat_surfaces.tsv`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SurfaceRow {
    pub kind: String,
    pub surface: Surface,
    pub presentation: Presentation,
    pub state: String,
    pub shows: bool,
    pub inherits: Vec<String>,
    pub proof: String,
}

/// One row of `tests/caveat-active.tsv`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ActiveKind {
    pub kind: String,
    pub caveats: Vec<String>,
}

/// Observed rendered output for one `(kind, surface, presentation)` obligation.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct SurfaceObservation {
    pub target_text: String,
    pub control_text: Option<String>,
}

/// Parse `assets/caveat_surfaces.tsv`.
pub fn parse_surfaces(tsv: &str) -> Result<Vec<SurfaceRow>, String> {
    let mut lines = tsv
        .lines()
        .enumerate()
        .filter(|(_, l)| !l.trim().is_empty() && !l.trim_start().starts_with('#'));
    let Some((_, header)) = lines.next() else {
        return Err("caveat_surfaces.tsv is empty".to_owned());
    };
    let expected = [
        "kind",
        "surface",
        "presentation",
        "state",
        "shows",
        "inherits",
        "proof",
    ];
    let cols: Vec<&str> = header.split('\t').collect();
    if cols != expected {
        return Err(format!(
            "caveat_surfaces.tsv header mismatch: got {cols:?}, want {expected:?}"
        ));
    }
    let mut rows = Vec::new();
    for (idx, line) in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 7 {
            return Err(format!(
                "caveat_surfaces.tsv line {}: expected 7 columns, got {}",
                idx + 1,
                fields.len()
            ));
        }
        let surface = Surface::parse(fields[1]).ok_or_else(|| {
            format!(
                "caveat_surfaces.tsv line {}: unknown surface '{}'",
                idx + 1,
                fields[1]
            )
        })?;
        let presentation = Presentation::parse(fields[2]).ok_or_else(|| {
            format!(
                "caveat_surfaces.tsv line {}: unknown presentation '{}'",
                idx + 1,
                fields[2]
            )
        })?;
        if presentation.surface() != surface {
            return Err(format!(
                "caveat_surfaces.tsv line {}: presentation '{}' belongs to '{}', not '{}'",
                idx + 1,
                presentation.as_str(),
                presentation.surface().as_str(),
                surface.as_str()
            ));
        }
        let shows = match fields[4].trim() {
            "yes" => true,
            "no" => false,
            other => {
                return Err(format!(
                    "caveat_surfaces.tsv line {}: shows must be yes or no, not '{other}'",
                    idx + 1
                ));
            }
        };
        rows.push(SurfaceRow {
            kind: fields[0].trim().to_owned(),
            surface,
            presentation,
            state: fields[3].trim().to_owned(),
            shows,
            inherits: split_list(fields[5]),
            proof: fields[6].trim().to_owned(),
        });
    }
    Ok(rows)
}

/// Parse `tests/caveat-active.tsv`.
pub fn parse_active(tsv: &str) -> Result<Vec<ActiveKind>, String> {
    let mut lines = tsv
        .lines()
        .enumerate()
        .filter(|(_, l)| !l.trim().is_empty() && !l.trim_start().starts_with('#'));
    let Some((_, header)) = lines.next() else {
        return Err("caveat-active.tsv is empty".to_owned());
    };
    let cols: Vec<&str> = header.split('\t').collect();
    if cols != ["kind", "caveats"] {
        return Err(format!("caveat-active.tsv header mismatch: got {cols:?}"));
    }
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();
    for (idx, line) in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != 2 {
            return Err(format!(
                "caveat-active.tsv line {}: expected 2 columns, got {}",
                idx + 1,
                fields.len()
            ));
        }
        let kind = fields[0].trim().to_owned();
        if kind.is_empty() || !seen.insert(kind.clone()) {
            return Err(format!(
                "caveat-active.tsv line {}: empty or duplicate kind '{kind}'",
                idx + 1
            ));
        }
        let caveats = split_list(fields[1]);
        if caveats.is_empty() {
            return Err(format!(
                "caveat-active.tsv line {}: active kind '{kind}' lists no caveats",
                idx + 1
            ));
        }
        out.push(ActiveKind { kind, caveats });
    }
    Ok(out)
}

/// Verify static consistency across `caveats.tsv`, `caveat_surfaces.tsv`, and
/// `caveat-active.tsv`.
pub fn check_registry_and_surfaces(
    registry: &[RegistryEntry],
    surfaces: &[SurfaceRow],
    active: &[ActiveKind],
    repo_root: Option<&Path>,
) -> Result<(), Vec<String>> {
    let mut errors = Vec::new();
    let by_id: BTreeMap<&str, &RegistryEntry> =
        registry.iter().map(|e| (e.id.as_str(), e)).collect();
    let active_kinds: BTreeSet<&str> = active.iter().map(|a| a.kind.as_str()).collect();

    for ak in active {
        let shown_rows: Vec<&SurfaceRow> = surfaces
            .iter()
            .filter(|r| r.kind == ak.kind && r.shows)
            .collect();
        if shown_rows.is_empty() {
            errors.push(format!(
                "active kind '{}' has no shows=yes row in caveat_surfaces.tsv",
                ak.kind
            ));
        }
        for caveat_id in &ak.caveats {
            match by_id.get(caveat_id.as_str()) {
                None => errors.push(format!(
                    "active kind '{}' names unknown caveat '{}'",
                    ak.kind, caveat_id
                )),
                Some(entry) => {
                    if !entry.kinds.iter().any(|k| k == &ak.kind) {
                        errors.push(format!(
                            "caveat '{}' does not declare kind '{}' in caveats.tsv",
                            caveat_id, ak.kind
                        ));
                    }
                }
            }
        }
    }

    // A caveat with a second text for a flagged hit: each presentation of the
    // first text says whether it shows the second.
    for ak in active {
        if !ak
            .caveats
            .iter()
            .filter_map(|id| by_id.get(id.as_str()))
            .any(|entry| entry.text_flagged.is_some())
        {
            continue;
        }
        for row in surfaces
            .iter()
            .filter(|r| r.kind == ak.kind && !r.state.ends_with("_flagged"))
        {
            let state = format!("{}_flagged", row.state);
            if !surfaces.iter().any(|r| {
                r.kind == row.kind && r.presentation == row.presentation && r.state == state
            }) {
                errors.push(format!(
                    "no '{state}' row for '{}:{}:{}'",
                    row.kind,
                    row.surface.as_str(),
                    row.presentation.as_str()
                ));
            }
        }
    }

    for row in surfaces {
        if active_kinds.contains(row.kind.as_str()) {
            for parent in &row.inherits {
                if !active_kinds.contains(parent.as_str()) {
                    errors.push(format!(
                        "active row '{}:{}:{}' inherits from inactive kind '{}'",
                        row.kind,
                        row.surface.as_str(),
                        row.presentation.as_str(),
                        parent
                    ));
                }
            }
        }
        if let Some(root) = repo_root
            && !root.join(&row.proof).is_file()
        {
            errors.push(format!(
                "proof path '{}' for '{}:{}:{}' does not exist",
                row.proof,
                row.kind,
                row.surface.as_str(),
                row.presentation.as_str()
            ));
        }
    }

    if errors.is_empty() {
        Ok(())
    } else {
        Err(errors)
    }
}

/// Verify that every `(kind, surface, presentation)` cell of `state` contains the
/// expected caveat text in its target output and omits it in its control output.
/// A `shows=no` cell must omit it in both.
pub fn check_surface_obligations(
    surfaces: &[SurfaceRow],
    kind: &str,
    state: &str,
    expected_text: &str,
    observed: &BTreeMap<(Surface, Presentation), SurfaceObservation>,
) -> Result<(), Vec<String>> {
    let mut errors = Vec::new();
    let rows: Vec<_> = surfaces
        .iter()
        .filter(|r| r.kind == kind && r.state == state)
        .collect();
    if !rows.iter().any(|r| r.shows) {
        errors.push(format!("no shows=yes row for {kind} in state {state}"));
    }
    for row in rows {
        let key = (row.surface, row.presentation);
        let Some(obs) = observed.get(&key) else {
            errors.push(format!(
                "missing observation cell for {kind} on {}:{}",
                row.surface.as_str(),
                row.presentation.as_str()
            ));
            continue;
        };
        let shown = obs.target_text.contains(expected_text);
        if shown && !row.shows {
            errors.push(format!(
                "{}:{} shows the caveat of {kind} in state {state}, and its row says no",
                row.surface.as_str(),
                row.presentation.as_str()
            ));
        }
        if row.shows && !shown {
            errors.push(format!(
                "dropped caveat on {}:{} for {kind}: expected text missing",
                row.surface.as_str(),
                row.presentation.as_str()
            ));
        }
        if let Some(control) = &obs.control_text
            && control.contains(expected_text)
        {
            errors.push(format!(
                "spurious caveat on {}:{} control for {kind}: caveat leaked into negative control",
                row.surface.as_str(),
                row.presentation.as_str()
            ));
        }
    }
    if errors.is_empty() {
        Ok(())
    } else {
        Err(errors)
    }
}

/// Scan `src/` trees of `crates` under `repo_root/rust/crates` and report any
/// `match` or `matches!` over section `State` variants that has a wildcard `_`
/// or catch-all binding arm.
pub fn check_state_matches_exhaustive(
    repo_root: &Path,
    crates: &[&str],
) -> Result<(), Vec<String>> {
    let mut violations = Vec::new();
    for krate in crates {
        let src_dir = repo_root.join("rust/crates").join(krate).join("src");
        collect_rs_files(&src_dir, &mut |path| {
            if let Ok(source) = std::fs::read_to_string(path) {
                let rel = path
                    .strip_prefix(repo_root)
                    .unwrap_or(path)
                    .to_string_lossy();
                violations.extend(find_wildcard_state_matches(&rel, &source));
            }
        });
    }
    if violations.is_empty() {
        Ok(())
    } else {
        Err(violations)
    }
}

fn collect_rs_files(dir: &Path, visit: &mut impl FnMut(&Path)) {
    let Ok(entries) = std::fs::read_dir(dir) else {
        return;
    };
    let mut paths: Vec<_> = entries
        .filter_map(|e| e.ok().map(|entry| entry.path()))
        .collect();
    paths.sort();
    for path in paths {
        if path.is_dir() {
            collect_rs_files(&path, visit);
        } else if path.extension().and_then(|e| e.to_str()) == Some("rs") {
            visit(&path);
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum TokKind {
    Ident(String),
    ColonColon,
    FatArrow,
    LBrace,
    RBrace,
    LParen,
    RParen,
    LBracket,
    RBracket,
    Comma,
    Pipe,
    Bang,
    Star,
    Semi,
    Eq,
    /// A single `.`: the dots of a range are `Other`.
    Dot,
    Question,
    /// The quote of a label or lifetime: char literals are gone by then.
    Quote,
    Other,
}

#[derive(Debug, Clone)]
struct Tok {
    kind: TokKind,
    line: usize,
}

const SECTION_STATE_VARIANTS: [&str; 6] =
    ["Ok", "Stale", "Failed", "Missing", "Unreadable", "Other"];

const EXCLUDED_STATE_ENUMS: [&str; 5] = [
    "RunState",
    "StepState",
    "OpsState",
    "ReportState",
    "FrameState",
];

fn tokenize(src: &str) -> Vec<Tok> {
    let cleaned = strip_comments_and_strings(src);
    let mut bytes = cleaned.clone().into_bytes();
    let mut toks = Vec::new();
    let mut i = 0;
    let mut line = 1usize;
    while i < bytes.len() {
        let b = bytes[i];
        if b == b'\n' {
            line += 1;
            i += 1;
            continue;
        }
        if b.is_ascii_whitespace() {
            i += 1;
            continue;
        }
        // The commas of `collect::<Result<_, _>>()` separate no arms, so its
        // `<` and `>` are read as parentheses. Those of `{ 1 < 2 }` are not its.
        if bytes[i..].starts_with(b"::<") {
            i += 2;
            let (mut angles, mut nested, mut braces) = (0usize, 0usize, 0usize);
            for k in i..bytes.len() {
                let part =
                    |b: Option<&u8>| b.is_some_and(|b| b.is_ascii_alphanumeric() || *b == b'_');
                match bytes[k] {
                    b'{' => braces += 1,
                    b'}' => braces = braces.saturating_sub(1),
                    // A type left to the compiler is no pattern.
                    b'_' if braces == 0 && !part(bytes.get(k - 1)) && !part(bytes.get(k + 1)) => {
                        bytes[k] = b' ';
                    }
                    _ => {}
                }
                match bytes[k] {
                    b'(' | b'[' | b'{' => nested += 1,
                    b')' | b']' | b'}' => nested = nested.saturating_sub(1),
                    b'<' if nested == 0 => angles += 1,
                    b'>' if nested == 0 && bytes[k - 1] != b'-' => angles -= 1,
                    _ => {}
                }
                if angles == 0 {
                    bytes[i] = b'(';
                    bytes[k] = b')';
                    break;
                }
            }
            continue;
        }
        if b == b':' && bytes.get(i + 1) == Some(&b':') {
            toks.push(Tok {
                kind: TokKind::ColonColon,
                line,
            });
            i += 2;
            continue;
        }
        if b == b'=' && bytes.get(i + 1) == Some(&b'>') {
            toks.push(Tok {
                kind: TokKind::FatArrow,
                line,
            });
            i += 2;
            continue;
        }
        if b.is_ascii_alphabetic() || b == b'_' {
            let mut start = i;
            // `r#async` is a name, not the keyword. The prefix stays on it,
            // but not on `r#State`, which is `State`.
            if bytes[i..].starts_with(b"r#")
                && let Some(first) = bytes.get(i + 2)
                && (first.is_ascii_alphabetic() || *first == b'_')
            {
                i += 2;
                if first.is_ascii_uppercase() {
                    start = i;
                }
            }
            while i < bytes.len() && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_') {
                i += 1;
            }
            toks.push(Tok {
                kind: TokKind::Ident(cleaned[start..i].to_owned()),
                line,
            });
            continue;
        }
        let kind = match b {
            b'{' => TokKind::LBrace,
            b'}' => TokKind::RBrace,
            b'(' => TokKind::LParen,
            b')' => TokKind::RParen,
            b'[' => TokKind::LBracket,
            b']' => TokKind::RBracket,
            b',' => TokKind::Comma,
            b'|' => TokKind::Pipe,
            b'!' => TokKind::Bang,
            b'*' => TokKind::Star,
            b';' => TokKind::Semi,
            b'=' => TokKind::Eq,
            b'.' if bytes.get(i + 1) != Some(&b'.') && (i == 0 || bytes[i - 1] != b'.') => {
                TokKind::Dot
            }
            b'?' => TokKind::Question,
            b'\'' => TokKind::Quote,
            _ => TokKind::Other,
        };
        toks.push(Tok { kind, line });
        i += 1;
    }
    toks
}

/// Detect `use ...::State::*;` or `use State::*;` anywhere in the token stream.
fn has_state_glob_import(toks: &[Tok]) -> bool {
    for i in 0..toks.len() {
        if matches!(&toks[i].kind, TokKind::Ident(s) if s == "use") {
            let mut j = i + 1;
            while j < toks.len() && toks[j].kind != TokKind::Semi {
                if matches!(&toks[j].kind, TokKind::Ident(s) if s == "State")
                    && toks
                        .get(j + 1)
                        .is_some_and(|t| t.kind == TokKind::ColonColon)
                    && toks.get(j + 2).is_some_and(|t| t.kind == TokKind::Star)
                {
                    return true;
                }
                j += 1;
            }
        }
    }
    false
}

/// Find the index of the closing delimiter matching the opening delimiter at `open_idx`.
fn find_matching(toks: &[Tok], open_idx: usize) -> Option<usize> {
    let (open, close) = match toks.get(open_idx)?.kind {
        TokKind::LBrace => (TokKind::LBrace, TokKind::RBrace),
        TokKind::LParen => (TokKind::LParen, TokKind::RParen),
        TokKind::LBracket => (TokKind::LBracket, TokKind::RBracket),
        _ => return None,
    };
    let mut depth = 0usize;
    for (idx, tok) in toks.iter().enumerate().skip(open_idx) {
        if tok.kind == open {
            depth += 1;
        } else if tok.kind == close {
            depth -= 1;
            if depth == 0 {
                return Some(idx);
            }
        }
    }
    None
}

/// The first token from `start` on that `wanted` accepts, outside any brackets.
fn find_outside_brackets(
    toks: &[Tok],
    start: usize,
    wanted: impl Fn(&TokKind) -> bool,
) -> Option<usize> {
    let mut i = start;
    while !wanted(&toks.get(i)?.kind) {
        i = find_matching(toks, i).unwrap_or(i) + 1;
    }
    Some(i)
}

/// The `{` that opens the body of an `if`, `match`, `while` or `for`, where
/// `start` is the first token of its condition, value or iterator. A block
/// inside that expression (`match unsafe { f() } { ... }`) and the braces of
/// a `let` pattern are not the body.
fn find_body(toks: &[Tok], start: usize) -> Option<usize> {
    let mut i = start;
    // Whether a `{` here is a block of the expression itself.
    let mut block_next = true;
    loop {
        let mut next_block = false;
        i = match &toks.get(i)?.kind {
            TokKind::LBrace if !block_next => return Some(i),
            TokKind::Semi | TokKind::FatArrow => return None,
            // `!{ ... }`, or the braces of a macro call (`m! { ... }`).
            TokKind::Bang => {
                next_block = true;
                i + 1
            }
            TokKind::Ident(word) => match word.as_str() {
                "let" => {
                    next_block = true;
                    find_outside_brackets(toks, i, |k| *k == TokKind::Eq)? + 1
                }
                "unsafe" | "const" | "async" | "move" => {
                    next_block = true;
                    i + 1
                }
                "if" | "match" | "loop" | "while" | "for" => skip_block_like(toks, i)?,
                _ => i + 1,
            },
            _ => find_matching(toks, i).unwrap_or(i) + 1,
        };
        block_next = next_block;
    }
}

/// The index after the expression at `start`, when it is one that ends a
/// match arm without a comma: a block (also `unsafe`, `const` or with a
/// label), an `if` with its `else` branches, a `match` or a loop.
fn skip_block_like(toks: &[Tok], start: usize) -> Option<usize> {
    let mut i = start;
    loop {
        let body = match &toks.get(i)?.kind {
            TokKind::LBrace => i,
            // `'label:`
            TokKind::Quote => {
                i += 3;
                continue;
            }
            TokKind::Ident(word) => match word.as_str() {
                "unsafe" | "const" | "loop" => {
                    i += 1;
                    continue;
                }
                "match" | "while" => find_body(toks, i + 1)?,
                "for" => {
                    let is_in = |k: &TokKind| matches!(k, TokKind::Ident(s) if s == "in");
                    find_body(toks, find_outside_brackets(toks, i, is_in)? + 1)?
                }
                "if" => {
                    let body = find_body(toks, i + 1)?;
                    let after = find_matching(toks, body)? + 1;
                    if matches!(toks.get(after), Some(Tok { kind: TokKind::Ident(s), .. }) if s == "else")
                    {
                        i = after + 1;
                        continue;
                    }
                    body
                }
                _ => return None,
            },
            _ => return None,
        };
        return Some(find_matching(toks, body)? + 1);
    }
}

/// Whether `pat` cannot be one arm's pattern, because the arm before it was
/// not read to its end: it has a comma outside brackets, or braces that are
/// not the fields of a struct at the end of an alternative.
fn pattern_is_misread(pat: &[Tok]) -> bool {
    let mut i = 0;
    while let Some(tok) = pat.get(i) {
        let end = find_matching(pat, i).unwrap_or(i);
        let after = pat.get(end + 1).map(|t| &t.kind);
        match tok.kind {
            TokKind::Comma => return true,
            TokKind::LBrace if i == 0 || !matches!(after, None | Some(TokKind::Pipe)) => {
                return true;
            }
            _ => i = end + 1,
        }
    }
    false
}

/// Split a `match` body (tokens strictly inside `{ ... }`) into `(pattern_tokens, arm_line)` pairs.
/// Also the lines where an arm could not be read, so one may be hidden there.
fn extract_match_arm_patterns(body: &[Tok]) -> (Vec<(&[Tok], usize)>, Vec<usize>) {
    let mut arms = Vec::new();
    let mut misread = Vec::new();
    let mut i = 0usize;
    while i < body.len() {
        // Find top-level `=>` for this arm.
        let pat_start = i;
        let mut depth = 0usize;
        let mut arrow = None;
        let mut j = i;
        while j < body.len() {
            match body[j].kind {
                TokKind::LBrace | TokKind::LParen | TokKind::LBracket => depth += 1,
                TokKind::RBrace | TokKind::RParen | TokKind::RBracket => {
                    depth = depth.saturating_sub(1);
                }
                TokKind::FatArrow if depth == 0 => {
                    arrow = Some(j);
                    break;
                }
                _ => {}
            }
            j += 1;
        }
        let Some(arrow_idx) = arrow else {
            misread.push(body[pat_start].line);
            break;
        };
        // Strip optional `if <guard>` at depth 0 inside the pattern slice.
        let mut pat_end = arrow_idx;
        let mut pdepth = 0usize;
        for (k, tok) in body[pat_start..arrow_idx].iter().enumerate() {
            match tok.kind {
                TokKind::LBrace | TokKind::LParen | TokKind::LBracket => pdepth += 1,
                TokKind::RBrace | TokKind::RParen | TokKind::RBracket => {
                    pdepth = pdepth.saturating_sub(1);
                }
                TokKind::Ident(ref s) if s == "if" && pdepth == 0 => {
                    pat_end = pat_start + k;
                    break;
                }
                _ => {}
            }
        }
        if pattern_is_misread(&body[pat_start..pat_end]) {
            misread.push(body[pat_start].line);
        }
        if pat_start < pat_end {
            arms.push((&body[pat_start..pat_end], body[pat_start].line));
        }

        // Advance past the arm expression/block to the next arm.
        let mut k = arrow_idx + 1;
        let block_end = skip_block_like(body, k);
        k = block_end.unwrap_or(k);
        let next = body.get(k).map(|t| &t.kind);
        // After a block, only `.` and `?` go on with the same expression.
        // Anything else is the next arm, as in `{ 1 } -1 => ...`.
        if block_end.is_some() && !matches!(next, Some(TokKind::Dot | TokKind::Question)) {
            if next == Some(&TokKind::Comma) {
                k += 1;
            }
        } else {
            let mut edepth = 0usize;
            while k < body.len() {
                match body[k].kind {
                    TokKind::LBrace | TokKind::LParen | TokKind::LBracket => edepth += 1,
                    TokKind::RBrace | TokKind::RParen | TokKind::RBracket => {
                        edepth = edepth.saturating_sub(1);
                    }
                    TokKind::Comma if edepth == 0 => {
                        k += 1;
                        break;
                    }
                    // The arrow of the next arm.
                    TokKind::FatArrow if edepth == 0 => misread.push(body[k].line),
                    _ => {}
                }
                k += 1;
            }
        }
        i = k;
    }
    (arms, misread)
}

fn pattern_matches_section_state(pat: &[Tok], glob_imported: bool) -> bool {
    for (idx, tok) in pat.iter().enumerate() {
        if let TokKind::Ident(ref name) = tok.kind {
            // After the type arguments, if it has any: `State::<>::Ok`.
            let next = match pat.get(idx + 1).map(|t| &t.kind) {
                Some(TokKind::LParen) => find_matching(pat, idx + 1).unwrap_or(idx) + 1,
                _ => idx + 1,
            };
            if name == "State"
                && pat.get(next).is_some_and(|t| t.kind == TokKind::ColonColon)
                && let Some(Tok {
                    kind: TokKind::Ident(var),
                    ..
                }) = pat.get(next + 1)
                && SECTION_STATE_VARIANTS.contains(&var.as_str())
            {
                let prev_excluded = idx >= 2
                    && pat[idx - 1].kind == TokKind::ColonColon
                    && matches!(&pat[idx - 2].kind, TokKind::Ident(p) if EXCLUDED_STATE_ENUMS.contains(&p.as_str()));
                if !prev_excluded {
                    return true;
                }
            }
            let is_result_ok =
                name == "Ok" && pat.get(idx + 1).is_some_and(|t| t.kind == TokKind::LParen);
            if glob_imported
                && SECTION_STATE_VARIANTS.contains(&name.as_str())
                && !is_result_ok
                && !pat
                    .get(idx.wrapping_sub(1))
                    .is_some_and(|t| t.kind == TokKind::ColonColon)
            {
                return true;
            }
        }
    }
    false
}

/// Returns true if a match arm pattern contains a wildcard `_` or an irrefutable
/// lowercase catch-all binding (such as `other`, `st`, `x`).
fn pattern_is_catchall(pat: &[Tok]) -> bool {
    const IGNORED_KEYWORDS: [&str; 6] = ["ref", "mut", "true", "false", "Some", "None"];
    // Split on top-level `|` to inspect each alternative independently.
    let mut start = 0usize;
    let mut depth = 0usize;
    let mut alts = Vec::new();
    for (idx, tok) in pat.iter().enumerate() {
        match tok.kind {
            TokKind::LBrace | TokKind::LParen | TokKind::LBracket => depth += 1,
            TokKind::RBrace | TokKind::RParen | TokKind::RBracket => {
                depth = depth.saturating_sub(1);
            }
            TokKind::Pipe if depth == 0 => {
                alts.push(&pat[start..idx]);
                start = idx + 1;
            }
            _ => {}
        }
    }
    alts.push(&pat[start..]);

    for alt in alts {
        // Skip empty leading `|` alternative (e.g. `| State::Ok`).
        if alt.is_empty() {
            continue;
        }
        // Any bare `_` token anywhere in the pattern (top-level or inside a tuple).
        if alt
            .iter()
            .any(|t| matches!(&t.kind, TokKind::Ident(s) if s == "_"))
        {
            return true;
        }
        // A bare lowercase identifier (optionally preceded by `ref`/`mut`) as the
        // entire alternative is a catch-all binding (`other => ...`).
        let meaningful: Vec<&Tok> = alt
            .iter()
            .filter(
                |t| !matches!(&t.kind, TokKind::Ident(s) if IGNORED_KEYWORDS.contains(&s.as_str())),
            )
            .collect();
        if let [
            Tok {
                kind: TokKind::Ident(name),
                ..
            },
        ] = meaningful.as_slice()
            && name.starts_with(|c: char| c.is_ascii_lowercase())
        {
            return true;
        }
    }
    false
}

/// Token-based scanner that finds `match` and `matches!` expressions over
/// section `State` variants containing wildcard `_` or catch-all binding arms
/// (including block-bodied `_ => { ... }`, `other => ...`, `matches!`, and
/// `use State::*` glob-imported variants). An arm of any `match` that it
/// cannot read is reported too, never passed.
pub fn find_wildcard_state_matches(path: &str, source: &str) -> Vec<String> {
    let toks = tokenize(source);
    let glob = has_state_glob_import(&toks);
    let mut violations = Vec::new();

    for i in 0..toks.len() {
        // 1. `match <expr> { <arms> }`
        if matches!(&toks[i].kind, TokKind::Ident(s) if s == "match")
            && let Some(j) = find_body(&toks, i + 1)
            && let Some(close) = find_matching(&toks, j)
        {
            let (arms, misread) = extract_match_arm_patterns(&toks[j + 1..close]);
            for ln in misread {
                violations.push(format!(
                    "{path}:{ln}: this scanner cannot read the match arm here; write it in a simpler form: {}",
                    source.lines().nth(ln - 1).unwrap_or("").trim()
                ));
            }
            let is_state_match = arms
                .iter()
                .any(|(pat, _)| pattern_matches_section_state(pat, glob));
            if is_state_match {
                for (pat, ln) in arms {
                    if pattern_is_catchall(pat) {
                        violations.push(format!(
                            "{path}:{ln}: catch-all arm in match over State: {}",
                            source.lines().nth(ln - 1).unwrap_or("").trim()
                        ));
                    }
                }
            }
        }

        // 2. `matches!(<expr>, <pattern>)`
        if matches!(&toks[i].kind, TokKind::Ident(s) if s == "matches")
            && toks.get(i + 1).is_some_and(|t| t.kind == TokKind::Bang)
            && toks.get(i + 2).is_some_and(|t| t.kind == TokKind::LParen)
            && let Some(close) = find_matching(&toks, i + 2)
        {
            let inner = &toks[i + 3..close];
            let mut depth = 0usize;
            let mut comma = None;
            for (k, tok) in inner.iter().enumerate() {
                match tok.kind {
                    TokKind::LBrace | TokKind::LParen | TokKind::LBracket => depth += 1,
                    TokKind::RBrace | TokKind::RParen | TokKind::RBracket => {
                        depth = depth.saturating_sub(1);
                    }
                    TokKind::Comma if depth == 0 => {
                        comma = Some(k);
                        break;
                    }
                    _ => {}
                }
            }
            if let Some(c) = comma {
                let mut pat = &inner[c + 1..];
                // Strip trailing `if <guard>` inside `matches!`.
                let mut gdepth = 0usize;
                for (k, tok) in pat.iter().enumerate() {
                    match tok.kind {
                        TokKind::LBrace | TokKind::LParen | TokKind::LBracket => gdepth += 1,
                        TokKind::RBrace | TokKind::RParen | TokKind::RBracket => {
                            gdepth = gdepth.saturating_sub(1);
                        }
                        TokKind::Ident(ref s) if s == "if" && gdepth == 0 => {
                            pat = &pat[..k];
                            break;
                        }
                        _ => {}
                    }
                }
                if pattern_matches_section_state(pat, glob) && pattern_is_catchall(pat) {
                    let ln = toks[i].line;
                    violations.push(format!(
                        "{path}:{ln}: catch-all pattern in matches! over State: {}",
                        source.lines().nth(ln - 1).unwrap_or("").trim()
                    ));
                }
            }
        }
    }
    violations
}

/// Replace string literals, char literals, and line/block comments with spaces
/// while preserving newlines so line numbers stay exact.
fn strip_comments_and_strings(src: &str) -> String {
    let bytes = src.as_bytes();
    let mut out = String::with_capacity(src.len());
    let mut i = 0;
    while i < bytes.len() {
        // Line comment
        if bytes[i] == b'/' && bytes.get(i + 1) == Some(&b'/') {
            while i < bytes.len() && bytes[i] != b'\n' {
                out.push(' ');
                i += 1;
            }
            continue;
        }
        // Block comment
        if bytes[i] == b'/' && bytes.get(i + 1) == Some(&b'*') {
            out.push(' ');
            out.push(' ');
            i += 2;
            let mut nest = 1usize;
            while i < bytes.len() && nest > 0 {
                if bytes[i] == b'/' && bytes.get(i + 1) == Some(&b'*') {
                    nest += 1;
                    out.push(' ');
                    out.push(' ');
                    i += 2;
                } else if bytes[i] == b'*' && bytes.get(i + 1) == Some(&b'/') {
                    nest -= 1;
                    out.push(' ');
                    out.push(' ');
                    i += 2;
                } else {
                    out.push(if bytes[i] == b'\n' { '\n' } else { ' ' });
                    i += 1;
                }
            }
            continue;
        }
        // Raw string literal: r#"..."# or r"..."
        if bytes[i] == b'r'
            && (i == 0 || !(bytes[i - 1].is_ascii_alphanumeric() || bytes[i - 1] == b'_'))
        {
            let mut hashes = 0usize;
            let mut k = i + 1;
            while bytes.get(k) == Some(&b'#') {
                hashes += 1;
                k += 1;
            }
            if bytes.get(k) == Some(&b'"') {
                for _ in i..=k {
                    out.push(' ');
                }
                i = k + 1;
                while i < bytes.len() {
                    if bytes[i] == b'"'
                        && bytes
                            .get(i + 1..i + 1 + hashes)
                            .is_some_and(|s| s.iter().all(|&b| b == b'#'))
                    {
                        for _ in 0..=hashes {
                            out.push(' ');
                        }
                        i += 1 + hashes;
                        break;
                    }
                    out.push(if bytes[i] == b'\n' { '\n' } else { ' ' });
                    i += 1;
                }
                continue;
            }
        }
        // Regular string literal
        if bytes[i] == b'"' {
            out.push(' ');
            i += 1;
            while i < bytes.len() {
                if bytes[i] == b'\\' && i + 1 < bytes.len() {
                    out.push(' ');
                    out.push(if bytes[i + 1] == b'\n' { '\n' } else { ' ' });
                    i += 2;
                    continue;
                }
                let ch = bytes[i];
                out.push(if ch == b'\n' { '\n' } else { ' ' });
                i += 1;
                if ch == b'"' {
                    break;
                }
            }
            continue;
        }
        // Character literal `'a'` or `'\''` (avoid lifetimes like `'a` or `'static`)
        if bytes[i] == b'\'' {
            if bytes.get(i + 1) == Some(&b'\\') {
                // Escaped char literal `'\''`, `'\n'`, `'\x7f'`, etc.
                let mut k = i + 2;
                while k < bytes.len() && bytes[k] != b'\'' && bytes[k] != b'\n' {
                    k += 1;
                }
                if bytes.get(k) == Some(&b'\'') {
                    for _ in i..=k {
                        out.push(' ');
                    }
                    i = k + 1;
                    continue;
                }
            } else if bytes.get(i + 2) == Some(&b'\'') && bytes.get(i + 1) != Some(&b'\n') {
                out.push(' ');
                out.push(' ');
                out.push(' ');
                i += 3;
                continue;
            }
        }
        out.push(bytes[i] as char);
        i += 1;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wildcard_state_scanner_catches_all_catchall_forms_and_passes_exhaustive() {
        let simple_wild = r#"
fn label(st: State) -> &'static str {
    match st {
        State::Ok => "ok",
        State::Stale => "stale",
        _ => "other",
    }
}
"#;
        assert_eq!(
            find_wildcard_state_matches("simple.rs", simple_wild).len(),
            1
        );

        // Block-bodied wildcard arm (Section::done()-like block).
        let block_wild = r#"
fn done(st: State, older: bool) -> (&'static str, Colour) {
    match st {
        State::Stale => ("Stale", Colour::Yellow),
        State::Ok if older => {
            ("In part older", Colour::Yellow)
        }
        _ => {
            ("Complete", Colour::State)
        }
    }
}
"#;
        assert_eq!(
            find_wildcard_state_matches("block_wild.rs", block_wild).len(),
            1,
            "block-bodied `_ => {{ ... }}` must be caught"
        );

        // Catch-all identifier binding (`other => ...`).
        let binding_catchall = r#"
fn label(st: State) -> &'static str {
    match st {
        State::Ok => "ok",
        other => format_state(other),
    }
}
"#;
        assert_eq!(
            find_wildcard_state_matches("binding.rs", binding_catchall).len(),
            1,
            "identifier binding catch-all `other =>` must be caught"
        );

        // `matches!` macro with wildcard on State.
        let matches_macro = r#"
fn is_ok(st: State) -> bool {
    matches!(st, State::Ok | _)
}
"#;
        assert_eq!(
            find_wildcard_state_matches("matches_macro.rs", matches_macro).len(),
            1,
            "matches! with wildcard on State must be caught"
        );

        // Glob-imported `use State::*;` with wildcard arm.
        let glob_import = r#"
use crate::model::State::*;
fn label(st: State) -> &'static str {
    match st {
        Stale => "stale",
        _ => "other",
    }
}
"#;
        assert_eq!(
            find_wildcard_state_matches("glob.rs", glob_import).len(),
            1,
            "glob-imported `use State::*` wildcard must be caught"
        );

        // Exhaustive match with nested match inside arm body stays green.
        let good = r#"
fn label(st: State, extra: Option<u32>) -> &'static str {
    match st {
        State::Ok => {
            match extra {
                Some(1) => "one",
                _ => "ok",
            }
        }
        State::Stale => "stale",
        State::Failed => "failed",
        State::Missing => "missing",
        State::Unreadable => "unreadable",
        State::Other => "other",
    }
}
"#;
        assert!(find_wildcard_state_matches("good.rs", good).is_empty());
    }

    /// An arm whose value is a block or ends in one needs no comma. The arm
    /// after it must still be read on its own.
    #[test]
    fn a_wildcard_after_an_arm_without_a_comma_is_found() {
        let found = |value: &str, next: &str| {
            let source = format!("match st {{\n    State::Ok => {value}\n    {next} => 0,\n}}\n");
            find_wildcard_state_matches("arm.rs", &source)
                .iter()
                .filter(|v| v.starts_with("arm.rs:3:"))
                .count()
        };
        for value in [
            "{ 1 }",
            "{ 1 },",
            "unsafe { f() }",
            "const { 1 }",
            "if old { 1 } else { 2 }",
            "if old { 1 } else if older { 2 } else { 3 }",
            "if let Row { n, .. } = row && let Some(Age { n }) = age { n } else { 2 }",
            "if unsafe { f() } { 1 } else { 2 }",
            "match n { 1 => 2, x => x }",
            "match n { 1 => if old { 1 } else { 2 } x => x }",
            "match unsafe { f() } { 1 => 2, x => x }",
            "match if old { a } else { b } { 1 => 2, x => x }",
            "loop { break 1 }",
            "while n < 0..9 { n += 1; }",
            "while let Some(Row { n }) = rows.next() { f(n); }",
            "for Row { n, .. } in rows { f(n); }",
            "for n in 0.. { f(n); }",
            "'a: loop { break 'a 1 }",
            "'a: { break 'a 1 }",
            // These go on after the block, up to the comma.
            "{ row }.count(),",
            "{ row }.count() + 1,",
            "{ row }? + 1,",
            "if old { a } else { b }.count(),",
            "match n { 1 => a, x => b }.count(),",
            // These do not start with a block.
            "1 + if old { 1 } else { 2 },",
            "-n + { 1 } + 1,",
            "async { 1 },",
            // A block or the braces of a macro call inside the condition.
            "if !{ old } { 1 } else { 2 }",
            "if !{ old } && !{ older } { 1 } else { 2 }",
            "if old && m!{ n } { 1 } else { 2 }",
            "while !{ old } { f(); }",
            "match m!{ a => b } { 1 => 2, x => x }",
            // A name spelled like a keyword.
            "match r#async { 1 => 2, x => x }",
            "if r#match { 1 } else { 2 }",
            "r#if,",
            // The commas between type arguments.
            "rows.collect::<Result<_, fn(u8) -> u8>>()?,",
            "if n == size::<Row<u8, u8>> { 1 } else { 2 }",
            "if f::<{ 1 < 2 }, [u8; 1 << 3]>() { 1 } else { 2 }",
        ] {
            for next in ["_", "other", "State::Stale | _"] {
                assert_eq!(found(value, next), 1, "{value} then {next}");
            }
            assert_eq!(found(value, "State::Stale"), 0, "{value}");
        }
        // A check inside a type argument, and one after it.
        for source in [
            "f::<{ matches!(st, State::Ok | _) }>();",
            "f::<{ 1 < 2 }>(); match st { State::Ok => 1, _ => 0 }",
            "f::<{ 2 > 1 }>(); match st { State::Ok => 1, _ => 0 }",
            "matches!(st, State::<>::Ok | _)",
            "match st { State::<>::Ok => 1, _ => 0 }",
            "matches!(st, Some::<_>(State::Ok) | _)",
        ] {
            let got = find_wildcard_state_matches("arg.rs", source);
            assert_eq!(got.len(), 1, "{source}: {got:?}");
        }
        // A type left to the compiler is no catch-all.
        for source in [
            "matches!(Some(st), Some::<_>(State::Ok))",
            "match st { Ok::<Vec<_>, (_, u8)>(State::Ok) => 1, Err(State::Stale) => 0 }",
        ] {
            let got = find_wildcard_state_matches("arg.rs", source);
            assert!(got.is_empty(), "{source}: {got:?}");
        }
        // Conditions it cannot read: the arm they hide is reported.
        for value in [
            "if n == { 1 } { 1 } else { 2 }",
            "if n == { 1 } && old { 1 } else { 2 },",
            "if old && { older } { f(); }",
            "if n == { row }.count() { 1 } else { 2 }",
            "match -{ n } { 1 => 2, x => x }",
        ] {
            for next in ["_", "other", "State::Stale | _", "State::Stale"] {
                let source = format!("match st {{ State::Ok => {value} {next} => 0, }}");
                let got = find_wildcard_state_matches("arm.rs", &source);
                assert!(
                    got.iter().any(|v| v.contains("cannot read")),
                    "{value} then {next}: {got:?}"
                );
            }
        }
        for (what, arms, bad) in [
            ("name", "State::Ok => 1, r#type => 0", 1),
            ("raw", "r#State::Ok => 1, _ => 0", 1),
            (
                "fields",
                "State::Ok => 1, Row { n, .. } | Age { n } if n => 0",
                0,
            ),
            (
                "bound",
                "State::Ok => 1, r @ Row { .. } => 0, [a, b] => 1",
                0,
            ),
        ] {
            let got = find_wildcard_state_matches("arm.rs", &format!("match st {{ {arms} }}"));
            assert_eq!(got.len(), bad, "{what}: {got:?}");
        }
        // A range or a negative number after a block starts the next arm.
        let ranges = "match (st, n) { (State::Ok, 1) => { 1 } (State::Ok, ..=5) => { 2 } _ => 3 }";
        assert_eq!(find_wildcard_state_matches("range.rs", ranges).len(), 1);
        // The value of the outer match can hold a block.
        let value = "match unsafe { state() } { State::Ok => 1, _ => 0 }";
        assert_eq!(find_wildcard_state_matches("value.rs", value).len(), 1);
    }

    #[test]
    fn surface_obligation_check_fails_when_caveat_dropped_or_leaked() {
        let surfaces = parse_surfaces(crate::SURFACES_TSV).unwrap();
        let mut ok = BTreeMap::new();
        for row in surfaces
            .iter()
            .filter(|r| r.kind == "clinvar.hit" && r.state == "construct_site" && r.shows)
        {
            ok.insert(
                (row.surface, row.presentation),
                SurfaceObservation {
                    target_text: crate::CONSTRUCT_CAVEAT.to_owned(),
                    control_text: Some("clean hit".to_owned()),
                },
            );
        }
        let check = |observed: &BTreeMap<_, _>| {
            check_surface_obligations(
                &surfaces,
                "clinvar.hit",
                "construct_site",
                crate::CONSTRUCT_CAVEAT,
                observed,
            )
        };
        assert!(check(&ok).is_ok());
        // A state with no row checks nothing, so it fails.
        assert!(
            check_surface_obligations(
                &surfaces,
                "clinvar.hit",
                "no_such_state",
                crate::CONSTRUCT_CAVEAT,
                &ok
            )
            .is_err()
        );
        // The cell that shows the first text says no to the second.
        let err = check_surface_obligations(
            &surfaces,
            "clinvar.hit",
            "construct_site_flagged",
            crate::CONSTRUCT_CAVEAT,
            &ok,
        )
        .unwrap_err();
        assert_eq!(
            err.iter().filter(|e| e.contains("its row says no")).count(),
            1,
            "{err:?}"
        );

        // Red control 1: drop caveat on one presentation.
        let mut dropped = ok.clone();
        dropped
            .get_mut(&(Surface::OgFacts, Presentation::ClinvarFact))
            .unwrap()
            .target_text = "no caveat here".to_owned();
        let err = check(&dropped).unwrap_err();
        assert!(
            err.iter().any(|e| e.contains("og-facts:clinvar-fact")),
            "{err:?}"
        );

        // A cell that must not show the text checks its control too.
        let state = "construct_site_flagged";
        let mut quiet: BTreeMap<_, _> = surfaces
            .iter()
            .filter(|r| r.kind == "clinvar.hit" && r.state == state)
            .map(|r| {
                let text = if r.shows {
                    "the text"
                } else {
                    "no caveat here"
                };
                let obs = SurfaceObservation {
                    target_text: text.to_owned(),
                    control_text: Some("clean hit".to_owned()),
                };
                ((r.surface, r.presentation), obs)
            })
            .collect();
        check_surface_obligations(&surfaces, "clinvar.hit", state, "the text", &quiet).unwrap();
        quiet
            .get_mut(&(Surface::OgFacts, Presentation::TransPairFact))
            .unwrap()
            .control_text = Some("the text".to_owned());
        let err = check_surface_obligations(&surfaces, "clinvar.hit", state, "the text", &quiet)
            .unwrap_err();
        assert_eq!(err.len(), 1, "{err:?}");
        assert!(
            err[0].contains("og-facts:trans-pair-fact control"),
            "{err:?}"
        );

        // Red control 2: leak caveat into control.
        let mut leaked = ok;
        leaked
            .get_mut(&(Surface::OgRender, Presentation::GenomeChartMark))
            .unwrap()
            .control_text = Some(crate::CONSTRUCT_CAVEAT.to_owned());
        let err = check(&leaked).unwrap_err();
        assert!(
            err.iter()
                .any(|e| e.contains("og-render:genome-chart-mark")),
            "{err:?}"
        );
    }

    #[test]
    fn a_text_for_flagged_hits_needs_a_row_on_every_presentation() {
        let active = parse_active("kind\tcaveats\nclinvar.hit\tclinvar.construct_site\n").unwrap();
        let mut surfaces = parse_surfaces(crate::SURFACES_TSV).unwrap();
        surfaces.retain(|r| r.kind == "clinvar.hit");
        check_registry_and_surfaces(crate::registry(), &surfaces, &active, None).unwrap();
        surfaces.retain(|r| {
            r.presentation != Presentation::ClinvarSummary || r.state != "construct_site_flagged"
        });
        let err =
            check_registry_and_surfaces(crate::registry(), &surfaces, &active, None).unwrap_err();
        assert!(
            err.iter()
                .any(|e| e.contains("clinvar.hit:og-lookup:clinvar-summary")),
            "{err:?}"
        );
    }

    #[test]
    fn state_scanner_catches_bare_ok_under_glob_import() {
        let glob_bare_ok = r#"
use crate::model::State::*;
fn done(st: State) -> bool {
    match st {
        Ok => true,
        _ => false,
    }
}
"#;
        assert!(
            !find_wildcard_state_matches("glob_ok.rs", glob_bare_ok).is_empty(),
            "bare State::Ok under use State::* with wildcard must fail"
        );

        let glob_result_ok = r#"
use crate::model::State::*;
fn parse(res: Result<u8, u8>) -> u8 {
    match res {
        Ok(v) => v,
        _ => 0,
    }
}
"#;
        assert!(
            find_wildcard_state_matches("glob_result_ok.rs", glob_result_ok).is_empty(),
            "Result::Ok(v) under use State::* must not false-positive"
        );
    }
}
