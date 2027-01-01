//! `og dev reuse check`: every reuse of earlier work goes through `og cache`
//! (docs/design/cache-keys.md, "Enforcement").
//!
//! It scans the step scripts and their libraries, the Nextflow files and the
//! Rust sources for the ways a file is reused without a receipt: a time
//! test (`-nt`, `-ot`, `-newer`, `stat` or `date -r` reading an mtime, an
//! mtime compared or sorted in Rust), an own-output
//! skip (`if have_output … exit 0`, `RUN_FILE`, `RUN_KEY`, `input_stamp`), an
//! index or install marker trusted because it exists, a path another step
//! writes (`assets/output_contract.tsv`) read without `cache_require`, and in
//! Nextflow `readlink -f`, `.exists()`, `storeDir`, a `cache` directive and
//! an index linked into an output. Each site is keyed by file, function
//! (`main` for top-level code, the process in Nextflow), pattern and the
//! site's own text with spaces collapsed, never by line number, so a changed
//! line or a new bypass in an old one's place is a new site. A
//! `cache_require` covers a read only when it comes before the read in the
//! same function, at the read's depth or above, and stops the step when it
//! refuses; one in another function, in a message or after the read covers
//! nothing.
//!
//! `tests/reuse-baseline.tsv` lists the sites that existed when the check
//! landed, one row per site; each rollout pull request removes its own.
//! `tests/reuse-allow.tsv` lists sites that only check a tool finished, a
//! log or a lock, each with a reason. A site in neither fails, and so does a
//! row whose site is gone, so the baseline can only shrink. With `--base
//! REV` it also fails a baseline that grew since REV, a step that dropped
//! its `CACHE_RECIPE`, and a step whose code changed since REV without a
//! raised `CACHE_RECIPE` (a log line, a message or a comment needs none; a
//! message that also runs a command is code, and so is every line of a
//! here-document or of a string over several lines, and an `echo` or
//! `printf` to stdout in a function whose output a script takes, in a block
//! with a pipe or a file after it, or in a `bin/` helper; a commit trailer
//! `Cache-Recipe: same <step> (<reason>)` lets a change that cannot alter
//! the output pass, and `Cache-Recipe: same all (<reason>)` a change to
//! every step at once). A step's code is its own lines, the library
//! functions it calls and the awk programs and `bin/` helpers either names.
//! `--self-test` plants each listed case of the design note in a copy of its
//! file and must catch it.
//!
//! `assets/cache_recipes.tsv` lists each step whose `CACHE_RECIPE` is above
//! 1, as the step scripts set it; a reader takes another step's output as
//! current only at that number. The check fails when the table differs from
//! the scripts, and `--write-baseline` writes it too.
//!
//! A keyed step declares its inputs and outputs in `assets/cache_inputs.tsv`
//! (one row per role, by run), never with an inline `cache_in` or
//! `cache_res`; `cache_step` takes the run's token from them before the
//! step reads anything. The check flags a read of a known input the step's
//! rows do not declare, and a table row or `cache_step` that does not match
//! the scripts (`inputs.rs`).

mod inputs;

pub use inputs::{TABLE, Table};

use regex::{Regex, RegexSet};
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::LazyLock;

const USAGE: &str =
    "usage: og dev reuse check [--root DIR] [--base REV] [--write-baseline] [--self-test]\n";

pub const BASELINE: &str = "tests/reuse-baseline.tsv";
pub const ALLOW: &str = "tests/reuse-allow.tsv";
pub const RECIPES: &str = "assets/cache_recipes.tsv";
const CONTRACT: &str = "assets/output_contract.tsv";

/// (file, function, pattern, site text) → how many lines have that text.
pub type Counts = BTreeMap<(String, String, String, String), usize>;

/// A site's text as the tables hold it: trimmed, spaces collapsed.
pub fn site_text(line: &str) -> String {
    line.split_whitespace().collect::<Vec<_>>().join(" ")
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Lang {
    Bash,
    Nf,
    Rust,
}

fn re(s: &str) -> Regex {
    Regex::new(s).expect("a valid pattern")
}

static BASH: LazyLock<Vec<(&str, Regex)>> = LazyLock::new(|| {
    vec![
        ("nt", re(r"\s-nt\s")),
        ("ot", re(r"\s-ot\s")),
        ("newer", re(r"\s-newer\s")),
        ("mtime-read", re(MTIME_READ)),
        ("run-file", re(r"\bRUN_FILE\b")),
        ("run-key", re(r"\bRUN_KEY\b")),
        ("input-stamp", re(r"\binput_stamp\b")),
        // A keyed step declares its inputs in assets/cache_inputs.tsv.
        ("inline-input", re(r"\bcache_(?:in|in_opt|res|res_opt)\b")),
        (
            "index-guard",
            re(r#"\[\s*!?\s*-[sfe]\s+"?[^\]]*\.(tbi|csi|bai|crai|fai|dict|mmi)\b"#),
        ),
        (
            "marker",
            re(r#"-[sfe]\s+"?[^\s"]*(/DONE|/INSTALLED|\.installed|/RELEASE)\b"#),
        ),
    ]
});

/// A time read from a file's metadata, in a step or in a Nextflow task's
/// script, by the command, whatever its format string or flags: any `stat`
/// call, by its name or a path to it (`/usr/bin/stat`; a size or mode read
/// too, which an allowlist row answers), `date`
/// with `-r` or `--reference` after any other flags, and `find` tests on a
/// time (`-mmin`, `-mtime`, `-amin`, `-atime`, `-cmin`, `-ctime`,
/// `-newerXY`, `-anewer`, `-cnewer`; plain `-newer` is its own pattern).
const MTIME_READ: &str = concat!(
    r#"(?:^|[\s;&|(`$"'/\\])stat\s"#,
    r#"|\bdate\b[^;&|]*\s(?:-[A-Za-z]*r\b|--reference\b)"#,
    r#"|\s-(?:[acm](?:min|time)|[ac]newer|newer[aBcmt]{2})\b"#,
);

static NF: LazyLock<Vec<(&str, Regex)>> = LazyLock::new(|| {
    vec![
        ("readlink-f", re(r"\breadlink\s+-f\b")),
        ("nt", re(r"\s-nt\s")),
        ("ot", re(r"\s-ot\s")),
        ("newer", re(r"\s-newer\s")),
        ("mtime-read", re(MTIME_READ)),
        ("last-modified", re(r"\.lastModified\b")),
        ("exists", re(r"\.exists\(\)")),
        ("store-dir", re(r"\bstoreDir\b")),
        ("cache-directive", re(r#"^\s*cache\s+['"]"#)),
        (
            "index-link",
            re(r"\bln\s+-s\S*\s+.*\$\{?[A-Za-z_]*(index|idx|tbi|csi|bai|crai)[A-Za-z_]*\}?"),
        ),
    ]
});

static RUST: LazyLock<Vec<(&str, Regex)>> = LazyLock::new(|| {
    vec![
        ("modified", re(r"\.modified\(\)")),
        (
            "mtime-order",
            re(r"mtime\w*\([^)]*\)\??\s*[<>]|(sort|max|min)_by\w*\(.*mtime"),
        ),
        (
            "index-open",
            re(r"\bIndexedReader\b|\bwith_index\b|\bReader::open\b"),
        ),
    ]
});

static RUST_MARKER: LazyLock<Regex> =
    LazyLock::new(|| re(r#""(DONE|INSTALLED|\.installed|RELEASE)""#));
static BASH_FN: LazyLock<Regex> =
    LazyLock::new(|| re(r"^\s*(?:function\s+)?([A-Za-z_][A-Za-z0-9_]*)\s*\(\)\s*\{?"));
static NF_FN: LazyLock<Regex> =
    LazyLock::new(|| re(r"^\s*(?:process|workflow|def)\s+([A-Za-z_][A-Za-z0-9_]*)?"));
static RUST_FN: LazyLock<Regex> = LazyLock::new(|| {
    re(
        r"^\s*(?:pub(?:\([^)]*\))?\s+)?(?:const\s+)?(?:async\s+)?(?:unsafe\s+)?fn\s+([A-Za-z_][A-Za-z0-9_]*)",
    )
});
static HAVE_OUTPUT_IF: LazyLock<Regex> = LazyLock::new(|| re(r"\bif\b.*\bhave_output\b"));
static HAVE_OUTPUT_GATE: LazyLock<Regex> = LazyLock::new(|| re(r"\bif\s+!\s*have_output\b"));
static PRESENCE_IF: LazyLock<Regex> = LazyLock::new(|| re(r#"\bif\s+(?:\[\[?|test)\s+-[sfe]\s"#));
// `[ -s "$OUT" ] && exit 0`, and its negation `[ ! -s "$OUT" ] || exit 0`.
static PRESENCE_EXIT: LazyLock<Regex> = LazyLock::new(|| {
    re(
        r#"(?:\[\[?|test)\s+-[sfe]\s[^&|]*&&.*\b(?:exit|return) 0\b|(?:\[\[?|test)\s+!\s*-[sfe]\s[^&|]*\|\|.*\b(?:exit|return) 0\b"#,
    )
});
static VAR_REF: LazyLock<Regex> = LazyLock::new(|| re(r"\$\{?([A-Za-z_][A-Za-z0-9_]*)"));
static REQUIRE: LazyLock<Regex> = LazyLock::new(|| re(r"^(if\s+!\s*)?cache_require\s"));
/// A here-document's start: the dash that lets its end be indented with tabs,
/// and its end word.
static HEREDOC: LazyLock<Regex> =
    LazyLock::new(|| re(r#"^<<(-?)\s*['"\\]?([A-Za-z_][A-Za-z0-9_]*)"#));
static STOP: LazyLock<Regex> =
    LazyLock::new(|| re(r"^(?:exit|return)\s+[1-9][0-9]*\b|^die\b|^fail\b"));
static ASSIGN: LazyLock<Regex> =
    LazyLock::new(|| re(r"^\s*(?:local\s+|export\s+)?([A-Za-z_][A-Za-z0-9_]*)\+?="));

/// The text after the first control operator (`;`, `&`, `|`, a redirection)
/// outside quotes, or None when the line is one plain command.
fn unquoted_tail(t: &str) -> Option<&str> {
    let (mut sq, mut dq, mut esc) = (false, false, false);
    for (i, c) in t.char_indices() {
        if esc {
            esc = false;
            continue;
        }
        match c {
            '\\' if !sq => esc = true,
            '\'' if !dq => sq = !sq,
            '"' if !sq => dq = !dq,
            ';' | '&' | '|' | '>' | '<' if !sq && !dq => return Some(&t[i..]),
            _ => {}
        }
    }
    None
}

/// Whether line `i` is a `cache_require` that stops the step when it
/// refuses: a plain call (cache.sh exits 2), one followed by `|| exit N` or
/// `|| return N` with N above 0, or `if ! cache_require …; then` whose
/// branch starts by stopping. Not one in a message, after `||`, or in a
/// condition that goes on.
fn is_require(lines: &[&str], i: usize) -> bool {
    let t = lines[i].trim();
    let Some(m) = REQUIRE.captures(t) else {
        return false;
    };
    if m.get(1).is_some() {
        let then = t.trim_end().ends_with("then");
        let next = lines.get(i + 1).map(|l| l.trim()).unwrap_or("");
        return then && STOP.is_match(next);
    }
    match unquoted_tail(t) {
        None => true,
        Some(rest) => rest
            .strip_prefix("||")
            .is_some_and(|r| STOP.is_match(r.trim_start()) && unquoted_tail(r).is_none()),
    }
}

/// A block a bash line can sit in.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Block {
    If,
    Loop,
    Case,
}

/// The first word of each command of a bash line outside quotes and the byte
/// it ends at, with the quote state carried from line to line: `;`, `&`, `|`,
/// `(` and `)` end a command, and `;;` ends a `case` arm (returned as `;;`).
/// A comment ends the line. Also whether the line ends in a backslash that
/// joins the next one to it.
fn command_words(line: &str, sq: &mut bool, dq: &mut bool) -> (Vec<(usize, String)>, bool) {
    let mut out = Vec::new();
    let mut word = String::new();
    let mut first = true;
    let mut esc = false;
    let mut prev = ' ';
    let mut chars = line.char_indices().peekable();
    let flush = |at: usize, word: &mut String, first: &mut bool, out: &mut Vec<_>| {
        if *first && !word.is_empty() {
            out.push((at, std::mem::take(word)));
            *first = false;
        }
        word.clear();
    };
    while let Some((at, c)) = chars.next() {
        if esc {
            esc = false;
            prev = c;
            continue;
        }
        if *sq {
            if c == '\'' {
                *sq = false;
            }
            prev = c;
            continue;
        }
        if *dq {
            match c {
                '\\' => esc = true,
                '"' => *dq = false,
                _ => {}
            }
            prev = c;
            continue;
        }
        match c {
            '\\' => {
                esc = true;
                first = false;
            }
            '\'' => {
                *sq = true;
                first = false;
            }
            '"' => {
                *dq = true;
                first = false;
            }
            '#' if prev.is_whitespace() || prev == ';' => break,
            ';' if chars.peek().is_some_and(|n| n.1 == ';') => {
                chars.next();
                flush(at, &mut word, &mut first, &mut out);
                out.push((at + 2, ";;".into()));
                first = true;
            }
            ';' | '&' | '|' | '(' | ')' => {
                flush(at, &mut word, &mut first, &mut out);
                first = true;
            }
            c if c.is_whitespace() => flush(at, &mut word, &mut first, &mut out),
            c => {
                if first {
                    word.push(c);
                }
            }
        }
        prev = c;
    }
    flush(line.len(), &mut word, &mut first, &mut out);
    (out, esc)
}

/// What a bash text is inside of, one for each opening mark not yet closed.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Inside {
    /// `'…'`
    Single,
    /// `$'…'`, where a backslash escapes.
    Ansi,
    /// `"…"`
    Double,
    /// `${…}`
    Brace,
    /// `((…))` or `$((…))`, with its open parentheses.
    Sum(usize),
    /// `(…)` or `$(…)`: commands again, also inside double quotes.
    Commands,
    /// Backquotes: commands too.
    Backquotes,
}

/// The here-documents a bash line opens, in order: the end word, and whether
/// tabs may come before it. `<<` opens one only where bash reads a command:
/// not in quotes, a comment, `${…}` or arithmetic, and `<<<` is a here-string.
/// OPEN holds what the line starts inside of, and then what it ends inside of.
fn here_documents(line: &str, open: &mut Vec<Inside>) -> Vec<(String, bool)> {
    let mut out = Vec::new();
    let mut prev = ' ';
    let mut at = 0;
    while let Some(c) = line[at..].chars().next() {
        let rest = &line[at..];
        let top = open.last().copied();
        let runs = matches!(top, None | Some(Inside::Commands | Inside::Backquotes));
        // How much of the line this step takes.
        let mut n = c.len_utf8();
        match (top, c) {
            (Some(Inside::Single), _) => {
                if c == '\'' {
                    open.pop();
                }
            }
            (_, '\\') => n += rest[1..].chars().next().map_or(0, char::len_utf8),
            (Some(Inside::Ansi), _) => {
                if c == '\'' {
                    open.pop();
                }
            }
            (Some(Inside::Double), '"')
            | (Some(Inside::Brace), '}')
            | (Some(Inside::Commands), ')')
            | (Some(Inside::Backquotes), '`') => {
                open.pop();
            }
            (_, '"') => open.push(Inside::Double),
            (_, '`') => open.push(Inside::Backquotes),
            (_, '$') if rest.starts_with("$((") => {
                open.push(Inside::Sum(0));
                n = 3;
            }
            (_, '$') if rest.starts_with("$(") => {
                open.push(Inside::Commands);
                n = 2;
            }
            (_, '$') if rest.starts_with("${") => {
                open.push(Inside::Brace);
                n = 2;
            }
            (Some(Inside::Double), _) => {}
            // In `"${x:-it's}"` the apostrophe is text.
            (Some(Inside::Brace), '\'')
                if open.len() > 1 && open[open.len() - 2] == Inside::Double => {}
            (_, '$') if rest.starts_with("$'") => {
                open.push(Inside::Ansi);
                n = 2;
            }
            (_, '\'') => open.push(Inside::Single),
            (Some(Inside::Sum(0)), ')') => {
                open.pop();
                n = if rest.starts_with("))") { 2 } else { 1 };
            }
            (Some(Inside::Sum(k)), '(' | ')') => {
                open.pop();
                open.push(Inside::Sum(if c == '(' { k + 1 } else { k - 1 }));
            }
            (_, '#') if runs && (prev.is_whitespace() || ";&|()".contains(prev)) => break,
            (_, '(') if runs && rest.starts_with("((") => {
                open.push(Inside::Sum(0));
                n = 2;
            }
            (_, '(') if runs => open.push(Inside::Commands),
            (_, '<') if runs && rest.starts_with("<<<") => n = 3,
            (_, '<') if runs && rest.starts_with("<<") => {
                n = 2;
                if let Some(m) = HEREDOC.captures(rest) {
                    out.push((m[2].to_owned(), &m[1] == "-"));
                }
            }
            _ => {}
        }
        prev = c;
        at += n;
    }
    out
}

/// What each line of a bash script is.
struct Lexed {
    /// The branches the line's commands sit in, outermost first, each from
    /// the byte where it starts to hold: `else cat x` starts in the branch
    /// of the `then` above it, and its `cat` runs in the branch of the
    /// `else`.
    branches: Vec<Vec<(usize, Vec<usize>)>>,
    /// The line starts as literal text: inside a here-document, or in a
    /// quote that spans lines.
    literal: Vec<bool>,
    /// The next line goes on with this one: a quote is open at its end, or
    /// it ends in a backslash.
    goes_on: Vec<bool>,
}

impl Lexed {
    /// The branches of what line `i` has at byte `at`.
    fn branch(&self, i: usize, at: usize) -> &[usize] {
        self.branches[i]
            .iter()
            .rev()
            .find(|(from, _)| *from <= at)
            .map_or(&[], |(_, b)| b)
    }
}

/// Reads LINES as bash does. Each `then`, `elif`, `else`, loop body and
/// `case` arm opens a branch of its own, so a command runs whenever an
/// earlier one does only when that one's branches are a prefix of its own. A
/// literal line opens nothing, and no command in it runs.
fn lexical(lines: &[&str]) -> Lexed {
    let mut out = Lexed {
        branches: Vec::with_capacity(lines.len()),
        literal: Vec::with_capacity(lines.len()),
        goes_on: Vec::with_capacity(lines.len()),
    };
    let mut stack: Vec<(Block, Option<usize>)> = Vec::new();
    let mut next = 0usize;
    let (mut sq, mut dq) = (false, false);
    // The here-documents the line above opened, in order: the end word, and
    // whether tabs may come before it.
    let mut heredocs: VecDeque<(String, bool)> = VecDeque::new();
    let mut inside = Vec::new();
    let held = |stack: &[(Block, Option<usize>)]| -> Vec<usize> {
        stack.iter().filter_map(|f| f.1).collect()
    };
    let mut open = |stack: &mut Vec<(Block, Option<usize>)>, kind: Block| {
        if let Some(top) = stack.last_mut()
            && top.0 == kind
        {
            next += 1;
            top.1 = Some(next);
        }
    };
    for line in lines {
        let mut branches = vec![(0, held(&stack))];
        if let Some((end, tabs)) = heredocs.front() {
            out.branches.push(branches);
            out.literal.push(true);
            out.goes_on.push(false);
            let text = if *tabs {
                line.trim_start_matches('\t')
            } else {
                line
            };
            if text == end {
                heredocs.pop_front();
            }
            continue;
        }
        heredocs.extend(here_documents(line, &mut inside));
        out.literal.push(sq || dq);
        let in_case_arm = |stack: &Vec<(Block, Option<usize>)>| {
            stack
                .last()
                .is_some_and(|f| f.0 == Block::Case && f.1.is_none())
        };
        let was_quoted = sq || dq;
        let (words, joined) = command_words(line, &mut sq, &mut dq);
        out.goes_on.push(joined || sq || dq);
        if was_quoted {
            out.branches.push(branches);
            continue;
        }
        for (at, w) in words {
            match w.as_str() {
                "if" => stack.push((Block::If, None)),
                "then" | "elif" | "else" => open(&mut stack, Block::If),
                "fi" => {
                    if stack.last().is_some_and(|f| f.0 == Block::If) {
                        stack.pop();
                    }
                }
                "for" | "while" | "until" | "select" => stack.push((Block::Loop, None)),
                "do" => open(&mut stack, Block::Loop),
                "done" => {
                    if stack.last().is_some_and(|f| f.0 == Block::Loop) {
                        stack.pop();
                    }
                }
                "case" => stack.push((Block::Case, None)),
                "esac" => {
                    if stack.last().is_some_and(|f| f.0 == Block::Case) {
                        stack.pop();
                    }
                }
                ";;" => {
                    if let Some(top) = stack.last_mut()
                        && top.0 == Block::Case
                    {
                        top.1 = None;
                    }
                }
                // Any other word where a `case` waits for its next pattern
                // opens an arm.
                _ if in_case_arm(&stack) => open(&mut stack, Block::Case),
                _ => {}
            }
            let now = held(&stack);
            if branches.last().is_some_and(|(_, b)| *b != now) {
                branches.push((at, now));
            }
        }
        out.branches.push(branches);
    }
    out
}

/// Whether a line of an `if` ends the branch above it: its first word is
/// `else`, `elif` or `fi`, whatever follows on the line.
fn ends_branch(line: &str) -> bool {
    let t = line.trim_start();
    let word = t
        .split(|c: char| c.is_whitespace() || matches!(c, ';' | '&' | '|' | ')' | '<' | '>'))
        .next();
    matches!(word, Some("else" | "elif" | "fi"))
}

/// The step of a step script, from its name (`scripts/07-pharmacogenomics.sh` → `07`).
fn script_step(rel: &str) -> Option<String> {
    let name = rel.strip_prefix("scripts/")?;
    if name.contains('/') {
        return None;
    }
    let (n, _) = name.split_once('-')?;
    (n.starts_with(|c: char| c.is_ascii_digit())).then(|| n.to_owned())
}

/// A path from the output contract as a pattern over shell text: `{sample}`
/// and `{family}` stand for any variable, `*` for any name.
#[derive(Clone)]
pub struct ContractPath {
    pub step: String,
    pub re: Regex,
}

/// The contract's paths, with one set to find the few a line may match.
pub struct Contract {
    pub paths: Vec<ContractPath>,
    set: RegexSet,
    /// The assignments of `scripts/lib`, for the undeclared-read check.
    lib: inputs::Lib,
    /// The per-step inputs table.
    pub table: Table,
}

pub fn contract_paths(root: &Path) -> Contract {
    contract_with(root, "")
}

/// [`contract_paths`], with `rows` planted at the end of the inputs table.
fn contract_with(root: &Path, rows: &str) -> Contract {
    let paths = contract_rows(root);
    let set = RegexSet::new(paths.iter().map(|c| c.re.as_str())).expect("valid patterns");
    Contract {
        paths,
        set,
        lib: inputs::Lib::load(root),
        table: Table::load(root, rows),
    }
}

fn contract_rows(root: &Path) -> Vec<ContractPath> {
    let Ok(text) = fs::read_to_string(root.join(CONTRACT)) else {
        return Vec::new();
    };
    let var = r"\$\{?[A-Za-z_][A-Za-z0-9_]*\}?";
    let mut out: BTreeMap<(String, String), ContractPath> = BTreeMap::new();
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() < 5 || c[0] != "file" || c[2] == "-" || !matches!(c[4], "bash" | "both") {
            continue;
        }
        let name = c[1]
            .strip_prefix("{sample}/")
            .or_else(|| c[1].strip_prefix("{family}/"))
            .unwrap_or(c[1]);
        // A name with no fixed folder or stem to anchor on would match any path.
        if !name.contains('/') && !name.contains('_') {
            continue;
        }
        let mut pat = String::new();
        let mut rest = name;
        while !rest.is_empty() {
            if let Some(r) = rest
                .strip_prefix("{sample}")
                .or_else(|| rest.strip_prefix("{family}"))
            {
                pat.push_str(var);
                rest = r;
            } else if let Some(r) = rest.strip_prefix('*') {
                pat.push_str(r#"[^/"\s]*"#);
                rest = r;
            } else {
                let ch = rest.chars().next().unwrap_or_default();
                pat.push_str(&regex::escape(&ch.to_string()));
                rest = &rest[ch.len_utf8()..];
            }
        }
        out.entry((c[2].to_owned(), pat.clone()))
            .or_insert_with(|| ContractPath {
                step: c[2].to_owned(),
                re: re(&format!("{pat}\\b")),
            });
    }
    out.into_values().collect()
}

/// The function each line belongs to, by brace depth (Nextflow, Rust) or by
/// `name() {` … `}` (bash). `main` for top-level code.
fn functions(lang: Lang, lines: &[&str]) -> Vec<String> {
    let mut out = Vec::with_capacity(lines.len());
    let mut cur: Option<String> = None;
    let mut pending: Option<String> = None;
    let mut depth: i64 = 0;
    // A bash function's body ends at a lone `}`, or a lone `)` for a body
    // that runs in a subshell (`name() (`).
    let mut close = "}";
    for line in lines {
        match lang {
            Lang::Bash => {
                if let Some(m) = BASH_FN.captures(line).filter(|_| cur.is_none()) {
                    let name = m[1].to_owned();
                    out.push(name.clone());
                    let t = line.trim_end();
                    close = if t.ends_with("() (") || t.ends_with("()(") {
                        ")"
                    } else {
                        "}"
                    };
                    if !(t.ends_with('}') && t.contains('{')) {
                        cur = Some(name);
                    }
                    continue;
                }
                out.push(cur.clone().unwrap_or_else(|| "main".into()));
                if line.trim_end() == close {
                    cur = None;
                }
            }
            Lang::Nf | Lang::Rust => {
                let start = if lang == Lang::Nf {
                    NF_FN.captures(line).filter(|_| depth == 0).map(|m| {
                        m.get(1)
                            .map_or("workflow".to_owned(), |n| n.as_str().to_owned())
                    })
                } else {
                    RUST_FN
                        .captures(line)
                        .filter(|_| cur.is_none())
                        .map(|m| m[1].to_owned())
                };
                // A signature over several lines opens its body later.
                if let Some(name) = start.or_else(|| pending.take()) {
                    if line.contains('{') {
                        cur = Some(name);
                        depth = 0;
                    } else if !line.trim_end().ends_with(';') {
                        pending = Some(name);
                    }
                }
                out.push(cur.clone().unwrap_or_else(|| "main".into()));
                if cur.is_some() {
                    depth += line.matches('{').count() as i64 - line.matches('}').count() as i64;
                    if depth <= 0 {
                        cur = None;
                        depth = 0;
                    }
                }
            }
        }
    }
    out
}

fn is_comment(lang: Lang, line: &str) -> bool {
    let t = line.trim_start();
    match lang {
        Lang::Bash => t.starts_with('#'),
        Lang::Nf => t.starts_with("//") || t.starts_with("/*") || t.starts_with('*'),
        Lang::Rust => t.starts_with("//"),
    }
}

/// The sites of one file's text.
pub fn scan_text(rel: &str, text: &str, contract: &Contract, counts: &mut Counts) {
    let lang = if rel.ends_with(".sh") {
        Lang::Bash
    } else if rel.ends_with(".nf") {
        Lang::Nf
    } else {
        Lang::Rust
    };
    let mut lines: Vec<&str> = text.lines().collect();
    if lang == Lang::Rust
        && let Some(i) = lines.iter().position(|l| l.trim() == "#[cfg(test)]")
    {
        lines.truncate(i);
    }
    let funcs = functions(lang, &lines);
    // The rest of a Nextflow or Rust file's checks never ask it.
    let lexed = lexical(if lang == Lang::Bash { &lines[..] } else { &[] });
    let mut add = |f: &str, p: &str, site: &str| {
        *counts
            .entry((rel.to_owned(), f.to_owned(), p.to_owned(), site.to_owned()))
            .or_default() += 1;
    };
    let pats: &[(&str, Regex)] = match lang {
        Lang::Bash => &BASH,
        Lang::Nf => &NF,
        Lang::Rust => &RUST,
    };
    let own_step = script_step(rel);
    // The lines that are a guarding cache_require: never one in literal
    // text (a here-document, a quote that spans lines), which runs nothing.
    let requires: Vec<usize> = if lang == Lang::Bash {
        (0..lines.len())
            .filter(|&i| !lexed.literal[i] && !is_comment(lang, lines[i]) && is_require(&lines, i))
            .collect()
    } else {
        Vec::new()
    };
    // Whether a require for contract path `k` (spelled in it, or through a
    // variable `var`) comes before each match of `path` on line `at` in its
    // function, in the branch of that match or one that holds it: one inside
    // an `if` the read is outside of, or in another branch, may not run.
    // Whether require `j` names contract path `k`: spelled in it, through
    // `var`, or through a variable assigned that path earlier in its
    // function.
    let names = |j: usize, k: usize, var: Option<&str>| {
        let p = &contract.paths[k].re;
        p.is_match(lines[j])
            || VAR_REF.captures_iter(lines[j]).any(|m| {
                let n = &m[1];
                var == Some(n)
                    || (0..j).any(|a| {
                        funcs[a] == funcs[j]
                            && p.is_match(lines[a])
                            && ASSIGN.captures(lines[a]).is_some_and(|x| &x[1] == n)
                    })
            })
    };
    let guards = |k: usize, var: Option<&str>, at: usize, path: &Regex| {
        path.find_iter(lines[at]).all(|m| {
            requires.iter().any(|&j| {
                j < at
                    && funcs[j] == funcs[at]
                    && lexed.branch(at, m.start()).starts_with(lexed.branch(j, 0))
                    && names(j, k, var)
            })
        })
    };
    for (i, line) in lines.iter().enumerate() {
        if is_comment(lang, line) {
            continue;
        }
        let f = &funcs[i];
        let site = site_text(line);
        for (name, r) in pats {
            if r.is_match(line) {
                add(f, name, &site);
            }
        }
        if lang == Lang::Rust
            && rel.starts_with("rust/crates/og-setup/")
            && RUST_MARKER.is_match(line)
        {
            add(f, "marker", &site);
        }
        if lang != Lang::Bash {
            continue;
        }
        // The branch an `if` opens, up to its `else`, `elif` or `fi`.
        let branch = || {
            // A one-line `if …; then …; fi` has no branch below it.
            if line.trim_end().ends_with("fi") && line.contains("then") {
                return Vec::new();
            }
            // It is opened on this line or on the one with its `then`; an
            // `if` inside it has an `else` and a `fi` of its own.
            let outer = lexed.branch(i, 0).len();
            let (opened, within) = (i..lines.len().min(i + 7))
                .find_map(|l| {
                    let b = lexed.branches[l].iter().find(|(_, b)| b.len() > outer)?;
                    Some((l, b.1.as_slice()))
                })
                .unwrap_or((i, &[]));
            (i + 1..lines.len())
                .take(6)
                .take_while(|&l| {
                    let at = lexed.branch(l, 0);
                    l <= opened
                        || (at.starts_with(within) && !(at == within && ends_branch(lines[l])))
                })
                .map(|l| lines[l])
                .collect::<Vec<&str>>()
        };
        let exits0 = |b: &[&str]| {
            ["exit 0", "return 0"].iter().any(|e| {
                line.contains(e)
                    || b.iter()
                        .any(|l| l.trim() == *e || l.trim().ends_with(&format!("; {e}")))
            })
        };
        if HAVE_OUTPUT_GATE.is_match(line) {
            // `if ! have_output OUT; then run…`: the tool runs only when its
            // output is missing. A branch that stops with an error is a
            // check that a tool finished, not a skip.
            let b = branch();
            if !b
                .iter()
                .any(|l| l.contains("exit 1") || l.contains("exit 2") || l.contains("return 1"))
            {
                add(f, "have-output-gate", &site);
            }
        } else if HAVE_OUTPUT_IF.is_match(line) {
            if exits0(&branch()) {
                add(f, "have-output-skip", &site);
            }
        } else if (PRESENCE_IF.is_match(line) && exits0(&branch())) || PRESENCE_EXIT.is_match(line)
        {
            add(f, "presence-skip", &site);
        }
        if requires.contains(&i) {
            continue;
        }
        for k in contract.set.matches(line).iter() {
            let c = &contract.paths[k];
            if own_step.as_deref() == Some(c.step.as_str()) {
                continue;
            }
            // A path put in a variable is read where the variable is used:
            // each use in the function must come after a require of it.
            let covered = match ASSIGN.captures(line) {
                Some(m) => {
                    let v = m[1].to_owned();
                    let used = re(&format!(r#"\$\{{?{}\b"#, regex::escape(&v)));
                    let uses: Vec<usize> = (i + 1..lines.len())
                        .filter(|&u| {
                            funcs[u] == funcs[i]
                                && !requires.contains(&u)
                                && !is_comment(lang, lines[u])
                                && !is_message(lines[u].trim())
                                && used.is_match(lines[u])
                        })
                        .collect();
                    // A require of it must follow in the function, and
                    // come before each use.
                    requires
                        .iter()
                        .any(|&j| j > i && funcs[j] == funcs[i] && names(j, k, Some(&v)))
                        && uses.iter().all(|&u| guards(k, Some(&v), u, &used))
                }
                None => guards(k, None, i, &c.re),
            };
            // A keyed step's own row that holds this path covers it: the run
            // keys on the file by content.
            let row = own_step.as_deref().is_some_and(|step| {
                let vars = contract.table.declared(step);
                (0..lines.len()).any(|a| {
                    c.re.is_match(lines[a])
                        && ASSIGN
                            .captures(lines[a])
                            .is_some_and(|x| vars.contains(&x[1]))
                })
            });
            if !covered && !row {
                add(f, &format!("contract-read:{}", c.step), &site);
            }
        }
    }
    // A keyed step that reads an input its rows do not declare.
    if lang == Lang::Bash && own_step.is_some() {
        for (f, i) in inputs::undeclared_reads(rel, &lines, &contract.lib, &contract.table) {
            add(&f, "undeclared-read", &site_text(lines[i]));
        }
    }
}

/// The files the check reads, relative to `root`.
pub fn files(root: &Path) -> Vec<String> {
    let mut out = Vec::new();
    let mut walk = |dir: &str, ext: &str, recurse: bool| {
        let mut stack = vec![root.join(dir)];
        while let Some(d) = stack.pop() {
            let Ok(rd) = fs::read_dir(&d) else { continue };
            for e in rd.flatten() {
                let p = e.path();
                if p.is_dir() {
                    if recurse {
                        stack.push(p);
                    }
                } else if p.extension().is_some_and(|x| x == ext)
                    && let Ok(rel) = p.strip_prefix(root)
                {
                    out.push(rel.to_string_lossy().into_owned());
                }
            }
        }
    };
    walk("scripts", "sh", false);
    walk("scripts/lib", "sh", false);
    walk("modules", "nf", true);
    walk("workflows", "nf", true);
    walk("subworkflows", "nf", true);
    walk("rust/og/src", "rs", true);
    if let Ok(rd) = fs::read_dir(root.join("rust/crates")) {
        let mut crates: Vec<_> = rd.flatten().map(|e| e.file_name()).collect();
        crates.sort();
        for c in crates {
            let c = c.to_string_lossy();
            // og-cache is the one place that may; og-dev is CI, not a step.
            if c != "og-cache" && c != "og-dev" {
                walk(&format!("rust/crates/{c}/src"), "rs", true);
            }
        }
    }
    if root.join("main.nf").is_file() {
        out.push("main.nf".into());
    }
    // The shell callers of og cache (docs/design/cache-keys.md, "Rollout")
    // are the reuse path, not a site.
    out.retain(|f| f != "scripts/lib/cache.sh");
    out.sort();
    out.dedup();
    out
}

pub fn scan(root: &Path) -> Counts {
    let contract = contract_paths(root);
    let mut counts = Counts::new();
    for rel in files(root) {
        if let Ok(text) = fs::read_to_string(root.join(&rel)) {
            scan_text(&rel, &text, &contract, &mut counts);
        }
    }
    counts
}

/// A baseline or allowlist: one row per site (file, function, pattern,
/// site text), and in the allowlist its reason. A site whose text appears
/// twice in its function has two rows.
pub fn read_table(text: &str, reasons: bool) -> Result<Counts, String> {
    let mut out = Counts::new();
    let want = if reasons { 5 } else { 4 };
    for (n, line) in text.lines().enumerate() {
        if line.starts_with('#') || line.trim().is_empty() || line.starts_with("file\t") {
            continue;
        }
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() != want || c[..4].iter().any(|v| v.trim().is_empty()) {
            return Err(format!(
                "line {}: not file, function, pattern, site{}",
                n + 1,
                if reasons { ", reason" } else { "" }
            ));
        }
        if reasons && c[4].trim().is_empty() {
            return Err(format!("line {}: an allowlist row needs a reason", n + 1));
        }
        if site_text(c[3]) != c[3] {
            return Err(format!(
                "line {}: the site is not written as the check writes it (trimmed, spaces collapsed)",
                n + 1
            ));
        }
        let key = (
            c[0].to_owned(),
            c[1].to_owned(),
            c[2].to_owned(),
            c[3].to_owned(),
        );
        *out.entry(key).or_default() += 1;
    }
    Ok(out)
}

fn read_file_table(path: &Path, reasons: bool) -> Result<Counts, String> {
    match fs::read_to_string(path) {
        Ok(t) => read_table(&t, reasons).map_err(|e| format!("{}: {e}", path.display())),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Counts::new()),
        Err(e) => Err(format!("{}: {e}", path.display())),
    }
}

/// Every difference between the sites found and the baseline plus allowlist,
/// for the files in `only` (all when None).
/// The patterns the check reports and never fails on: the undeclared-read
/// check reads bash by variable names, so what it finds is a lead, not a
/// proof, and what it misses is not proof of the reverse (docs/design/
/// cache-keys.md, "What we assume").
pub const WARN_ONLY: &[&str] = &["undeclared-read"];

/// The warn-only sites of `found`, one line each, in `only`'s files when
/// given.
pub fn warnings(found: &Counts, only: Option<&BTreeSet<String>>) -> Vec<String> {
    found
        .keys()
        .filter(|k| WARN_ONLY.contains(&k.2.as_str()))
        .filter(|k| only.is_none_or(|o| o.contains(&k.0)))
        .map(|(file, func, pat, site)| {
            format!(
                "{file}: {func}: {pat}: {site} (a read of a known input this run of the step does not declare in {}; declare it, or say why it is not an input)",
                inputs::TABLE
            )
        })
        .collect()
}

pub fn compare(
    found: &Counts,
    baseline: &Counts,
    allow: &Counts,
    only: Option<&BTreeSet<String>>,
) -> Vec<String> {
    let keys: BTreeSet<_> = found
        .keys()
        .chain(baseline.keys())
        .chain(allow.keys())
        .collect();
    let mut out = Vec::new();
    for k in keys {
        if only.is_some_and(|o| !o.contains(&k.0)) || WARN_ONLY.contains(&k.2.as_str()) {
            continue;
        }
        let (f, b, a) = (
            found.get(k).copied().unwrap_or(0),
            baseline.get(k).copied().unwrap_or(0),
            allow.get(k).copied().unwrap_or(0),
        );
        let (file, func, pat, site) = k;
        if f > b + a {
            out.push(format!(
                "{file}: {func}: {pat}: a new site: {site} ({f} found, {} known). Reuse through og cache (docs/design/cache-keys.md), or list a site that only checks a tool finished in {ALLOW} with a reason.",
                b + a
            ));
        } else if f < b + a {
            let table = if b > 0 { BASELINE } else { ALLOW };
            out.push(format!(
                "{file}: {func}: {pat}: a listed site is gone: {site} ({f} found, {} listed). Remove its row from {table} (og dev reuse check --write-baseline).",
                b + a
            ));
        }
    }
    out
}

fn baseline_text(found: &Counts, allow: &Counts) -> String {
    let mut s = String::from(
        "# tests/reuse-baseline.tsv: the reuse sites that do not go through og cache yet\n\
         # (og dev reuse check, docs/design/cache-keys.md), one row per site with its text. Each\n\
         # rollout pull request removes its own rows; the list only shrinks. Rewrite it with\n\
         # og dev reuse check --write-baseline.\n\
         file\tfunction\tpattern\tsite\n",
    );
    for (k, f) in found
        .iter()
        .filter(|(k, _)| !WARN_ONLY.contains(&k.2.as_str()))
    {
        let n = f.saturating_sub(allow.get(k).copied().unwrap_or(0));
        for _ in 0..n {
            s.push_str(&format!("{}\t{}\t{}\t{}\n", k.0, k.1, k.2, k.3));
        }
    }
    s
}

/// Each step whose script sets a `CACHE_RECIPE` above 1 → that number. A step
/// not listed is at 1, as a file without a receipt counts.
pub fn recipes(root: &Path) -> BTreeMap<String, u64> {
    let mut out = BTreeMap::new();
    for rel in files(root) {
        let (Some(step), Ok(text)) = (script_step(&rel), fs::read_to_string(root.join(&rel)))
        else {
            continue;
        };
        if let Some(n) = recipe_of(&text).ok().flatten().filter(|n| *n > 1) {
            out.insert(step, n);
        }
    }
    out
}

fn recipes_text(rows: &BTreeMap<String, u64>) -> String {
    let mut s = String::from(
        "# assets/cache_recipes.tsv: the CACHE_RECIPE of each step whose number is above 1\n\
         # (docs/design/cache-keys.md). A step not listed is at 1, as a file without a receipt\n\
         # counts. og dev reuse check derives it from the step scripts and fails when it\n\
         # differs; rewrite it with og dev reuse check --write-baseline.\n\
         step\tcache_recipe\n",
    );
    for (step, n) in rows {
        s.push_str(&format!("{step}\t{n}\n"));
    }
    s
}

/// The rows of `assets/cache_recipes.tsv` (none when it is absent).
fn read_recipes(root: &Path) -> Result<BTreeMap<String, u64>, String> {
    let Ok(text) = fs::read_to_string(root.join(RECIPES)) else {
        return Ok(BTreeMap::new());
    };
    let mut out = BTreeMap::new();
    for (n, line) in text.lines().enumerate() {
        if line.starts_with('#') || line == "step\tcache_recipe" || line.is_empty() {
            continue;
        }
        let row = line
            .split_once('\t')
            .and_then(|(s, v)| v.parse::<u64>().ok().map(|v| (s.to_owned(), v)));
        let Some((step, v)) = row else {
            return Err(format!("{RECIPES} line {}: want STEP<TAB>NUMBER", n + 1));
        };
        out.insert(step, v);
    }
    Ok(out)
}

/// Each difference between `assets/cache_recipes.tsv` and the scripts.
fn recipe_table_problems(root: &Path) -> Vec<String> {
    let want = recipes(root);
    let have = match read_recipes(root) {
        Ok(h) => h,
        Err(e) => return vec![e],
    };
    let mut out = Vec::new();
    for step in want.keys().chain(have.keys()).collect::<BTreeSet<_>>() {
        let (w, h) = (want.get(step), have.get(step));
        if w != h {
            out.push(format!(
                "{RECIPES}: step {step} is at {} in its script but {} in the table; rewrite it with og dev reuse check --write-baseline.",
                w.map_or("1 (no CACHE_RECIPE above 1)".to_owned(), u64::to_string),
                h.map_or("absent".to_owned(), u64::to_string),
            ));
        }
    }
    out
}

fn git(root: &Path, args: &[&str]) -> Result<String, String> {
    let out = Command::new("git")
        .arg("-C")
        .arg(root)
        .args(args)
        .output()
        .map_err(|e| format!("git: {e}"))?;
    if out.status.success() {
        Ok(String::from_utf8_lossy(&out.stdout).into_owned())
    } else {
        Err(String::from_utf8_lossy(&out.stderr).trim().to_owned())
    }
}

/// The file at REV, or None when it is not there.
fn at(root: &Path, rev: &str, rel: &str) -> Option<String> {
    git(root, &["show", &format!("{rev}:{rel}")]).ok()
}

/// A message to the terminal or log: one `echo` or `printf` with no
/// redirection into a file, and no pipe, `;`, `&&`, `||` or `&` outside
/// quotes and no command substitution, so it runs nothing else.
fn is_message(t: &str) -> bool {
    if !(t == "echo" || t.starts_with("echo ") || t.starts_with("printf ")) {
        return false;
    }
    // `printf -v VAR` and a `%n` in the format set a variable, however the
    // option is spaced or quoted.
    static COUNT: LazyLock<Regex> = LazyLock::new(|| re(r"%[-+ #0-9.*]*[hlLjzt]*n"));
    if let Some(rest) = t.strip_prefix("printf ")
        && (rest
            .trim_start_matches([' ', '\t', '"', '\'', '\\'])
            .starts_with("-v")
            || COUNT.is_match(rest))
    {
        return false;
    }
    let t = ["1>&2", ">&2", "2>&1", "> /dev/stderr", ">/dev/stderr"]
        .iter()
        .fold(t.to_owned(), |s, r| s.replace(r, ""));
    if unquoted_tail(&t).is_some() {
        return false;
    }
    // `$(…)` and backticks run a command even inside double quotes.
    let (mut sq, mut dq, mut esc) = (false, false, false);
    let b = t.as_bytes();
    for (i, &c) in b.iter().enumerate() {
        if esc {
            esc = false;
            continue;
        }
        match c {
            b'\\' if !sq => esc = true,
            // An apostrophe inside double quotes is text.
            b'\'' if !dq => sq = !sq,
            b'"' if !sq => dq = !dq,
            b'`' if !sq => return false,
            b'$' if !sq && b.get(i + 1) == Some(&b'(') => return false,
            _ => {}
        }
    }
    true
}

/// A line that sets `CACHE_RECIPE` to a number and does nothing else; a
/// comment may follow after a space (`3#x` is no number to bash).
static NUMBER: LazyLock<Regex> =
    LazyLock::new(|| re(r#"^CACHE_RECIPE=(?:([0-9]+)|"([0-9]+)"|'([0-9]+)')(?:\s+#.*)?$"#));

/// Whether a message goes to stderr, so no command takes it as input.
fn to_stderr(t: &str) -> bool {
    let mut rest = t;
    while let Some(tail) = unquoted_tail(rest) {
        if [">&2", "> /dev/stderr", ">/dev/stderr"]
            .iter()
            .any(|r| tail.starts_with(r))
        {
            return true;
        }
        rest = &tail[1..];
    }
    false
}

/// Whether what follows a command takes its output: a pipe, a file, or the
/// `)` of a `$(` around it. Stderr alone and `/dev/null` take nothing, and
/// what a `< <(…)` or a comment holds is not about the output.
fn takes_output(tail: &str) -> bool {
    static NOWHERE: LazyLock<Regex> = LazyLock::new(|| {
        re(
            r"2>>?\s*[^\s;|&)]+|2>&1|[1&]?>\s*(?:&2|/dev/(?:stderr|null)\b)|<\s*<\((?:.*\)|.*$)|\s#.*$",
        )
    });
    let tail = NOWHERE.replace_all(tail, "");
    if tail.trim_start().starts_with(')') {
        return true;
    }
    let mut rest: &str = &tail;
    while let Some(t) = unquoted_tail(rest) {
        // The next command is another one.
        if t.starts_with("||") || t.starts_with([';', '&']) {
            return false;
        }
        if t.starts_with(['|', '>']) {
            return true;
        }
        rest = &t[1..];
    }
    false
}

/// Whether the command before TAIL sends its own output to `/dev/null`, or
/// to stderr when no script reads that (MERGED). A form this does not know
/// (a `$(`, a `#`, stderr in a file) says no.
fn drops_output(tail: &str, merged: bool) -> bool {
    static DROPS: LazyLock<Regex> = LazyLock::new(|| {
        re(concat!(
            r#"^(?:\s+(?:[^\s;|&()<>#`"'\\]|"[^"\\`(]*"|'[^']*')+|\s+2>&1|\s+2>>?\s*/dev/null)*"#,
            r"\s+(?:1?>>?\s*(?:(&2|/dev/stderr)|/dev/null)|&>>?\s*/dev/null)(?:[\s;|&)]|$)",
        ))
    });
    DROPS
        .captures(tail)
        .is_some_and(|m| !merged || m.get(1).is_none())
}

/// `line` without the text in which bash runs nothing: what is in single
/// quotes, escaped or in a comment. From the first `$(`, `${`, `$'` or
/// backtick on, where other rules hold, the line stays as it is.
fn without_plain_text(line: &str) -> String {
    let mut out = String::with_capacity(line.len());
    let mut dq = false;
    let mut rest = line;
    while let Some(c) = rest.chars().next() {
        if c == '`' || ["$(", "${", "$'"].iter().any(|s| rest.starts_with(s)) {
            break;
        }
        let after = &rest[c.len_utf8()..];
        match c {
            '\\' => {
                out.push('_');
                let mut chars = after.chars();
                chars.next();
                rest = chars.as_str();
                continue;
            }
            '\'' if !dq => {
                if let Some((_, after)) = after.split_once('\'') {
                    out.push('_');
                    rest = after;
                    continue;
                }
            }
            '"' => dq = !dq,
            '#' if !dq && (out.is_empty() || out.ends_with(char::is_whitespace)) => return out,
            _ => {}
        }
        out.push(c);
        rest = after;
    }
    out + rest
}

/// Which lines of a bash text sit in a block whose output is taken:
/// `{ … } > file`, `done | sort`, `x=$(` … `)`. The block starts at the line
/// above its end with the same indentation; with none, all lines above count.
fn taken_blocks(lines: &[&str], literal: &[bool]) -> Vec<bool> {
    static END: LazyLock<Regex> = LazyLock::new(|| re(r"^(\}|\)|(?:done|fi|esac)\b)(.*)$"));
    static MIDDLE: LazyLock<Regex> = LazyLock::new(|| re(r"^(?:then|do|else|elif)\b|^#"));
    let indent = |l: &str| l.len() - l.trim_start().len();
    let mut out = vec![false; lines.len()];
    for (i, line) in lines.iter().enumerate() {
        if literal[i] {
            continue;
        }
        let Some(m) = END.captures(line.trim_start()) else {
            continue;
        };
        let start = (0..i).rev().find(|&j| {
            let t = lines[j].trim_start();
            !literal[j] && !t.is_empty() && !MIDDLE.is_match(t) && indent(lines[j]) == indent(line)
        });
        let substituted = &m[1] == ")"
            && start.is_none_or(|j| {
                let t = lines[j].trim_end();
                t.ends_with("$(") || t.ends_with("<(")
            });
        if substituted || takes_output(&m[2]) {
            out[start.unwrap_or(0)..i].fill(true);
        }
    }
    out
}

/// The commands a bash line runs, each with the byte its name ends at. The
/// value of a variable, an argument and quoted text are no command.
fn commands(line: &str) -> Vec<(usize, String)> {
    static NAME: LazyLock<Regex> = LazyLock::new(|| {
        re(
            r"(?:^|[;&|({])\s*(?:(?:if|elif|then|else|do|while|until|time|!|\{)\s+)*(?:[A-Za-z_][A-Za-z0-9_]*\+?=\S*\s+)*([A-Za-z_][A-Za-z0-9_]*)(?:[\s;&|)<>]|$)",
        )
    });
    let (mut sq, mut dq, mut esc) = (false, false, false);
    let mut bare = String::with_capacity(line.len());
    for c in line.chars() {
        let quoted = sq || dq || esc;
        match c {
            _ if esc => esc = false,
            '\\' if !sq => esc = true,
            '\'' if !dq => sq = !sq,
            '"' if !sq => dq = !dq,
            '#' if !quoted && bare.chars().last().is_none_or(char::is_whitespace) => break,
            _ => {}
        }
        if quoted || matches!(c, '\\' | '\'' | '"') {
            // Of the same length, so the bytes are those of the line.
            bare.extend(std::iter::repeat_n('"', c.len_utf8()));
        } else {
            bare.push(c);
        }
    }
    // The pattern of a `case` arm is no command: `a|b) run`.
    let mut from = bare
        .find(')')
        .filter(|end| !bare[..*end].contains('('))
        .map_or(0, |end| end + 1);
    let mut out = Vec::new();
    if from > 0 {
        bare.replace_range(from - 1..from, ";");
        from -= 1;
    }
    while let Some(m) = NAME.captures_at(&bare, from) {
        let name = m.get(1).expect("the group always matches");
        out.push((name.end(), name.as_str().to_owned()));
        from = name.end();
    }
    out
}

/// The functions whose output some script takes: named after `$(`, `<(` or a
/// backtick, called with a pipe or a file after it, or called in a block whose
/// output is taken. A function that such a one calls prints into the same place,
/// unless that call sends its output to `/dev/null`, or to stderr and no script
/// sends stderr where stdout goes.
fn taken_functions(texts: &[String]) -> BTreeSet<String> {
    static INSIDE: LazyLock<Regex> =
        LazyLock::new(|| re(r"(?:\$\(|<\(|`)\s*([A-Za-z_][A-Za-z0-9_]*)"));
    // Stderr sent where stdout goes, to another stream or, with it, to a file.
    static MERGE: LazyLock<Regex> = LazyLock::new(|| re(r"2>&\s*[^\s2-]|\|&|&>|>&\s*[^\s0-9-]"));
    let mut merged = false;
    let mut names = BTreeSet::new();
    let mut calls: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    let mut out = BTreeSet::new();
    for text in texts {
        let lines: Vec<&str> = text.lines().collect();
        names.extend(
            lines
                .iter()
                .filter_map(|l| BASH_FN.captures(l).map(|m| m[1].to_owned())),
        );
        merged |= lines
            .iter()
            .any(|l| !is_comment(Lang::Bash, l) && MERGE.is_match(l));
    }
    for text in texts {
        let lines: Vec<&str> = text.lines().collect();
        let literal = lexical(&lines).literal;
        let taken = taken_blocks(&lines, &literal);
        let funcs = functions(Lang::Bash, &lines);
        for (i, line) in lines.iter().enumerate() {
            if literal[i] || is_comment(Lang::Bash, line) {
                continue;
            }
            out.extend(
                INSIDE
                    .captures_iter(&without_plain_text(line))
                    .map(|m| m[1].to_owned())
                    .filter(|n| names.contains(n)),
            );
            for (end, name) in commands(line) {
                if !names.contains(&name) {
                    continue;
                }
                let tail = &line[end..];
                if takes_output(tail) {
                    out.insert(name.clone());
                } else if drops_output(tail, merged) {
                    continue;
                } else if taken[i] {
                    out.insert(name.clone());
                }
                calls.entry(funcs[i].clone()).or_default().insert(name);
            }
        }
    }
    let mut todo: Vec<String> = out.iter().cloned().collect();
    while let Some(f) = todo.pop() {
        for n in calls.get(&f).into_iter().flatten() {
            if out.insert(n.clone()) {
                todo.push(n.clone());
            }
        }
    }
    out
}

/// Where what a text prints goes.
#[derive(Clone, Copy)]
enum Prints<'a> {
    /// A step or library: to the log, but for the functions whose output is
    /// taken.
    Log(&'a BTreeSet<String>),
    /// A `bin/` helper: to the step that runs it.
    Output,
}

/// The lines of a step or library that can change its output: no blank
/// line, comment, message or line that only sets `CACHE_RECIPE` to a number.
fn significant(text: &str, prints: Prints) -> Vec<String> {
    significant_lines(text, prints)
        .into_iter()
        .map(|(_, l)| l)
        .collect()
}

/// [`significant`], each with its line's index. A line of a here-document or
/// of a quote that spans lines is data, whatever it looks like, and is kept
/// as it stands. A command over several lines is no message: its redirection
/// may come on a later line. Nor is one whose words something reads: only
/// stderr is always the log.
fn significant_lines(text: &str, prints: Prints) -> Vec<(usize, String)> {
    let lines: Vec<&str> = text.lines().collect();
    let lexed = lexical(&lines);
    let block = taken_blocks(&lines, &lexed.literal);
    let funcs = functions(Lang::Bash, &lines);
    let mut out = Vec::new();
    for (i, line) in lines.iter().enumerate() {
        if lexed.literal[i] {
            out.push((i, (*line).to_owned()));
            continue;
        }
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            continue;
        }
        let alone = !lexed.goes_on[i] && (i == 0 || !lexed.goes_on[i - 1]);
        let read = match prints {
            Prints::Log(taken) => block[i] || taken.contains(&funcs[i]),
            Prints::Output => true,
        };
        let message = is_message(t) && (!read || to_stderr(t));
        if !(alone && (message || NUMBER.is_match(t))) {
            out.push((i, t.to_owned()));
        }
    }
    out
}

/// The number the step runs with; None when it sets none. Bash runs on what
/// was set last, by whatever command, so only one form is read as a number:
/// one line in the whole step that sets it and does nothing else. `Err` is
/// the line that sets, reads in or unsets it any other way, or a second time.
/// A message counts too: `printf` can set a variable, so a step names the
/// number only as `$CACHE_RECIPE`. So does literal text, which sets nothing.
fn recipe_of(text: &str) -> Result<Option<u64>, String> {
    // The name anywhere but in `$CACHE_RECIPE` or `${CACHE_RECIPE…}`, or a
    // default assigned inside the braces.
    static WRITES: LazyLock<Regex> =
        LazyLock::new(|| re(r"(^|[^${A-Za-z0-9_])CACHE_RECIPE\b|\{CACHE_RECIPE:?="));
    let lines: Vec<&str> = text.lines().collect();
    let literal = lexical(&lines).literal;
    let mut found = None;
    for (t, literal) in lines.iter().map(|l| l.trim()).zip(literal) {
        if t.starts_with('#') || !WRITES.is_match(t) {
            continue;
        }
        let number = NUMBER.captures(t).filter(|_| !literal).and_then(|m| {
            let v = m.iter().skip(1).flatten().next()?;
            v.as_str().parse().ok()
        });
        if number.is_none() || found.is_some() {
            return Err(t.to_owned());
        }
        found = number;
    }
    Ok(found)
}

/// A library's functions (name → significant body lines) and its top-level lines.
fn lib_parts(text: &str, prints: Prints) -> (BTreeMap<String, Vec<String>>, Vec<String>) {
    let lines: Vec<&str> = text.lines().collect();
    let funcs = functions(Lang::Bash, &lines);
    let mut by: BTreeMap<String, Vec<String>> =
        funcs.iter().map(|f| (f.clone(), Vec::new())).collect();
    for (i, l) in significant_lines(text, prints) {
        by.entry(funcs[i].clone()).or_default().push(l);
    }
    let top = by.remove("main").unwrap_or_default();
    (by, top)
}

static WORD: LazyLock<Regex> = LazyLock::new(|| re(r"[A-Za-z_][A-Za-z0-9_]*"));
static SOURCES: LazyLock<Regex> = LazyLock::new(|| re(r"lib/([A-Za-z0-9_-]+\.sh)"));
/// A helper a step or library function names: an awk program in
/// scripts/lib or a file in bin/ (not og, whose code its version covers).
static HELPERS: LazyLock<Regex> =
    LazyLock::new(|| re(r"\b(scripts/lib/[A-Za-z0-9_.-]+\.awk|bin/[A-Za-z0-9_.-]+)"));

/// A trailer covers only the commit that carries it. Walk one path at a
/// time so an ordinary PR merge that inherits the file from its parent
/// needs no trailer of its own. Include the hash even for an empty message.
fn covered(root: &Path, range: &str, path: &str, step: &str, name: &str) -> Result<bool, String> {
    static SAME: LazyLock<Regex> =
        LazyLock::new(|| re(r"^Cache-Recipe:\s*same\s+(\S+)\s+\(.*\S.*\)\s*$"));
    let log = git(
        root,
        &[
            "--literal-pathspecs",
            "log",
            "-z",
            "--format=%H %P%n%(trailers:key=Cache-Recipe,unfold)",
            range,
            "--",
            path,
        ],
    )?;
    if log.is_empty() {
        return Ok(false);
    }
    for commit in log.split_terminator('\0') {
        let mut lines = commit.lines();
        let mut hashes = lines.next().unwrap_or_default().split_whitespace();
        let Some(id) = hashes.next() else {
            return Ok(false);
        };
        if lines.any(|line| {
            SAME.captures(line).is_some_and(|m| {
                let target = &m[1];
                target == "all" || target == step || target == name
            })
        }) {
            continue;
        }
        // A synthetic PR merge can combine independent changes to the
        // same file. Only a merge with its own edits needs a reason.
        if hashes.count() < 2
            || !git(
                root,
                &[
                    "--literal-pathspecs",
                    "diff-tree",
                    "--cc",
                    "-U0",
                    "--no-ext-diff",
                    "--format=",
                    id,
                    "--",
                    path,
                ],
            )?
            .is_empty()
        {
            return Ok(false);
        }
    }
    // A committed exception cannot describe a local edit.
    Ok(at(root, "HEAD", path) == fs::read_to_string(root.join(path)).ok())
}

/// Each step whose code changed since `base` without a raised CACHE_RECIPE
/// and without a `Cache-Recipe: same` trailer for each contributing edit, and
/// each whose CACHE_RECIPE is gone, lower or not one plain line, which no
/// trailer excuses.
pub fn recipe_check(root: &Path, base: &str) -> Result<Vec<String>, String> {
    let range = format!("{base}..HEAD");
    git(
        root,
        &["rev-parse", "--verify", &format!("{base}^{{commit}}")],
    )?;
    // A helper changed since base: its significant lines differ.
    let mut helper_changed: BTreeMap<String, bool> = BTreeMap::new();
    let mut helper = |rel: &str| -> bool {
        if rel == "bin/og" || rel == "bin/env" {
            return false;
        }
        *helper_changed.entry(rel.to_owned()).or_insert_with(|| {
            let now = fs::read_to_string(root.join(rel)).ok();
            let then = at(root, base, rel);
            match (now, then) {
                (None, None) => false,
                (Some(a), Some(b)) => {
                    significant(&a, Prints::Output) != significant(&b, Prints::Output)
                }
                _ => true,
            }
        })
    };
    // Library functions and top-level lines, now and at base.
    let mut changed_fns: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut changed_top = BTreeSet::new();
    let mut all_fns: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let lib_dir = root.join("scripts/lib");
    let mut libs: Vec<String> = fs::read_dir(&lib_dir)
        .map(|rd| {
            rd.flatten()
                .map(|e| e.file_name().to_string_lossy().into_owned())
                .filter(|n| n.ends_with(".sh"))
                .collect()
        })
        .unwrap_or_default();
    libs.sort();
    let mut steps: Vec<String> = files(root)
        .into_iter()
        .filter(|f| script_step(f).is_some())
        .collect();
    steps.sort();
    // A call that takes the output now and did not at base is itself a
    // changed line, so the scripts of now say it for both sides.
    let texts: Vec<String> = libs
        .iter()
        .map(|l| lib_dir.join(l))
        .chain(steps.iter().map(|s| root.join(s)))
        .filter_map(|p| fs::read_to_string(p).ok())
        .collect();
    let taken = taken_functions(&texts);
    let log = Prints::Log(&taken);
    for lib in &libs {
        let rel = format!("scripts/lib/{lib}");
        let now = lib_parts(
            &fs::read_to_string(root.join(&rel)).unwrap_or_default(),
            log,
        );
        let then = lib_parts(&at(root, base, &rel).unwrap_or_default(), log);
        for (name, body) in &now.0 {
            if then.0.get(name) != Some(body) {
                changed_fns
                    .entry(name.clone())
                    .or_default()
                    .push(rel.clone());
            }
            all_fns.insert(name.clone(), body.clone());
        }
        for name in then.0.keys() {
            if !now.0.contains_key(name) {
                changed_fns
                    .entry(name.clone())
                    .or_default()
                    .push(rel.clone());
            }
        }
        if now.1 != then.1 {
            changed_top.insert(lib.clone());
        }
    }
    // The libraries a text sources, through common.sh's own.
    let sourced = |text: &str| -> BTreeSet<String> {
        let mut out = BTreeSet::new();
        let mut todo: Vec<String> = SOURCES
            .captures_iter(text)
            .map(|m| m[1].to_owned())
            .collect();
        while let Some(l) = todo.pop() {
            if out.insert(l.clone())
                && let Ok(t) = fs::read_to_string(lib_dir.join(&l))
            {
                todo.extend(SOURCES.captures_iter(&t).map(|m| m[1].to_owned()));
            }
        }
        out
    };
    let mut problems = Vec::new();
    for rel in steps {
        let now = fs::read_to_string(root.join(&rel)).unwrap_or_default();
        // Asked of every step, a new one too, so no base ever holds a number
        // that cannot be read.
        let n_now = match recipe_of(&now) {
            Ok(n) => n,
            Err(line) => {
                problems.push(format!(
                    "{rel}: `{line}`: the number the step runs with is not clear. Set CACHE_RECIPE once, as CACHE_RECIPE=<number> on a line of its own, and name it elsewhere only as $CACHE_RECIPE."
                ));
                continue;
            }
        };
        let Some(then) = at(root, base, &rel) else {
            continue;
        };
        let Ok(Some(n_then)) = recipe_of(&then) else {
            continue; // the step takes up receipts in this change
        };
        let Some(n_now) = n_now else {
            problems.push(format!(
                "{rel}: CACHE_RECIPE was {n_then} at {base} and is gone now. A step that keeps receipts keeps its number; raise it instead."
            ));
            continue;
        };
        // An output sealed under this number by the code of back then would
        // count as current again.
        if n_now < n_then {
            problems.push(format!(
                "{rel}: CACHE_RECIPE was {n_then} at {base} and is {n_now} now. The number only goes up: an output of older code sealed under {n_now} would be reused. Raise it above {n_then}."
            ));
            continue;
        }
        if n_now > n_then {
            continue;
        }
        let step = script_step(&rel).unwrap_or_default();
        let name = rel.trim_start_matches("scripts/").to_owned();
        let mut paths = BTreeSet::new();
        let mut why = Vec::new();
        if significant(&now, log) != significant(&then, log) {
            paths.insert(rel.clone());
            why.push("its command lines changed".to_owned());
        }
        // The library functions it calls, directly or through each other. A
        // removed one counts: the same word now runs something else, or
        // nothing.
        let function = |w: &String| all_fns.contains_key(w) || changed_fns.contains_key(w);
        let mut called = BTreeSet::new();
        let mut todo: Vec<String> = significant(&now, log)
            .iter()
            .flat_map(|l| {
                WORD.find_iter(l)
                    .map(|m| m.as_str().to_owned())
                    .collect::<Vec<_>>()
            })
            .filter(function)
            .collect();
        while let Some(f) = todo.pop() {
            if called.insert(f.clone()) {
                for l in all_fns.get(&f).into_iter().flatten() {
                    todo.extend(
                        WORD.find_iter(l)
                            .map(|m| m.as_str().to_owned())
                            .filter(function),
                    );
                }
            }
        }
        let mut hit = Vec::new();
        for f in &called {
            if let Some(files) = changed_fns.get(f) {
                paths.extend(files.iter().cloned());
                hit.push(f.as_str());
            }
        }
        if !hit.is_empty() {
            why.push(format!(
                "library function(s) it calls changed: {}",
                hit.join(", ")
            ));
        }
        // The helpers it names, itself or in a library function it calls.
        let mut text_of = significant(&now, log);
        for f in &called {
            text_of.extend(all_fns.get(f).into_iter().flatten().cloned());
        }
        let helpers: BTreeSet<String> = text_of
            .iter()
            .flat_map(|l| {
                HELPERS
                    .captures_iter(l)
                    .map(|m| m[1].to_owned())
                    .collect::<Vec<_>>()
            })
            .collect();
        let changed: Vec<String> = helpers.into_iter().filter(|h| helper(h)).collect();
        if !changed.is_empty() {
            paths.extend(changed.iter().cloned());
            why.push(format!("helper(s) it runs changed: {}", changed.join(", ")));
        }
        let tops: Vec<_> = sourced(&now).intersection(&changed_top).cloned().collect();
        if !tops.is_empty() {
            paths.extend(tops.iter().map(|lib| format!("scripts/lib/{lib}")));
            why.push(format!("top-level code of {} changed", tops.join(", ")));
        }
        for path in paths {
            if covered(root, &range, &path, &step, &name)? {
                continue;
            }
            problems.push(format!(
                "{rel}: {} since {base}, but CACHE_RECIPE stays {n_now}. Raise it if output can change. Otherwise end each commit editing {path} with \"Cache-Recipe: same {step} (<why the output cannot change>)\".",
                why.join("; ")
            ));
            break;
        }
    }
    Ok(problems)
}

/// The listed cases of the design note, each as the code that had it: the
/// file it goes in, the text planted at its end, the pattern that must
/// catch it, and the rows planted in the inputs table (none for most).
pub const PLANTED: [(&str, &str, &str, &str, &str); 7] = [
    (
        "1 (precheck links the user's index)",
        "modules/local/vcf_precheck/main.nf",
        "process PLANTED_CASE_1 {\n    script:\n    \"\"\"\n    if [ ! -e \"checked/${vcf.name}\" ]; then\n        ln -s \"\\$PWD/${vcf}\" \"checked/${vcf.name}\"\n        ln -s \"\\$PWD/${vcf_index}\" \"checked/${vcf.name}.${index_type}\"\n    fi\n    \"\"\"\n}\n",
        "index-link",
        "",
    ),
    (
        "2 (ClinVar screen reuses a newer normalised copy)",
        "modules/local/clinvar_screen/main.nf",
        "process PLANTED_CASE_2 {\n    script:\n    \"\"\"\n    SRC=\\$(readlink -f ${clinvar})\n    NORM_BESIDE=\"\\${SRC%.vcf.gz}.norm.vcf.gz\"\n    if [ -f \"\\${NORM_BESIDE}\" ] && [ \"\\${NORM_BESIDE}\" -nt \"\\${SRC}\" ]; then\n        CLINVAR_NORM=\"\\${NORM_BESIDE}\"\n    fi\n    \"\"\"\n}\n",
        "readlink-f",
        "",
    ),
    (
        "3 (step 07 passes step 36's outside calls when not empty)",
        "scripts/07-pharmacogenomics.sh",
        "planted_case_3() {\n  OUTSIDE=\"${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv\"\n  if [ -s \"$OUTSIDE\" ]; then\n    PO_ARGS+=(-po \"/genome/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv\")\n  fi\n}\n",
        "contract-read:36",
        "",
    ),
    (
        "4 (step 39 reads a partner's ClinVar hits when they exist)",
        "scripts/39-couple.sh",
        "planted_case_4() {\n  for kind in \"clinvar:clinvar/${s}_clinvar_hits.vcf:06\"; do\n    IFS=: read -r k rel step <<< \"$kind\"\n    if [ -f \"${GENOME_DIR}/${s}/${rel}\" ]; then ARGS+=(\"--${k}\" \"${s}=/genome/${s}/${rel}\"); fi\n  done\n}\n",
        "contract-read:06",
        "",
    ),
    (
        "5 (step 29 keys reuse on a panel's presence)",
        "scripts/29-mutect2-somatic.sh",
        "planted_case_5() {\n  RUN_KEY=\"INTERVALS=${INTERVALS} panel_of_normals=${HAVE_PON}\"\n  if have_output \"$FINAL_OUTPUT\" && [ -f \"$RUN_FILE\" ] && [ \"$(cat \"$RUN_FILE\")\" = \"$RUN_KEY\" ]; then\n    echo \"Output already exists: ${FINAL_OUTPUT}\"\n    exit 0\n  fi\n}\n",
        "have-output-skip",
        "",
    ),
    (
        "6 (a cache_require in a here-document stands before a read of step 36's outside calls)",
        "scripts/07-pharmacogenomics.sh",
        "planted_case_6() {\n  OUTSIDE=\"${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv\"\n  cat <<EOF\ncache_require outside_calls \"$OUTSIDE\" \"scripts/36-pgx-consensus.sh ${SAMPLE}\"\nEOF\n  PO_ARGS+=(-po \"$OUTSIDE\")\n}\n",
        "contract-read:36",
        "",
    ),
    (
        "7 (a step reads a ClinVar it does not declare)",
        "scripts/29-mutect2-somatic.sh",
        "planted_case_7() {\n  cache_step 29 planted\n  run_in \"$BCFTOOLS_IMAGE\" bcftools view -h \"$(cpath \"$PLANTED_CLINVAR\")\" > /dev/null\n}\n",
        "undeclared-read",
        "06\tplanted\tres\tclinvar\t$PLANTED_CLINVAR\n",
    ),
];

/// The sites of `rel` (the file at `root`, with `extra` at its end, and
/// `rows` at the end of the inputs table) that the baseline and allowlist
/// at `root` do not cover.
pub fn check_file(root: &Path, rel: &str, extra: &str, rows: &str) -> Result<Vec<String>, String> {
    let found = scan_file(root, rel, extra, rows)?;
    let only: BTreeSet<String> = [rel.to_owned()].into();
    Ok(compare(
        &found,
        &read_file_table(&root.join(BASELINE), false)?,
        &read_file_table(&root.join(ALLOW), true)?,
        Some(&only),
    ))
}

/// The warnings of `rel`, planted as in [`check_file`].
pub fn warn_file(root: &Path, rel: &str, extra: &str, rows: &str) -> Result<Vec<String>, String> {
    let found = scan_file(root, rel, extra, rows)?;
    let only: BTreeSet<String> = [rel.to_owned()].into();
    Ok(warnings(&found, Some(&only)))
}

fn scan_file(root: &Path, rel: &str, extra: &str, rows: &str) -> Result<Counts, String> {
    let mut text = fs::read_to_string(root.join(rel)).map_err(|e| format!("{rel}: {e}"))?;
    if !text.ends_with('\n') {
        text.push('\n');
    }
    text.push_str(extra);
    let mut found = Counts::new();
    scan_text(rel, &text, &contract_with(root, rows), &mut found);
    Ok(found)
}

/// Plants each listed case in a copy of its file: the check must catch it,
/// by the case's pattern, and must pass the same file unplanted.
pub fn self_test(root: &Path) -> Vec<String> {
    let mut out = Vec::new();
    for (case, rel, extra, pat, rows) in PLANTED {
        if WARN_ONLY.contains(&pat) {
            match warn_file(root, rel, extra, rows) {
                Ok(w) => {
                    let caught = extra.lines().map(site_text).any(|l| {
                        !l.is_empty() && w.iter().any(|x| x.contains(&format!(": {pat}: {l} (")))
                    });
                    if !caught {
                        out.push(format!(
                            "case {case}: the planted fault in {rel} was not reported as {pat}"
                        ));
                    }
                }
                Err(e) => out.push(format!("case {case}: {e}")),
            }
            continue;
        }
        match (
            check_file(root, rel, "", ""),
            check_file(root, rel, extra, rows),
        ) {
            (Ok(clean), Ok(planted)) => {
                if !clean.is_empty() {
                    out.push(format!(
                        "case {case}: {rel} fails the check before the plant: {}",
                        clean.join(" | ")
                    ));
                } else if !planted.iter().any(|p| {
                    // Caught at a line of the plant itself, not elsewhere.
                    p.contains(&format!(": {pat}: a new site: "))
                        && extra
                            .lines()
                            .map(site_text)
                            .any(|l| !l.is_empty() && p.contains(&format!("a new site: {l} (")))
                }) {
                    out.push(format!(
                        "case {case}: the planted fault in {rel} was not caught as {pat}"
                    ));
                }
            }
            (Err(e), _) | (_, Err(e)) => out.push(format!("case {case}: {e}")),
        }
    }
    out
}

pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if args.first().map(String::as_str) != Some("check") {
        let _ = write!(err, "{USAGE}");
        return 2;
    }
    let mut root = PathBuf::from(".");
    let (mut base, mut write_baseline, mut self_test_only) = (None, false, false);
    let mut it = args[1..].iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--root" | "--base" => {
                let Some(v) = it.next() else {
                    let _ = write!(err, "{USAGE}");
                    return 2;
                };
                if a == "--root" {
                    root = PathBuf::from(v);
                } else {
                    base = Some(v.clone());
                }
            }
            "--write-baseline" => write_baseline = true,
            "--self-test" => self_test_only = true,
            "-h" | "--help" => {
                let _ = write!(out, "{USAGE}");
                return 0;
            }
            _ => {
                let _ = writeln!(err, "{USAGE}og dev reuse: unknown argument {a}");
                return 2;
            }
        }
    }
    // A missing or wrong folder has nothing to find, which is no pass.
    if files(&root).is_empty() {
        let _ = writeln!(
            out,
            "FAIL: {}: no step, workflow or Rust source to check there",
            root.display()
        );
        return 1;
    }
    if self_test_only {
        let problems = self_test(&root);
        for p in &problems {
            let _ = writeln!(out, "FAIL: {p}");
        }
        if problems.is_empty() {
            let _ = writeln!(
                out,
                "OK: each of the {} planted cases was caught, and each file passes unplanted",
                PLANTED.len()
            );
            return 0;
        }
        return 1;
    }
    let found = scan(&root);
    let allow = match read_file_table(&root.join(ALLOW), true) {
        Ok(a) => a,
        Err(e) => {
            let _ = writeln!(out, "FAIL: {e}");
            return 1;
        }
    };
    if write_baseline {
        for (rel, text) in [
            (BASELINE, baseline_text(&found, &allow)),
            (RECIPES, recipes_text(&recipes(&root))),
        ] {
            let path = root.join(rel);
            let wrote = path
                .parent()
                .map_or(Ok(()), fs::create_dir_all)
                .and_then(|()| fs::write(&path, text));
            if let Err(e) = wrote {
                let _ = writeln!(err, "og dev reuse: {rel}: {e}");
                return 1;
            }
        }
        return 0;
    }
    let baseline = match read_file_table(&root.join(BASELINE), false) {
        Ok(b) => b,
        Err(e) => {
            let _ = writeln!(out, "FAIL: {e}");
            return 1;
        }
    };
    for w in warnings(&found, None) {
        let _ = writeln!(out, "WARN: {w}");
    }
    let mut problems = compare(&found, &baseline, &allow, None);
    problems.extend(recipe_table_problems(&root));
    problems.extend(inputs::table_problems(
        &root,
        &Table::load(&root, ""),
        &files(&root),
    ));
    if let Some(base) = &base {
        if let Some(old) = at(&root, base, BASELINE) {
            match read_table(&old, false) {
                Ok(old) => {
                    for (k, n) in &baseline {
                        let was = old.get(k).copied().unwrap_or(0);
                        if *n > was {
                            problems.push(format!(
                                "{BASELINE}: {} {} {}: {} grew from {was} to {n} row(s) since {base}; the baseline only shrinks. Reuse through og cache, or list a site that only checks a tool finished in {ALLOW} with a reason.",
                                k.0, k.1, k.2, k.3
                            ));
                        }
                    }
                }
                Err(e) => problems.push(format!("{BASELINE} at {base}: {e}")),
            }
        }
        match recipe_check(&root, base) {
            Ok(p) => problems.extend(p),
            Err(e) => problems.push(format!("cannot compare with {base}: {e}")),
        }
    }
    for p in &problems {
        let _ = writeln!(out, "FAIL: {p}");
    }
    if problems.is_empty() {
        let n: usize = baseline.values().sum();
        let _ = writeln!(
            out,
            "OK: every reuse goes through og cache, apart from {n} baseline site(s) in {BASELINE} and {} allowed in {ALLOW}",
            allow.values().sum::<usize>()
        );
        0
    } else {
        1
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn messages_are_messages_and_redirections_are_not() {
        assert!(is_message("echo \"Output already exists: ${OUT}\""));
        assert!(is_message("echo \"x > y\" >&2"));
        assert!(is_message("printf 'a|b\\n' >&2"));
        assert!(!is_message("echo \"$KEY\" > \"$RUN_FILE\""));
        assert!(!is_message("printf '%s\\n' x | sort"));
        assert!(!is_message("bcftools view x"));
        assert!(!is_message("printf -v KEY '%s' \"$x\""));
        // A message that also runs something is code.
        assert!(!is_message("echo ok && cp old-result.tsv report.tsv"));
        assert!(!is_message("echo ok; cp a b"));
        assert!(!is_message("echo \"$(cp a b)\""));
        assert!(!is_message("echo `cp a b`"));
        assert!(!is_message("echo ok & cp a b"));
        assert!(is_message("echo 'a && b; $(c)'"));
        // An apostrophe inside double quotes quotes nothing.
        assert!(!is_message("echo \"it's $(cp a b)\""));
        assert!(!is_message("echo \"it's `cp a b`\""));
        assert!(is_message("echo \"it's done\""));
        assert!(is_message("echo \"a\" 'it is \"$(c)\"'"));
    }

    #[test]
    fn functions_are_named_in_each_language() {
        let bash = "a=1\nf() {\n  A=(\n    x\n  )\n}\ng() { y; }\nh() (\n  x\n)\nz\n";
        let l: Vec<&str> = bash.lines().collect();
        assert_eq!(
            functions(Lang::Bash, &l),
            ["main", "f", "f", "f", "f", "f", "g", "h", "h", "h", "main"]
        );
        let nf = "process P {\n  script:\n  \"\"\"\n  x\n  \"\"\"\n}\ny\n";
        let l: Vec<&str> = nf.lines().collect();
        assert_eq!(
            functions(Lang::Nf, &l),
            ["P", "P", "P", "P", "P", "P", "main"]
        );
        let rs =
            "use x;\npub fn f(a: u8) -> u8 {\n    if a { 1 } else { 2 }\n}\nconst A: u8 = 1;\n";
        let l: Vec<&str> = rs.lines().collect();
        assert_eq!(functions(Lang::Rust, &l), ["main", "f", "f", "f", "main"]);
    }

    #[test]
    fn a_contract_path_read_with_cache_require_passes() {
        let row = "file\t{sample}/pgx_consensus/{sample}_outside_calls.tsv\t36\tPGX_CONSENSUS\tboth\ttsv\tstable\t-\t-\n";
        let dir = std::env::temp_dir().join(format!("og-reuse-contract-{}", std::process::id()));
        fs::create_dir_all(dir.join("assets")).unwrap();
        fs::write(dir.join(CONTRACT), row).unwrap();
        let c = contract_paths(&dir);
        let _ = fs::remove_dir_all(&dir);
        let bad = "OUTSIDE=\"${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv\"\n[ -s \"$OUTSIDE\" ]\n";
        let mut n = Counts::new();
        scan_text("scripts/07-pharmacogenomics.sh", bad, &c, &mut n);
        assert_eq!(n.len(), 1, "{n:?}");
        let good = bad.replace("\n[ -s", "\ncache_require outside_calls \"$OUTSIDE\"\n[ -s");
        assert_ne!(good, bad);
        let mut n = Counts::new();
        scan_text("scripts/07-pharmacogenomics.sh", &good, &c, &mut n);
        assert!(n.is_empty(), "{n:?}");
        // The producing step itself writes the path.
        let mut n = Counts::new();
        scan_text("scripts/36-pgx-consensus.sh", bad, &c, &mut n);
        assert!(n.is_empty(), "{n:?}");
    }

    #[test]
    fn a_table_row_names_its_site_and_an_allow_row_a_reason() {
        let t = read_table(
            "file\tfunction\tpattern\tsite\na\tb\tc\tx -nt y\na\tb\tc\tx -nt y\n",
            false,
        )
        .unwrap();
        assert_eq!(
            t.values().copied().collect::<Vec<_>>(),
            [2],
            "a repeated site has two rows"
        );
        assert!(read_table("a\tb\tc\n", false).is_err());
        assert!(
            read_table("a\tb\tc\tx  -nt y\n", false).is_err(),
            "spaces collapsed"
        );
        assert!(read_table("a\tb\tc\tx\t \n", true).is_err());
        assert!(read_table("a\tb\tc\tx\twhy\n", true).is_ok());
        assert!(read_table("a\tb\tc\tx\twhy\n", false).is_err());
    }

    /// In double quotes a backslash goes only before `$`, a backquote, `"`
    /// and another backslash; outside quotes it always goes.
    #[test]
    fn a_word_keeps_the_backslashes_bash_keeps() {
        for (word, text) in [
            (r#""a\$b\`c\"d\\e""#, r#"a$b`c"d\e"#),
            (r#""ma\in""#, r"ma\in"),
            (r"ma\in", "main"),
            (r"'ma\in'", r"ma\in"),
        ] {
            assert_eq!(inputs::plain_word(word).as_deref(), Some(text), "{word}");
        }
    }

    #[test]
    fn the_baseline_only_matches_exact_sites() {
        let k = |t: &str| {
            (
                "f".to_owned(),
                "main".to_owned(),
                "nt".to_owned(),
                t.to_owned(),
            )
        };
        let found: Counts = [(k("[ a -nt b ]"), 2)].into();
        let one: Counts = [(k("[ a -nt b ]"), 1)].into();
        let three: Counts = [(k("[ a -nt b ]"), 3)].into();
        assert!(compare(&found, &found, &Counts::new(), None).is_empty());
        assert!(compare(&found, &one, &Counts::new(), None)[0].contains("1 known"));
        assert!(compare(&found, &three, &Counts::new(), None)[0].contains("is gone"));
        assert!(compare(&found, &one, &one, None).is_empty());
        // A new bypass in the place of an old one: the old row does not cover it.
        let swapped: Counts = [(k("[ a -nt c ]"), 2)].into();
        let p = compare(&swapped, &found, &Counts::new(), None);
        assert_eq!(p.len(), 2, "{p:?}");
        assert!(
            p.iter().any(|m| m.contains("a new site: [ a -nt c ]")),
            "{p:?}"
        );
    }

    #[test]
    fn a_require_guards_only_as_a_command_that_stops() {
        let l = [
            "cache_require r \"$P\"",
            "cache_require r \"$P\" || exit 2",
            "cache_require r \"$P\" || true",
            "echo cache_require r \"$P\"",
            "false && cache_require r \"$P\"",
            "if ! cache_require r \"$P\"; then",
            "  exit 2",
            "if ! cache_require r \"$P\"; then",
            "  echo missing",
        ];
        let got: Vec<bool> = [0, 1, 2, 3, 4, 5, 7]
            .iter()
            .map(|&i| is_require(&l, i))
            .collect();
        assert_eq!(got, [true, true, false, false, false, true, false]);
    }
}
