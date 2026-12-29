//! The per-step inputs table and the undeclared-read check of `og dev
//! reuse check` (docs/design/cache-keys.md, "Operating assumptions", rule 2).
//!
//! `assets/cache_inputs.tsv` declares each keyed step's runs: for each run,
//! the inputs (`in`, `in-opt`, `res`, `res-opt`) and outputs (`out`), each a
//! role and a path from one variable of the step (`$BAM`, `${OUT}.tbi`).
//! `cache_step STEP RUN` (scripts/lib/cache.sh) declares them all and takes
//! the run's token at once, before the step's own code reads anything, so
//! no read can come before the key. What this check still looks for is a
//! read the table does not declare: a command of a keyed step that names a
//! known input variable (one a row of any step names, or the reference of
//! scripts/lib/common.sh, or a variable that holds the same path) that no
//! row of the run it runs in names. The run is the last `cache_step` before
//! the command in its function; before any, every run of the step. A call
//! of the step's own function counts as a read of what it names, in its
//! arguments or its environment (`IN_FILE="$X" helper`). A test of whether
//! a file is there, a message, an assignment and the commands that only
//! handle a path read nothing. It only warns: it reads bash by variable
//! names, so it proves nothing about reads it does not see.

use super::{Lang, VAR_REF, functions, lexical, script_step};
use regex::Regex;
use std::collections::BTreeSet;
use std::fs;
use std::path::Path;
use std::sync::LazyLock;

/// The table, relative to the root.
pub const TABLE: &str = "assets/cache_inputs.tsv";

/// The kinds a row may have.
const KINDS: [&str; 6] = ["in", "in-opt", "res", "res-opt", "out", "out-opt"];

/// The resource variables of scripts/lib/common.sh: a read of them, or of a
/// variable made from them (`REF_DICT`, `REF_FASTA_C`), is a read of an
/// input wherever no row declares it.
const RESOURCES: [&str; 1] = ["REF_FASTA"];

/// One row: a run's input or output.
#[derive(Clone, Debug)]
pub struct Row {
    pub step: String,
    pub run: String,
    pub kind: String,
    pub role: String,
    /// The variable its path is made from.
    pub var: String,
}

/// The table's rows, and what is wrong with it.
#[derive(Default)]
pub struct Table {
    pub rows: Vec<Row>,
    pub problems: Vec<String>,
}

/// `$VAR`, `${VAR}`, or `${VAR}` and a fixed suffix.
static PATH: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"^\$(?:([A-Za-z_][A-Za-z0-9_]*)|\{([A-Za-z_][A-Za-z0-9_]*)\}([A-Za-z0-9_.~-]*))$")
        .expect("valid")
});

impl Table {
    /// The table at `root`, with `extra` rows after it (a self-test's
    /// plant); empty when there is none.
    pub fn load(root: &Path, extra: &str) -> Table {
        let mut text = fs::read_to_string(root.join(TABLE)).unwrap_or_default();
        text.push_str(extra);
        let mut t = Table::default();
        for (n, line) in text.lines().enumerate() {
            if line.starts_with('#') || line.is_empty() || line == "step\trun\tkind\trole\tpath" {
                continue;
            }
            let c: Vec<&str> = line.split('\t').collect();
            let role_ok = |r: &str| {
                !r.is_empty()
                    && r.bytes().all(|b| {
                        b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'_' || b == b'-'
                    })
            };
            let var = (c.len() == 5)
                .then(|| PATH.captures(c[4]))
                .flatten()
                .and_then(|m| m.get(1).or_else(|| m.get(2)).map(|v| v.as_str().to_owned()));
            match var {
                Some(var) if KINDS.contains(&c[2]) && role_ok(c[3]) && role_ok(c[1]) => {
                    t.rows.push(Row {
                        step: c[0].to_owned(),
                        run: c[1].to_owned(),
                        kind: c[2].to_owned(),
                        role: c[3].to_owned(),
                        var,
                    })
                }
                _ => t.problems.push(format!(
                    "{TABLE} line {}: want STEP, RUN, KIND ({}), ROLE and a path of one variable ($VAR or ${{VAR}}.suffix), tab-separated: {line:?}",
                    n + 1,
                    KINDS.join(", ")
                )),
            }
        }
        t
    }

    /// The variables of `step`'s rows (any run, outputs too: a step may
    /// read what it wrote).
    pub fn declared(&self, step: &str) -> BTreeSet<String> {
        self.rows
            .iter()
            .filter(|r| r.step == step)
            .map(|r| r.var.clone())
            .collect()
    }

    /// The variables of the rows of `step`'s `run` (outputs too).
    pub fn declared_run(&self, step: &str, run: &str) -> BTreeSet<String> {
        self.rows
            .iter()
            .filter(|r| r.step == step && r.run == run)
            .map(|r| r.var.clone())
            .collect()
    }

    /// Every input variable a row of any step names, and the resources.
    fn known(&self) -> BTreeSet<String> {
        self.rows
            .iter()
            .filter(|r| !r.kind.starts_with("out"))
            .map(|r| r.var.clone())
            .chain(RESOURCES.iter().map(|s| (*s).to_owned()))
            .collect()
    }

    /// Whether the step has a row of `run`.
    pub fn has_run(&self, step: &str, run: &str) -> bool {
        self.rows.iter().any(|r| r.step == step && r.run == run)
    }
}

/// The commands that name a path without reading the file.
const NO_READ: &[&str] = &[
    "[",
    "[[",
    "test",
    "echo",
    "printf",
    "local",
    "export",
    "declare",
    "readonly",
    "typeset",
    "for",
    "case",
    "esac",
    "in",
    "return",
    "exit",
    "shift",
    "true",
    "false",
    ":",
    "set",
    "unset",
    "trap",
    "wait",
    "break",
    "continue",
    "cpath",
    "basename",
    "dirname",
    "mkdir",
    "rm",
    "cache_step",
    "cache_image",
    "cache_og",
    "cache_param",
    "cache_out",
    "cache_kept",
    "cache_seal",
    "cache_unchanged",
    "cache_hit",
    "cache_current",
    "cache_continue",
];
/// The words before a command that do not name it.
const KEYWORDS: &[&str] = &[
    "if", "then", "else", "elif", "while", "until", "do", "done", "fi", "!", "time", "{", "}",
];
/// Commands whose output names the same file as their argument, so an
/// assignment from them holds the same path. `dirname` names another path
/// (the folder), so a file beside a declared input is not declared by it.
const SAME_PATH: &[&str] = &["cpath", "printf", "echo", "basename"];

static ASSIGN: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"^(?:local\s+|export\s+|declare\s+(?:-\w+\s+)*)?([A-Za-z_][A-Za-z0-9_]*)\+?=(.*)$")
        .expect("valid")
});
static FOR: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"^for\s+([A-Za-z_][A-Za-z0-9_]*)\s+in\s+(.*?)(?:;\s*do\b.*)?$").expect("valid")
});
/// A value that is one variable as a whole (`"$X"`, `${X}`, `"${X%.gz}"`).
static PURE: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r#"^"?\$\{?([A-Za-z_][A-Za-z0-9_]*)(?:[:%#/][^}$]*)?\}?"?$"#).expect("valid")
});
static POSITIONAL: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r#"\$\{?([1-9@*])"#).expect("valid"));
static FN_HEAD: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"^\s*(?:function\s+)?[A-Za-z_][A-Za-z0-9_]*\s*\(\)\s*[{(]?").expect("valid")
});
/// A substitution that only prints or maps a path (`$(cpath "$X")`): the
/// command around it reads that path.
static SAME_PATH_SUB: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r#"\$\((?:cpath|basename|dirname|echo)\s+("[^"()]*"|[^\s()]+)\s*\)"#).expect("valid")
});

/// The assignments of scripts/lib, for the variables that hold a path.
pub struct Lib {
    assigns: Vec<String>,
}

impl Lib {
    pub fn load(root: &Path) -> Lib {
        let mut lib = Lib {
            assigns: Vec::new(),
        };
        let Ok(rd) = fs::read_dir(root.join("scripts/lib")) else {
            return lib;
        };
        let mut paths: Vec<_> = rd
            .flatten()
            .map(|e| e.path())
            .filter(|p| p.extension().is_some_and(|x| x == "sh"))
            .collect();
        paths.sort();
        for p in paths {
            let Ok(text) = fs::read_to_string(&p) else {
                continue;
            };
            let lines: Vec<&str> = text.lines().collect();
            lib.assigns
                .extend(logical(&lines).into_iter().map(|(_, _, t)| t));
        }
        lib
    }
}

/// Each function's logical lines (continuations joined; comments and the
/// lines of here-documents and quotes that span lines left out), with the
/// index of the line each starts on, and `main` for top-level code.
fn logical(lines: &[&str]) -> Vec<(String, usize, String)> {
    let funcs = functions(Lang::Bash, lines);
    let literal = lexical(lines).literal;
    let mut out: Vec<(String, usize, String)> = Vec::new();
    let mut open: Option<(String, usize, String)> = None;
    for (i, l) in lines.iter().enumerate() {
        if literal[i] && open.is_none() {
            continue;
        }
        let t = l.trim();
        if open.is_none() && (t.is_empty() || t.starts_with('#')) {
            continue;
        }
        let (f, start, mut text) = open
            .take()
            .unwrap_or_else(|| (funcs[i].clone(), i, String::new()));
        match t.strip_suffix('\\') {
            Some(head) => {
                text.push_str(head);
                text.push(' ');
                open = Some((f, start, text));
            }
            None => {
                text.push_str(t);
                out.push((f, start, text));
            }
        }
    }
    if let Some(o) = open {
        out.push(o);
    }
    // A function's own line opens it: keep only what follows the header.
    for o in &mut out {
        if o.0 != "main"
            && let Some(m) = FN_HEAD.find(&o.2)
        {
            let rest = o.2[m.end()..].trim();
            o.2 = rest.strip_suffix('}').unwrap_or(rest).trim().to_owned();
        }
    }
    out.retain(|o| !o.2.is_empty());
    out
}

/// The text of `s` without what single quotes hold (an awk program's `$1`
/// is not a shell variable).
fn unquoted(s: &str) -> String {
    let (mut sq, mut dq, mut esc) = (false, false, false);
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        if esc {
            esc = false;
            out.push(c);
            continue;
        }
        match c {
            '\\' if !sq => {
                esc = true;
                out.push(c);
            }
            '\'' if !dq => sq = !sq,
            '"' if !sq => {
                dq = !dq;
                out.push(c);
            }
            _ if sq => {}
            _ => out.push(c),
        }
    }
    out
}

/// The variables `s` names outside single quotes, with `1`…`9`, `@` and `*`
/// for the positional ones.
fn vars(s: &str) -> BTreeSet<String> {
    let u = unquoted(s);
    VAR_REF
        .captures_iter(&u)
        .map(|m| m[1].to_owned())
        .chain(POSITIONAL.captures_iter(&u).map(|m| m[1].to_owned()))
        .collect()
}

/// The commands of a logical line, each command substitution its own:
/// split at `;`, `&`, `|`, `(`, `)`, `{` and `}` outside quotes, with
/// `${…}` and `$((…))` kept whole and `&&` / `||` inside `[[ … ]]` kept.
fn commands(line: &str) -> Vec<String> {
    let line = mask_double_brackets(line);
    let b: Vec<char> = line.chars().collect();
    let mut out = Vec::new();
    // Each open command substitution, and whether a double quote was open
    // outside it.
    let mut stack: Vec<(String, bool)> = vec![(String::new(), false)];
    let (mut sq, mut dq, mut esc) = (false, false, false);
    // Open array parentheses of the line's own command.
    let mut arr = 0usize;
    let mut i = 0;
    while i < b.len() {
        let c = b[i];
        let depth = stack.len();
        let cur = &mut stack.last_mut().expect("never empty").0;
        if esc {
            cur.push(c);
            esc = false;
            i += 1;
            continue;
        }
        if sq {
            cur.push(c);
            if c == '\'' {
                sq = false;
            }
            i += 1;
            continue;
        }
        match c {
            '\\' => {
                esc = true;
                cur.push(c);
            }
            '\'' if !dq => {
                sq = true;
                cur.push(c);
            }
            '"' => {
                dq = !dq;
                cur.push(c);
            }
            '$' if b.get(i + 1) == Some(&'{') => {
                // ${…}, with any nested braces.
                let mut depth = 0;
                while i < b.len() {
                    cur.push(b[i]);
                    match b[i] {
                        '{' => depth += 1,
                        '}' => {
                            depth -= 1;
                            if depth == 0 {
                                break;
                            }
                        }
                        _ => {}
                    }
                    i += 1;
                }
            }
            '$' if b.get(i + 1) == Some(&'(') && b.get(i + 2) == Some(&'(') => {
                // $((…)): arithmetic, kept as text.
                let mut depth = 0;
                while i < b.len() {
                    cur.push(b[i]);
                    match b[i] {
                        '(' => depth += 1,
                        ')' => {
                            depth -= 1;
                            if depth == 0 {
                                break;
                            }
                        }
                        _ => {}
                    }
                    i += 1;
                }
            }
            '$' if b.get(i + 1) == Some(&'(') => {
                cur.push_str("$(…)");
                stack.push((String::new(), dq));
                dq = false;
                i += 1;
            }
            '`' => {
                // A backtick substitution ends at the next backtick.
                cur.push_str("`…`");
                let mut j = i + 1;
                let mut inner = String::new();
                while j < b.len() && b[j] != '`' {
                    inner.push(b[j]);
                    j += 1;
                }
                out.push(inner);
                i = j;
            }
            ')' if !dq && depth > 1 => {
                let (seg, was) = stack.pop().expect("more than one");
                out.push(seg);
                dq = was;
            }
            // X=( … ): an array, one command; a substitution in it is still
            // a command of its own.
            '(' if !dq && depth == 1 && cur.ends_with('=') => {
                arr += 1;
                cur.push(c);
            }
            ')' if !dq && depth == 1 && arr > 0 => {
                arr -= 1;
                cur.push(c);
            }
            '#' if !dq && (i == 0 || b[i - 1].is_whitespace()) => break,
            ';' | '&' | '|' | '(' | ')' | '{' | '}' if !dq => {
                out.push(std::mem::take(cur));
            }
            _ => cur.push(c),
        }
        i += 1;
    }
    out.extend(stack.into_iter().map(|(s, _)| s));
    out.into_iter()
        .map(|s| s.trim().to_owned())
        .filter(|s| !s.is_empty())
        .collect()
}

/// `&&` and `||` inside `[[ … ]]` blanked, so a test stays one command.
fn mask_double_brackets(line: &str) -> String {
    let mut s = line.to_owned();
    let mut from = 0;
    while let Some(a) = s[from..].find("[[").map(|p| p + from) {
        let Some(z) = s[a..].find("]]").map(|p| p + a) else {
            break;
        };
        let inner = s[a..z].replace("&&", "  ").replace("||", "  ");
        s.replace_range(a..z, &inner);
        from = z + 2;
    }
    s
}

/// The words of a command, quotes kept, split at blanks outside quotes.
fn words(cmd: &str) -> Vec<String> {
    let (mut sq, mut dq, mut esc) = (false, false, false);
    let mut out = Vec::new();
    let mut w = String::new();
    for c in cmd.chars() {
        if esc {
            esc = false;
            w.push(c);
            continue;
        }
        match c {
            '\\' if !sq => {
                esc = true;
                w.push(c);
            }
            '\'' if !dq => {
                sq = !sq;
                w.push(c);
            }
            '"' if !sq => {
                dq = !dq;
                w.push(c);
            }
            c if c.is_whitespace() && !sq && !dq => {
                if !w.is_empty() {
                    out.push(std::mem::take(&mut w));
                }
            }
            c => w.push(c),
        }
    }
    if !w.is_empty() {
        out.push(w);
    }
    out
}

/// The text bash passes for the word W: its quotes taken off. None when W
/// holds a variable or a command, whose value the text does not say.
pub(super) fn plain_word(w: &str) -> Option<String> {
    let (mut sq, mut dq, mut esc) = (false, false, false);
    let mut out = String::new();
    for c in w.chars() {
        match c {
            _ if esc => {
                esc = false;
                // In double quotes any other backslash stays.
                if dq && !matches!(c, '$' | '`' | '"' | '\\' | '\n') {
                    out.push('\\');
                }
                out.push(c);
            }
            '\'' if !dq => sq = !sq,
            '"' if !sq => dq = !dq,
            '\\' if !sq => esc = true,
            '$' | '`' if !sq => return None,
            _ => out.push(c),
        }
    }
    Some(out)
}

/// A command's name and its arguments, past the keywords before it; None
/// for an assignment, which reads nothing itself.
fn name_args(cmd: &str) -> Option<(String, Vec<String>)> {
    let mut w = words(cmd);
    while w.first().is_some_and(|f| KEYWORDS.contains(&f.as_str())) {
        w.remove(0);
    }
    // `X=(…)`: an array assignment, which reads nothing itself.
    if w.first()
        .is_some_and(|f| ASSIGN.is_match(f) && f.contains("=("))
    {
        return None;
    }
    // `X=… cmd …`: the command, run with X in its environment.
    while w.len() > 1 && ASSIGN.is_match(&w[0]) && !w[0].starts_with('=') {
        w.remove(0);
    }
    let first = w.first()?.clone();
    if ASSIGN.is_match(&first) && !first.starts_with('=') {
        return None;
    }
    Some((first, w[1..].to_vec()))
}

fn assignments(line: &str) -> Vec<(String, String)> {
    let t = line.trim();
    if let Some(m) = FOR.captures(t) {
        return vec![(m[1].to_owned(), m[2].to_owned())];
    }
    let w = words(t);
    if w.first().is_some_and(|f| {
        matches!(
            f.as_str(),
            "local" | "declare" | "export" | "readonly" | "typeset"
        )
    }) {
        return w[1..]
            .iter()
            .filter_map(|a| {
                let (x, v) = a.split_once('=')?;
                let x = x.strip_suffix('+').unwrap_or(x);
                (!x.is_empty() && x.chars().all(|c| c.is_alphanumeric() || c == '_'))
                    .then(|| (x.to_owned(), v.to_owned()))
            })
            .collect();
    }
    // `X=… cmd …` sets X for cmd only: no assignment of the step.
    if commands(t)
        .iter()
        .any(|c| ASSIGN.is_match(c.trim()) && name_args(c).is_some())
    {
        return Vec::new();
    }
    ASSIGN
        .captures(t)
        .map(|m| vec![(m[1].to_owned(), m[2].to_owned())])
        .unwrap_or_default()
}

/// Whether a value holds the same path as the variables it names: plain
/// text, or a command substitution that only prints or maps a path
/// (`$(cpath "$X")`), never one that reads the file.
fn same_path(value: &str) -> bool {
    commands(value).iter().all(|c| match name_args(c) {
        None => true,
        Some((n, _)) => {
            SAME_PATH.contains(&n.as_str())
                || matches!(n.as_str(), "exit" | "return" | "true" | ":")
                || n.contains("$(…)")
                || n.starts_with('$')
                || n.starts_with('"')
        }
    })
}

/// A folder or name every step shares (the genome folder, the sample): a
/// path made from it alone is not a declared input.
fn shared(v: &str) -> bool {
    matches!(v, "GENOME_DIR" | "SAMPLE" | "PGP_ROOT")
}

/// An assignment whose value names a variable of `set` adds its name to
/// it: that variable holds the path, or one made from it.
fn extend_forward(set: &mut BTreeSet<String>, line: &str) -> bool {
    let mut grew = false;
    for (x, value) in assignments(line) {
        if !set.contains(&x)
            && !shared(&x)
            && vars(&value).iter().any(|v| set.contains(v))
            && same_path(&value)
        {
            grew |= set.insert(x);
        }
    }
    grew
}

/// `X="$Y"` (or `for X in "$Y" …`) with X in `set` adds Y: both hold the
/// same path.
fn extend_backward(set: &mut BTreeSet<String>, line: &str) -> bool {
    let t = line.trim();
    if let Some(m) = FOR.captures(t) {
        if !set.contains(&m[1]) {
            return false;
        }
        let mut grew = false;
        for v in vars(&m[2]) {
            if !shared(&v) {
                grew |= set.insert(v);
            }
        }
        return grew;
    }
    let mut grew = false;
    for (x, value) in assignments(t) {
        if set.contains(&x)
            && let Some(p) = PURE.captures(value.trim())
            && !shared(&p[1])
        {
            grew |= set.insert(p[1].to_owned());
        }
    }
    grew
}

/// Grows `set` to every variable that holds one of its paths, or one made
/// from it, by the assignments in `lines`.
fn close(set: &mut BTreeSet<String>, lines: &[&String]) {
    loop {
        let mut grew = false;
        for t in lines {
            grew |= extend_backward(set, t);
            grew |= extend_forward(set, t);
        }
        if !grew {
            break;
        }
    }
}

/// The lines of the keyed step `rel` that read a known input its rows do
/// not declare, as (function, line index).
pub fn undeclared_reads(
    rel: &str,
    lines: &[&str],
    lib: &Lib,
    table: &Table,
) -> Vec<(String, usize)> {
    let Some(step) = script_step(rel) else {
        return Vec::new();
    };
    let logical = logical(lines);
    let keyed = logical.iter().any(|(_, _, t)| {
        commands(t)
            .iter()
            .any(|c| name_args(c).is_some_and(|(n, _)| n == "cache_step"))
    });
    if !keyed {
        return Vec::new();
    }
    let all: Vec<&String> = logical
        .iter()
        .map(|(_, _, t)| t)
        .chain(lib.assigns.iter())
        .collect();
    let closed = |mut set: BTreeSet<String>| {
        set.retain(|v| !shared(v));
        close(&mut set, &all);
        set
    };
    let rows = table.declared(&step);
    let any_run = closed(rows.clone());
    let mut by_run: std::collections::BTreeMap<String, BTreeSet<String>> = Default::default();
    // The run each function is in: its last `cache_step` with a run named
    // in the text.
    let mut run_of: std::collections::BTreeMap<String, String> = Default::default();
    let mut known = table.known();
    known.retain(|v| !shared(v));
    close(&mut known, &all);
    let own: BTreeSet<String> = logical
        .iter()
        .map(|(f, _, _)| f.clone())
        .filter(|f| f != "main")
        .collect();
    let mut out = Vec::new();
    for (f, i, t) in &logical {
        for c in commands(t) {
            if let Some((n, args)) = name_args(&c)
                && n == "cache_step"
            {
                match args.get(1).and_then(|a| plain_word(a)) {
                    Some(r) => {
                        run_of.insert(f.clone(), r);
                    }
                    None => {
                        run_of.remove(f);
                    }
                }
            }
        }
        let declared = match run_of.get(f) {
            Some(r) => &*by_run
                .entry(r.clone())
                .or_insert_with(|| closed(table.declared_run(&step, r))),
            None => &any_run,
        };
        // `$(cpath "$X")` inside a command: that command reads X.
        let mut t = t.clone();
        while let Some(m) = SAME_PATH_SUB.captures(&t) {
            let whole = m.get(0).expect("match");
            let arg = m[1].to_owned();
            t.replace_range(whole.range(), &arg);
        }
        let reads = commands(&t).into_iter().any(|c| {
            let Some((n, args)) = name_args(&c) else {
                return false;
            };
            // The step's own function: what its call names (arguments, or
            // `X="$Y" helper`) is what it reads.
            if NO_READ.contains(&n.as_str()) && !own.contains(&n) {
                return false;
            }
            // `cache_at VAR FILE` only names the file of a row's variable; the
            // token reads it as that row says. Another name for it has no row.
            if n == "cache_at" && args.first().is_some_and(|v| rows.contains(v)) {
                return false;
            }
            vars(&c)
                .iter()
                .any(|v| known.contains(v) && !declared.contains(v))
        });
        if reads {
            out.push((f.clone(), *i));
        }
    }
    out
}

/// What is wrong between the table and the step scripts: a `cache_step`
/// that names another step than its script's or a run the table lacks, and
/// rows of a step that has no script.
pub fn table_problems(root: &Path, table: &Table, files: &[String]) -> Vec<String> {
    let mut out = table.problems.clone();
    let mut steps = BTreeSet::new();
    for rel in files {
        let Some(step) = script_step(rel) else {
            continue;
        };
        steps.insert(step.clone());
        let Ok(text) = fs::read_to_string(root.join(rel)) else {
            continue;
        };
        let lines: Vec<&str> = text.lines().collect();
        for (_, _, t) in logical(&lines) {
            for c in commands(&t) {
                if let Some((n, args)) = name_args(&c)
                    && n == "cache_step"
                {
                    if let Some(named) = args.first().and_then(|a| plain_word(a))
                        && named != step
                    {
                        out.push(format!(
                            "{rel}: cache_step {} takes the rows of step {named}, not of its own step {step}",
                            args.join(" ")
                        ));
                        continue;
                    }
                    // A run in a variable is not known here.
                    let known = args
                        .get(1)
                        .is_some_and(|a| plain_word(a).is_none_or(|r| table.has_run(&step, &r)));
                    if !known {
                        out.push(format!(
                            "{rel}: cache_step {} names no run of {TABLE}",
                            args.join(" ")
                        ));
                    }
                }
            }
        }
    }
    for r in &table.rows {
        if !steps.contains(&r.step) {
            out.push(format!("{TABLE}: step {} has no script", r.step));
        }
    }
    out.sort();
    out.dedup();
    out
}
