//! The order check of `og dev reuse check`: a bash step takes its key before
//! it reads any input it declares (docs/design/cache-keys.md, "Operating
//! assumptions", rule 2). A file read before the key can give the step a
//! choice or a result from bytes the key never saw.
//!
//! The key is taken by the first `cache_hit`, `cache_current`, `cache_start`
//! or `cache_continue`; a declared input is a variable named in the path of a
//! `cache_in`, `cache_in_opt`, `cache_res` or `cache_res_opt`, with every
//! variable that holds the same path (`REF="$REF_FASTA"`, `REF_FASTA_C`) or
//! one made from it. A read is a command that names such a variable and is
//! not a test (`[`, `[[`, `test`: whether a file is there decides nothing the
//! key does not), a message, an assignment, a declaration or one of a few
//! commands that only handle a path; or a call of a function of the step or
//! of `scripts/lib` that makes such a read before it takes a key. Each
//! function of the step is read in order: a read counts when a key is taken
//! after it in the same function and no key taken earlier, in the read's
//! branch or one that holds it, covers it. A key covers a command's read only
//! when the command names an input its own run declares, or an output of the
//! run before the run is sealed: Stranger's output, read after Stranger's
//! seal to choose what the next run does, is a read before that run's key.
//! A run starts at `cache_step` (or a call of a function of the step that
//! runs it) and declares what follows, up to the next run.

use super::{Lang, VAR_REF, functions, lexical};
use regex::Regex;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;
use std::sync::LazyLock;

/// The commands that take a step's key.
const TOKENS: [&str; 4] = [
    "cache_hit",
    "cache_current",
    "cache_start",
    "cache_continue",
];

/// The commands that declare an input, and the ones that name a path
/// without reading the file.
const DECLARE: [&str; 4] = ["cache_in", "cache_in_opt", "cache_res", "cache_res_opt"];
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
    "cache_in",
    "cache_in_opt",
    "cache_res",
    "cache_res_opt",
    "cache_out",
    "cache_kept",
    "cache_seal",
    "cache_unchanged",
];
/// The words before a command that do not name it.
const KEYWORDS: &[&str] = &[
    "if", "then", "else", "elif", "while", "until", "do", "done", "fi", "!", "time", "{", "}",
];
/// Commands whose output names the same file as their argument, so an
/// assignment from them holds the same path.
const SAME_PATH: &[&str] = &["cpath", "printf", "echo", "basename", "dirname"];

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
/// A positional parameter with what expands it (`$1`, `${1}`, `${1:-}`).
static POSITIONAL_ARG: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r#"\$(?:\{([1-9])(?:[:%#/][^}]*)?\}|([1-9]))"#).expect("valid"));
static FN_HEAD: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"^\s*(?:function\s+)?[A-Za-z_][A-Za-z0-9_]*\s*\(\)\s*[{(]?").expect("valid")
});

/// A function's body: its logical lines, in order.
type Body = Vec<String>;

/// The bash functions of `scripts/lib` (but cache.sh, whose functions this
/// check knows by name), and every assignment in them.
pub struct Lib {
    fns: BTreeMap<String, Body>,
    assigns: Vec<String>,
}

impl Lib {
    pub fn load(root: &Path) -> Lib {
        let mut lib = Lib {
            fns: BTreeMap::new(),
            assigns: Vec::new(),
        };
        let Ok(rd) = fs::read_dir(root.join("scripts/lib")) else {
            return lib;
        };
        let mut paths: Vec<_> = rd
            .flatten()
            .map(|e| e.path())
            .filter(|p| p.extension().is_some_and(|x| x == "sh"))
            .filter(|p| p.file_name().is_some_and(|n| n != "cache.sh"))
            .collect();
        paths.sort();
        for p in paths {
            let Ok(text) = fs::read_to_string(&p) else {
                continue;
            };
            let lines: Vec<&str> = text.lines().collect();
            for (f, body) in bodies(&lines) {
                lib.assigns.extend(body.iter().cloned());
                if f != "main" {
                    lib.fns.insert(f, body);
                }
            }
        }
        lib
    }
}

/// Each function's logical lines (continuations joined; comments and the
/// lines of here-documents and quotes that span lines left out), with the
/// index of the line each starts on, and `main` for top-level code.
fn logical(lines: &[&str]) -> Vec<(String, usize, String)> {
    let funcs = functions(Lang::Bash, lines);
    let (_, literal) = lexical(lines);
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

fn bodies(lines: &[&str]) -> BTreeMap<String, Body> {
    let mut out: BTreeMap<String, Body> = BTreeMap::new();
    for (f, _, t) in logical(lines) {
        out.entry(f).or_default().push(t);
    }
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

/// The `X=…` words before a command's name: its environment.
fn env_prefix(cmd: &str) -> Vec<(String, String)> {
    let mut w = words(cmd);
    while w.first().is_some_and(|f| KEYWORDS.contains(&f.as_str())) {
        w.remove(0);
    }
    let mut out = Vec::new();
    while w.len() > 1 && ASSIGN.is_match(&w[0]) && !w[0].starts_with('=') {
        let a = w.remove(0);
        if let Some(m) = ASSIGN.captures(&a) {
            out.push((m[1].to_owned(), m[2].to_owned()));
        }
    }
    out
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

/// Whether a command reads a file through `<` from a variable in `set`.
fn redirects_from(cmd: &str, set: &BTreeSet<String>) -> bool {
    let u = unquoted(cmd);
    let b = u.as_bytes();
    b.iter().enumerate().any(|(i, &c)| {
        c == b'<'
            && b.get(i + 1) != Some(&b'<')
            && (i == 0 || b[i - 1] != b'<')
            && b.get(i + 1) != Some(&b'(')
            && vars(&u[i + 1..])
                .iter()
                .next()
                .is_some_and(|v| set.contains(v))
    })
}

/// What a function does first, as far as this check can tell.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum First {
    /// Reads a declared input before any key.
    Read,
    /// Takes a key before any read.
    Key,
    /// Neither.
    Clear,
}

/// The variables a run declares: its inputs, and its outputs.
#[derive(Clone, Default)]
struct Run {
    inputs: BTreeSet<String>,
    outputs: BTreeSet<String>,
}

/// A function call: its name, whether its arguments pass a declared input,
/// and the variables its `X=… f` prefix binds to one.
type Call = (String, bool, Vec<String>);

struct Scope<'a> {
    lib: &'a Lib,
    local: &'a BTreeMap<String, Body>,
    declared: BTreeSet<String>,
    memo: BTreeMap<Call, First>,
    busy: BTreeSet<Call>,
}

impl Scope<'_> {
    fn body(&self, f: &str) -> Option<&Body> {
        self.local.get(f).or_else(|| self.lib.fns.get(f))
    }

    /// Whether a command starts a run: `cache_step`, or a call of a
    /// function of the step that runs it.
    fn starts_run(&self, cmd: &str, seen: &mut BTreeSet<String>) -> bool {
        let Some((name, _)) = name_args(cmd) else {
            return false;
        };
        if name == "cache_step" {
            return true;
        }
        let Some(body) = self.local.get(&name) else {
            return false;
        };
        if !seen.insert(name) {
            return false;
        }
        body.iter()
            .any(|l| commands(l).iter().any(|c| self.starts_run(c, seen)))
    }

    /// The run a line starts, as the variables its declarations name: the
    /// declarations of `lines` from `at` up to the next run, with those of
    /// the function the line calls to start it (from its `cache_step`, the
    /// call's arguments for its positional parameters).
    fn run_started(&self, lines: &[String], at: usize) -> Option<Run> {
        commands(&lines[at])
            .iter()
            .any(|c| self.starts_run(c, &mut BTreeSet::new()))
            .then(|| self.declared_in(&lines[at..], &[], &mut BTreeSet::new()))
    }

    /// The variables the declarations of `lines` name, up to the next run
    /// (the first line is the run's own), through the functions they call;
    /// `args` stand for `$1`…`$9`.
    fn declared_in(&self, lines: &[String], args: &[String], seen: &mut BTreeSet<String>) -> Run {
        let mut out = Run::default();
        for (n, line) in lines.iter().enumerate() {
            if n > 0
                && commands(line)
                    .iter()
                    .any(|c| self.starts_run(c, &mut BTreeSet::new()))
            {
                break;
            }
            for c in commands(line) {
                let Some((name, a)) = name_args(&c) else {
                    continue;
                };
                let a: Vec<String> = a.iter().map(|x| positional(x, args)).collect();
                if DECLARE.contains(&name.as_str()) {
                    out.inputs.extend(a.iter().skip(1).flat_map(|x| vars(x)));
                } else if name == "cache_out" {
                    out.outputs.extend(a.iter().skip(1).flat_map(|x| vars(x)));
                } else if let Some(body) = self.local.get(&name)
                    && seen.insert(name.clone())
                {
                    // The function that starts the run: from its cache_step.
                    let from = body
                        .iter()
                        .position(|l| {
                            commands(l)
                                .iter()
                                .any(|c| self.starts_run(c, &mut BTreeSet::new()))
                        })
                        .filter(|_| n == 0)
                        .unwrap_or(0);
                    let r = self.declared_in(&body[from..], &a, seen);
                    out.inputs.extend(r.inputs);
                    out.outputs.extend(r.outputs);
                    seen.remove(&name);
                }
            }
        }
        let keep =
            |v: &String| !shared(v) && (v.len() != 1 || !v.chars().all(|c| c.is_ascii_digit()));
        out.inputs.retain(keep);
        out.outputs.retain(keep);
        out
    }

    /// Whether a command seals a run: `cache_seal`, or a call of a function
    /// of the step that does.
    fn seals(&self, cmd: &str, seen: &mut BTreeSet<String>) -> bool {
        let Some((name, _)) = name_args(cmd) else {
            return false;
        };
        if name == "cache_seal" {
            return true;
        }
        let Some(body) = self.local.get(&name) else {
            return false;
        };
        if !seen.insert(name) {
            return false;
        }
        body.iter()
            .any(|l| commands(l).iter().any(|c| self.seals(c, seen)))
    }

    /// What one command does, given the variables that hold a declared
    /// input there.
    fn command(&mut self, cmd: &str, set: &BTreeSet<String>) -> First {
        let Some((name, args)) = name_args(cmd) else {
            return First::Clear;
        };
        if TOKENS.contains(&name.as_str()) {
            return First::Key;
        }
        let named = |s: &str| vars(s).iter().any(|v| set.contains(v));
        // `X="$INPUT" cmd`: cmd finds the input in its environment.
        let env: Vec<String> = env_prefix(cmd)
            .into_iter()
            .filter(|(_, v)| named(v))
            .map(|(x, _)| x)
            .collect();
        if self.body(&name).is_some() {
            let with_args = args.iter().any(|a| named(a));
            return self.call(&name, with_args, env);
        }
        if redirects_from(cmd, set) {
            return First::Read;
        }
        if NO_READ.contains(&name.as_str()) {
            return First::Clear;
        }
        if !env.is_empty() {
            return First::Read;
        }
        if args.iter().any(|a| named(a)) || named(&name) {
            First::Read
        } else {
            First::Clear
        }
    }

    /// What a function does first; `with_args` when its call passes a
    /// declared input, so its positional parameters hold one; `env` the
    /// variables its call's prefix binds to one.
    fn call(&mut self, f: &str, with_args: bool, env: Vec<String>) -> First {
        let k = (f.to_owned(), with_args, env.clone());
        if let Some(r) = self.memo.get(&k) {
            return *r;
        }
        if !self.busy.insert(k.clone()) {
            return First::Clear;
        }
        let body = self.body(f).cloned().unwrap_or_default();
        let mut set = self.declared.clone();
        set.extend(env);
        if with_args {
            set.extend(["1", "2", "3", "4", "5", "6", "7", "8", "9", "@", "*"].map(String::from));
        }
        let mut r = First::Clear;
        'lines: for line in &body {
            extend_forward(&mut set, line);
            for c in commands(line) {
                match self.command(&c, &set) {
                    First::Clear => {}
                    x => {
                        r = x;
                        break 'lines;
                    }
                }
            }
        }
        self.busy.remove(&k);
        self.memo.insert(k, r);
        r
    }
}

/// The assignments of a line: `X=…`, each `X=…` of a `local`, `declare`,
/// `export`, `readonly` or `typeset` line, and `for X in …`.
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

/// `arg` with each `$1`…`$9` (or `${1}`) replaced by that argument of the
/// call.
fn positional(arg: &str, args: &[String]) -> String {
    if args.is_empty() {
        return arg.to_owned();
    }
    POSITIONAL_ARG
        .replace_all(arg, |m: &regex::Captures| {
            m.get(1)
                .or_else(|| m.get(2))
                .and_then(|d| d.as_str().parse::<usize>().ok())
                .and_then(|n| args.get(n - 1))
                .map(|a| a.trim_matches('"').to_owned())
                .unwrap_or_default()
        })
        .into_owned()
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

/// The lines of a step script that read a declared input before the step
/// takes its key, as (function, line index).
pub fn reads_before_key(lines: &[&str], lib: &Lib) -> Vec<(String, usize)> {
    let logical = logical(lines);
    if !logical.iter().any(|(_, _, t)| {
        commands(t)
            .iter()
            .any(|c| name_args(c).is_some_and(|(n, _)| n == "cache_step"))
    }) {
        return Vec::new();
    }
    let (blocks, _) = lexical(lines);
    let mut local: BTreeMap<String, Body> = BTreeMap::new();
    for (f, _, t) in &logical {
        if f != "main" {
            local.entry(f.clone()).or_default().push(t.clone());
        }
    }
    // The declared inputs: each variable in the path of a declaration, and
    // for a function's positional parameter, the variables its callers pass.
    let mut declared: BTreeSet<String> = BTreeSet::new();
    for (f, _, t) in &logical {
        let u = t.as_str();
        for d in DECLARE {
            let mut from = 0;
            while let Some(p) = find_word(&u[from..], d).map(|p| p + from) {
                let rest = &u[p + d.len()..];
                let w = words(rest);
                let path = w.iter().skip(1).cloned().collect::<Vec<_>>().join(" ");
                for v in vars(&path) {
                    if v.len() == 1 && v.chars().all(|c| c.is_ascii_digit()) {
                        for (_, _, c) in &logical {
                            for cmd in commands(c) {
                                if let Some((n, args)) = name_args(&cmd)
                                    && n == *f
                                {
                                    for a in &args {
                                        declared.extend(vars(a));
                                    }
                                }
                            }
                        }
                    } else {
                        declared.insert(v);
                    }
                }
                from = p + d.len();
            }
        }
    }
    declared.retain(|v| !shared(v));
    if declared.is_empty() {
        return Vec::new();
    }
    // Every variable that holds one of them, by assignments in the step and
    // the libraries, to a fixed point.
    let all: Vec<&String> = logical
        .iter()
        .map(|(_, _, t)| t)
        .chain(lib.assigns.iter())
        .collect();
    loop {
        let mut grew = false;
        for t in &all {
            grew |= extend_backward(&mut declared, t);
            grew |= extend_forward(&mut declared, t);
        }
        if !grew {
            break;
        }
    }
    let mut scope = Scope {
        lib,
        local: &local,
        declared: declared.clone(),
        memo: BTreeMap::new(),
        busy: BTreeSet::new(),
    };
    let mut out = Vec::new();
    let names: BTreeSet<String> = logical.iter().map(|(f, _, _)| f.clone()).collect();
    for f in names {
        // Each line of f: a read, a key, or neither. A key carries the
        // inputs of its run (None: a run this function does not start); a
        // read by the command itself, the declared inputs it names (None:
        // a read inside a function it calls).
        let mut events: Vec<(usize, First, Option<Run>)> = Vec::new();
        let mut named_by: BTreeMap<usize, Option<BTreeSet<String>>> = BTreeMap::new();
        let mut sealed: Vec<usize> = Vec::new();
        let mut set = declared.clone();
        let lines: Vec<String> = logical
            .iter()
            .filter(|(g, _, _)| *g == f)
            .map(|(_, _, t)| t.clone())
            .collect();
        let mut run: Option<Run> = None;
        for (n, (i, t)) in logical
            .iter()
            .filter(|(g, _, _)| *g == f)
            .map(|(_, i, t)| (*i, t))
            .enumerate()
        {
            extend_forward(&mut set, t);
            if let Some(mut r) = scope.run_started(&lines, n) {
                for set in [&mut r.inputs, &mut r.outputs] {
                    loop {
                        let mut grew = false;
                        for a in &all {
                            grew |= extend_backward(set, a);
                            grew |= extend_forward(set, a);
                        }
                        if !grew {
                            break;
                        }
                    }
                }
                run = Some(r);
            }
            if commands(t)
                .iter()
                .any(|c| scope.seals(c, &mut BTreeSet::new()))
            {
                sealed.push(i);
            }
            let mut e = (First::Clear, None);
            for c in commands(t) {
                match scope.command(&c, &set) {
                    First::Clear => {}
                    First::Key => {
                        e = (First::Key, run.clone());
                        break;
                    }
                    First::Read => {
                        let direct = name_args(&c).is_none_or(|(n, _)| scope.body(&n).is_none());
                        let named = vars(&c).into_iter().filter(|v| set.contains(v)).collect();
                        named_by.insert(i, direct.then_some(named));
                        e = (First::Read, None);
                        break;
                    }
                }
            }
            if e.0 != First::Clear {
                events.push((i, e.0, e.1));
            }
        }
        for (n, (i, e, _)) in events.iter().enumerate() {
            if *e != First::Read {
                continue;
            }
            let named = named_by.get(i).cloned().flatten();
            let covered = events[..n].iter().any(|(k, x, run)| {
                *x == First::Key
                    && blocks[*i].starts_with(&blocks[*k])
                    && match (run, &named) {
                        (Some(run), Some(named)) => {
                            named.iter().any(|v| run.inputs.contains(v))
                                || (named.iter().any(|v| run.outputs.contains(v))
                                    && !sealed.iter().any(|s| s > k && s < i))
                        }
                        _ => true,
                    }
            });
            let key_after = events[n + 1..].iter().any(|(_, x, _)| *x == First::Key);
            if !covered && key_after {
                out.push((f.clone(), *i));
            }
        }
    }
    out
}

/// Where `word` starts as a whole word in `s`.
fn find_word(s: &str, word: &str) -> Option<usize> {
    let mut from = 0;
    while let Some(p) = s[from..].find(word).map(|p| p + from) {
        let before = s[..p].chars().last();
        let after = s[p + word.len()..].chars().next();
        let edge = |c: Option<char>| c.is_none_or(|c| !(c.is_alphanumeric() || c == '_'));
        if edge(before) && edge(after) {
            return Some(p);
        }
        from = p + word.len();
    }
    None
}
