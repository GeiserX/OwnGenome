//! Gate owned interpreter use in source files, scripts, and workflow commands.
//!
//! Count interpreter words even in comments. The allow list pairs the
//! expected use count with an optional mark on a single-command physical line.
//! See the contributor reference in docs/rust.md for the sources and limits.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;

use crate::versions_env;

const USAGE: &str = "usage: og dev python-gate [--root DIR] [--allow FILE] [--list]\n";

/// The allow list, relative to the root.
pub const ALLOW: &str = "tests/python-allow.tsv";

/// The variable a Python oracle was named by. Written in two halves so this
/// file does not hold it as one word and the gate can scan itself.
fn oracle_var() -> String {
    ["OG_", "PYTHON"].concat()
}

/// The program words, each in two halves for the same reason.
const PYTHON: &str = concat!("pyt", "hon");
const PYPY: &str = concat!("py", "py");
const PIP: &str = concat!("pi", "p");
/// The Python image's variable in `versions.env`.
const PYTHON_IMAGE: &str = concat!("PYT", "HON_IMAGE");
const RUNNERS: [&str; 3] = [concat!("pi", "px"), concat!("u", "v"), concat!("u", "vx")];

/// One thing the gate found.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Finding {
    /// The path, relative to the root, with `/`.
    pub file: String,
    /// The 1-based line, 0 for the file itself.
    pub line: usize,
    /// `file`, `shebang`, `call`, `heredoc` or `rust`.
    pub kind: &'static str,
    /// The line, trimmed and cut to 120 characters.
    pub text: String,
    /// The physical line, or empty when a continuation makes a mark ambiguous.
    pub code: String,
}

/// How the gate reads a file's lines.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Lang {
    /// Shell: `#` comments.
    Shell,
    /// A GitHub workflow or action: shell, but a `name:` or `description:`
    /// line is a label, not code.
    Workflow,
    /// Nextflow and Groovy: `//` and `/* */` comments, and `#` comments in
    /// the shell of `script:` blocks.
    Nextflow,
    /// A TSV command table: `#` lines are comments, the rest is shell.
    CommandTable,
    /// JavaScript and TypeScript: `//` and `/* */` comments.
    Script,
    /// Rust.
    Rust,
    /// Anything else: only the file name and the first line count.
    Other,
}

fn lang(rel: &str, text: &str) -> Lang {
    let first_line = text.lines().next().unwrap_or("");
    let name = rel.rsplit('/').next().unwrap_or(rel);
    let ext = name.rsplit_once('.').map(|(_, e)| e).unwrap_or("");
    match ext {
        "sh" | "bash" | "ksh" | "zsh" | "mk" | "bats" => return Lang::Shell,
        // `og.dockerfile`, `og.Dockerfile`.
        "dockerfile" | "Dockerfile" => return Lang::Shell,
        "nf" | "config" | "groovy" => return Lang::Nextflow,
        "rs" => return Lang::Rust,
        "js" | "mjs" | "cjs" | "jsx" | "ts" | "mts" | "cts" | "tsx" => return Lang::Script,
        // Workflows and actions run code; the rest of .github (Dependabot,
        // issue forms) is data. A local action may live anywhere
        // (`uses: ./tools/act`), and Gitea and Forgejo read workflows of
        // their own.
        "yml" | "yaml"
            if [
                ".github/workflows/",
                ".github/actions/",
                ".gitea/workflows/",
                ".forgejo/workflows/",
            ]
            .iter()
            .any(|d| rel.starts_with(d))
                || matches!(name, "action.yml" | "action.yaml") =>
        {
            return Lang::Workflow;
        }
        "tsv" if is_command_table(text) => return Lang::CommandTable,
        _ => {}
    }
    let make_or_just = matches!(
        name,
        "Makefile" | "makefile" | "GNUmakefile" | "justfile" | "Justfile" | ".justfile"
    );
    if name.starts_with("Dockerfile") || name.starts_with("Containerfile") || make_or_just {
        return Lang::Shell;
    }
    // A shell shebang makes a shell script, whatever the name's suffix
    // (`bin/report.local`).
    let shell_script = shebang_program(first_line)
        .is_some_and(|p| matches!(p.as_str(), "sh" | "bash" | "dash" | "ksh" | "zsh" | "bats"));
    if shell_script {
        return Lang::Shell;
    }
    Lang::Other
}

/// Does this TSV have a `command` column?
fn is_command_table(text: &str) -> bool {
    command_column(text).is_some()
}

/// The index of a TSV's `command` column. Its header is one of the leading
/// `#` lines (`#var<TAB>opts<TAB>needs<TAB>command<TAB>expect`) or the
/// first line after them.
fn command_column(text: &str) -> Option<usize> {
    for line in text.lines().take(20) {
        let col = line
            .trim_start_matches('#')
            .split('\t')
            .position(|c| c.trim() == "command");
        if col.is_some() || !line.starts_with('#') {
            return col;
        }
    }
    None
}

/// Records whether a folded workflow block joins each physical line with
/// the next. Literal blocks preserve the line breaks.
struct YamlBlocks {
    folded: Vec<bool>,
}

fn yaml_blocks(text: &str) -> YamlBlocks {
    let lines: Vec<&str> = text.lines().collect();
    let mut out = YamlBlocks {
        folded: vec![false; lines.len()],
    };
    let lead = |l: &str| l.len() - l.trim_start_matches(' ').len();
    // The block indicator a key line ends with: `>` or `|`, with any
    // chomping and indent indicators (`>-`, `|+`, `>2`).
    let head = |l: &str| {
        let code = l.split(" #").next().unwrap_or(l).trim_end();
        code.rsplit_once(": ").and_then(|(_, v)| {
            let mut c = v.chars();
            let kind = c.next().filter(|k| matches!(k, '>' | '|'))?;
            c.all(|c| matches!(c, '-' | '+') || c.is_ascii_digit())
                .then_some(kind)
        })
    };
    let mut i = 0;
    while i < lines.len() {
        let Some(kind) = head(lines[i]) else {
            i += 1;
            continue;
        };
        let key = lead(lines[i]);
        let mut j = i + 1;
        let mut indent = None;
        while j < lines.len() {
            let l = lines[j];
            if l.trim().is_empty() {
                j += 1;
                continue;
            }
            let at = *indent.get_or_insert(lead(l));
            if at <= key || lead(l) < at {
                break;
            }
            j += 1;
        }
        let at = indent.unwrap_or(0);
        for k in i + 1..j {
            out.folded[k] = kind == '>'
                && k + 1 < j
                && !lines[k].trim().is_empty()
                && !lines[k + 1].trim().is_empty()
                && lead(lines[k]) == at
                && lead(lines[k + 1]) == at;
        }
        i = j;
    }
    out
}

/// A workflow line that is a label: `name:` or `description:`, also as
/// the first key of a list item.
/// The program a `#!` line runs: the base name of its first word, or of the
/// first word after `env` and its options and assignments.
fn shebang_program(line: &str) -> Option<String> {
    let rest = line.trim_start().strip_prefix("#!")?;
    let mut words = rest.split_whitespace();
    let base = |w: &str| w.rsplit('/').next().unwrap_or(w).to_owned();
    let first = base(words.next()?);
    if first != "env" {
        return Some(first);
    }
    let mut skip_value = false;
    for w in words {
        if skip_value {
            skip_value = false;
            continue;
        }
        if w == "-u" || w == "-C" || w == "--unset" || w == "--chdir" {
            skip_value = true;
            continue;
        }
        if w.starts_with('-') || w.contains('=') {
            continue;
        }
        return Some(base(w));
    }
    None
}

/// Python, the interpreter, the interpreter, and PyPy's PyPy, PyPy, PyPy: not
/// the interpreter/ (a path part) and not Python. (a sentence).
fn is_python_program(word: &str) -> bool {
    [PYTHON, PYPY]
        .iter()
        .any(|p| word.strip_prefix(p).is_some_and(version_suffix))
}

/// "", "3" or "3.12": not "3." (a sentence).
fn version_suffix(rest: &str) -> bool {
    rest.bytes().all(|b| b.is_ascii_digit() || b == b'.') && !rest.ends_with('.')
}

/// A package runner that runs Python: the package installer, the package installer, the package installer, the package installer, the package runner, the package runner.
fn is_runner_program(word: &str) -> bool {
    RUNNERS.contains(&word) || word.strip_prefix(PIP).is_some_and(version_suffix)
}

/// A `#!` line whose program is a Python or a package runner that runs one
/// (`#!/usr/bin/env -S the package runner run --script`, `#!/usr/bin/env the package installer run`).
fn shebang_is_python(line: &str) -> bool {
    shebang_program(line).is_some_and(|p| is_python_program(&p) || is_runner_program(&p))
}

fn word_start(b: &[u8], s: usize) -> bool {
    if s == 0 {
        return true;
    }
    let p = b[s - 1];
    if p.is_ascii_whitespace() || b"\"'`(;|&#{/[,=\\".contains(&p) {
        return true;
    }
    (p == b'-' || p == b'+') && {
        let head = &b[..s - 1];
        let head = head.strip_suffix(b":").unwrap_or(head);
        let name = head
            .iter()
            .rev()
            .take_while(|c| c.is_ascii_alphanumeric() || **c == b'_')
            .count();
        name > 0 && head[..head.len() - name].ends_with(b"${")
    }
}

/// How many Python program words a code line holds (Python, the interpreter,
/// pythonX.Y, the package installer, the package installer, the package installer, the package runner, the package runner): each is a use.
fn python_words(code: &str) -> usize {
    python_words_matching(code, |_| true)
}

fn python_words_matching(code: &str, include: impl Fn(usize) -> bool) -> usize {
    let b = code.as_bytes();
    let mut uses = 0;
    for s in 0..b.len() {
        if !matches!(b[s], b'p' | b'u') || !include(s) || !word_start(b, s) {
            continue;
        }
        let mut e = s;
        while e < b.len() && (b[e].is_ascii_lowercase() || b[e].is_ascii_digit() || b[e] == b'.') {
            e += 1;
        }
        // A redirection may follow at once (`the interpreter</dev/null`); a `/`
        // may not (`site-packages/the interpreter/`). A `\` ends a word only
        // before an escaped quote (`"sh -c \"the interpreter\""`), not in `\n` or `\.`.
        let after_ok = e == b.len() || {
            let n = b[e];
            n.is_ascii_whitespace()
                || b"\"'`;|&)}<>,".contains(&n)
                || (n == b'\\' && matches!(b.get(e + 1), Some(b'"' | b'\'')))
        };
        // `{Python}`, `${Python}`: a variable or a format placeholder.
        let braced = s > 0 && b[s - 1] == b'{' && b.get(e) == Some(&b'}');
        let word = &code[s..e];
        if after_ok && !braced && (is_python_program(word) || is_runner_program(word)) {
            uses += 1;
        }
    }
    uses
}

/// A workflow step that installs a Python: its `uses:` key, in a block
/// mapping (`- uses: x`) or a flow mapping (`- {name: n, uses: x}`), names
/// a `setup-Python` or `setup-the package runner` action, at any owner and ref.
fn setup_python(code: &str) -> bool {
    let mut from = 0;
    while let Some(k) = code[from..].find("uses:") {
        let s = from + k;
        from = s + 5;
        // The key starts the line (after `- `) or follows `{` or `,`: not a
        // `- uses:` inside a printed string.
        let before = code[..s].trim();
        if !(before.is_empty() || before == "-" || before.ends_with('{') || before.ends_with(',')) {
            continue;
        }
        let value = code[from..].trim_start();
        let value = value.trim_start_matches(['"', '\'']);
        let action = value
            .split(['@', ',', '}', '"', '\'', ' ', '\t'])
            .next()
            .unwrap_or("");
        let name = action.rsplit('/').next().unwrap_or("");
        if name == ["setup-", PYTHON].concat() || name == ["setup-", RUNNERS[1]].concat() {
            return true;
        }
    }
    false
}

/// The heredocs a code line opens, in order: each delimiter with its quotes
/// and backslashes removed (`<<'EOF'` ends at `EOF`), and whether `<<-`
/// lets the closing line start with tabs. Only a `<<` outside quotes is an
/// operator (`printf 'x <<PY'` prints text), and `<<<` is a here-string. A
/// Groovy `"""` or `'''` opens a string whose body is shell, so it does not
/// count as a quote.
fn heredoc_delims(code: &str) -> Vec<(String, bool)> {
    let b = code.as_bytes();
    let mut out = Vec::new();
    let (mut single, mut double) = (false, false);
    let mut i = 0;
    while i < b.len() {
        if b[i..].starts_with(b"\"\"\"") || b[i..].starts_with(b"'''") {
            i += 3;
            continue;
        }
        match b[i] {
            b'\\' if !single => {
                i += 2;
                continue;
            }
            b'\'' if !double => single = !single,
            b'"' if !single => double = !double,
            b'<' if !single && !double && b.get(i + 1) == Some(&b'<') => {
                if b.get(i + 2) == Some(&b'<') {
                    i += 3;
                    continue;
                }
                i += 2;
                let dash = b.get(i) == Some(&b'-');
                while i < b.len() && (b[i] == b'-' || b[i] == b'~' || b[i] == b' ' || b[i] == b'\t')
                {
                    i += 1;
                }
                // Bytes, so a UTF-8 delimiter (`FINÉ`) stays whole.
                let mut word: Vec<u8> = Vec::new();
                let mut q = 0u8;
                while i < b.len() {
                    let c = b[i];
                    if q != 0 {
                        if c == q {
                            q = 0;
                        } else {
                            word.push(c);
                        }
                    } else if c == b'\'' || c == b'"' {
                        q = c;
                    } else if c == b'\\' {
                        if let Some(&n) = b.get(i + 1) {
                            word.push(n);
                        }
                        i += 1;
                    } else if c.is_ascii_whitespace() || b";|&<>()".contains(&c) {
                        break;
                    } else {
                        word.push(c);
                    }
                    i += 1;
                }
                if !word.is_empty() {
                    out.push((String::from_utf8_lossy(&word).into_owned(), dash));
                }
                continue;
            }
            _ => {}
        }
        i += 1;
    }
    out
}

/// Does this code line open a heredoc whose delimiter says Python
/// (`<<'PY'`, `<<-EOF_PYTHON`, `<<EOPY`)?
fn python_heredoc(code: &str) -> bool {
    heredoc_delims(code).iter().any(|(d, _)| {
        let word: String = d
            .chars()
            .take_while(|c| c.is_ascii_alphanumeric() || *c == '_')
            .collect();
        let up = word.to_ascii_uppercase();
        up.starts_with("PY") || up.contains("PYTHON") || up == "EOPY"
    })
}

/// The index just after the `)` that closes the `(` at `open`, outside
/// quotes and nested parentheses (`$(a "b)" (c))`), or the end.
fn close_paren(c: &[char], open: usize) -> usize {
    let mut depth = 0usize;
    let mut i = open;
    while i < c.len() {
        match c[i] {
            '\\' => i += 1,
            '\'' => {
                i += 1;
                while i < c.len() && c[i] != '\'' {
                    i += 1;
                }
            }
            '"' => {
                i += 1;
                while i < c.len() && c[i] != '"' {
                    if c[i] == '\\' {
                        i += 1;
                    } else if c[i] == '$' && c.get(i + 1) == Some(&'(') {
                        i = close_paren(c, i + 1);
                        continue;
                    }
                    i += 1;
                }
            }
            '(' => depth += 1,
            ')' => {
                depth -= 1;
                if depth == 0 {
                    return i + 1;
                }
            }
            _ => {}
        }
        i += 1;
    }
    c.len()
}

/// The words and operators of a shell command, and the text inside its
/// quotes and substitutions. A quoted string is part of its word, blanks
/// and operators included (`"$dir/my tool.txt"` is the one word
/// `$dir/my tool.txt`), and its quote characters are dropped; a `\` keeps
/// the character after it. A `${…}`, a command substitution (`$(…)`,
/// `` `…` ``) and a process substitution (`<(…)`, `>(…)`) stay one word.
/// A run of `; | & ( ) < >` outside them is one operator. Groovy's `"""`
/// and `'''` open the shell body of a Nextflow script: they are no quote.
///
/// The second list holds the text of every quoted string and substitution,
/// as the shell that runs it gets it: a command may stand there
/// (`sh -c '…'`, `$(…)`, a JavaScript or Groovy string).
fn shell_tokens(code: &str) -> (Vec<String>, Vec<String>) {
    let c: Vec<char> = code.chars().collect();
    let text = |a: usize, b: usize| -> String { c[a.min(b)..b].iter().collect() };
    let (mut out, mut inner) = (Vec::new(), Vec::new());
    // The word being read, and whether a quote made it a word even if empty.
    let mut cur = String::new();
    let mut word = false;
    let mut i = 0;
    while i < c.len() {
        let ch = c[i];
        if matches!(ch, '"' | '\'') && c.get(i + 1) == Some(&ch) && c.get(i + 2) == Some(&ch) {
            i += 3;
            continue;
        }
        match ch {
            '\'' => {
                let e = (i + 1..c.len()).find(|&k| c[k] == '\'').unwrap_or(c.len());
                let body = text(i + 1, e);
                cur.push_str(&body);
                inner.push(body);
                word = true;
                i = e + 1;
                continue;
            }
            '"' => {
                // `\` escapes `"`, `\`, `$` and `` ` `` only; a `$(…)` may
                // hold quotes of its own.
                let mut body = String::new();
                i += 1;
                while i < c.len() && c[i] != '"' {
                    if c[i] == '\\' && i + 1 < c.len() {
                        if !matches!(c[i + 1], '"' | '\\' | '$' | '`') {
                            body.push('\\');
                        }
                        body.push(c[i + 1]);
                        i += 2;
                    } else if c[i] == '$' && c.get(i + 1) == Some(&'(') {
                        let e = close_paren(&c, i + 1);
                        body.push_str(&text(i, e));
                        i = e;
                    } else {
                        body.push(c[i]);
                        i += 1;
                    }
                }
                cur.push_str(&body);
                inner.push(body);
                word = true;
                i += 1;
                continue;
            }
            '`' => {
                let e = (i + 1..c.len()).find(|&k| c[k] == '`').unwrap_or(c.len());
                cur.push_str(&text(i, (e + 1).min(c.len())));
                inner.push(text(i + 1, e));
                word = true;
                i = e + 1;
                continue;
            }
            '\\' => {
                cur.extend(c.get(i + 1));
                word = true;
                i += 2;
                continue;
            }
            '$' if c.get(i + 1) == Some(&'(') => {
                let e = close_paren(&c, i + 1);
                cur.push_str(&text(i, e));
                inner.push(text(i + 2, e.saturating_sub(1)));
                word = true;
                i = e;
                continue;
            }
            '$' if c.get(i + 1) == Some(&'{') => {
                let mut depth = 0usize;
                while i < c.len() {
                    cur.push(c[i]);
                    if c[i] == '{' {
                        depth += 1;
                    } else if c[i] == '}' {
                        depth -= 1;
                        if depth == 0 {
                            break;
                        }
                    }
                    i += 1;
                }
                word = true;
                i += 1;
                continue;
            }
            // A process substitution is a word: the path of a pipe.
            '<' | '>' if c.get(i + 1) == Some(&'(') && !word => {
                let e = close_paren(&c, i + 1);
                out.push(text(i, e));
                inner.push(text(i + 2, e.saturating_sub(1)));
                i = e;
                continue;
            }
            ';' | '|' | '&' | '(' | ')' | '<' | '>' => {
                if word {
                    out.push(std::mem::take(&mut cur));
                    word = false;
                }
                let mut op = String::from(ch);
                i += 1;
                while i < c.len() && ";|&()<>".contains(c[i]) {
                    // `< <(…)` is a redirection from a process substitution.
                    if matches!(c[i], '<' | '>') && c.get(i + 1) == Some(&'(') {
                        break;
                    }
                    op.push(c[i]);
                    i += 1;
                }
                out.push(op);
                continue;
            }
            c if c.is_whitespace() => {
                if word {
                    out.push(std::mem::take(&mut cur));
                    word = false;
                }
            }
            _ => {
                cur.push(ch);
                word = true;
            }
        }
        i += 1;
    }
    if word {
        out.push(cur);
    }
    (out, inner)
}

/// Can this character be part of a shell variable's name?
fn name_char(c: char) -> bool {
    c.is_ascii_alphanumeric() || c == '_'
}

/// Is this word a container engine: `docker`, `podman` or `nerdctl` by
/// any path, or the repository's engine variables `$CONTAINER_ENGINE` and
/// `$ENGINE`, bare or braced with any tail (`${CONTAINER_ENGINE:-docker}`)?
fn engine_word(word: &str) -> bool {
    let var = word.strip_prefix("${").or_else(|| word.strip_prefix('$'));
    if let Some(v) = var {
        let name: String = v.chars().take_while(|&c| name_char(c)).collect();
        return matches!(name.as_str(), "CONTAINER_ENGINE" | "ENGINE");
    }
    matches!(
        word.rsplit('/').next().unwrap_or(""),
        "docker" | "podman" | "nerdctl"
    )
}

/// The global options of docker, podman and nerdctl that take a value in
/// the next word (`docker --log-level error run`).
const ENGINE_VALUE_OPTIONS: [&str; 24] = [
    "-c",
    "--context",
    "-H",
    "--host",
    "--config",
    "-l",
    "--log-level",
    "--tlscacert",
    "--tlscert",
    "--tlskey",
    "--connection",
    "--url",
    "--identity",
    "--root",
    "--runroot",
    "--storage-driver",
    "--cgroup-manager",
    "--runtime",
    "--tmpdir",
    "-n",
    "--namespace",
    "-a",
    "--address",
    "--data-root",
];

/// Is this word the Python image: `$PYTHON_IMAGE` or `${PYTHON_IMAGE…}`
/// with any tail that cannot continue the name (`:-`, `%@*`, `#…`), or a
/// `Python` or `PyPy` reference with any tag or digest, bare, under
/// `library/`, `docker.io/` or `index.docker.io/`, or any registry's
/// `…/library/` (`Python:3.15`, `docker.io/library/Python@sha256:…`)?
fn python_image_ref(word: &str) -> bool {
    if let Some(r) = word.strip_prefix("${") {
        return r
            .strip_prefix(PYTHON_IMAGE)
            .is_some_and(|rest| rest.chars().next().is_some_and(|c| !name_char(c)));
    }
    if let Some(r) = word.strip_prefix('$') {
        return r
            .strip_prefix(PYTHON_IMAGE)
            .is_some_and(|rest| !rest.starts_with(name_char));
    }
    let name = word.split('@').next().unwrap_or(word);
    let slash = name.rfind('/').map_or(0, |k| k + 1);
    let repo = &name[..name[slash..].find(':').map_or(name.len(), |k| slash + k)];
    [PYTHON, PYPY].iter().any(|p| {
        let library = format!("library/{p}");
        repo == *p
            || repo == library
            || repo.ends_with(&format!("/{library}"))
            || repo == format!("docker.io/{p}")
            || repo == format!("index.docker.io/{p}")
    })
}

/// Is this word a whole image variable other than the Python image's
/// (`$OG_IMAGE`, `${CRANE_IMAGE}`, `${CRANE_IMAGE:?}`)? Guard's image check
/// makes every pinned image a `versions.env` `*_IMAGE` variable, so in a
/// run this word is the image operand and the words after it its program.
fn other_image_var(word: &str) -> bool {
    let name = if let Some(r) = word.strip_prefix("${") {
        let end = r.find(|c: char| !name_char(c)).unwrap_or(r.len());
        let rest = &r[end..];
        if !(rest == "}" || (rest.ends_with('}') && rest.starts_with([':', '-', '%', '#']))) {
            return false;
        }
        &r[..end]
    } else if let Some(r) = word.strip_prefix('$') {
        if !r.chars().all(name_char) {
            return false;
        }
        r
    } else {
        return false;
    };
    name.len() > "_IMAGE".len() && name.ends_with("_IMAGE") && name != PYTHON_IMAGE
}

/// Does a command run the Python image with no program after the image?
/// Then the image's own the interpreter, its default command, runs what comes on
/// stdin (`docker run -i "$PYTHON_IMAGE" <<'END'`, `… < tool.txt`,
/// `<<< '…'`). The run is `run`, or `create` with stdin kept open (`-i`,
/// `--interactive`, a cluster such as `-it`: the container's the interpreter reads
/// it when `docker start -ai` starts it; without it the interpreter gets nothing,
/// so a `docker create "$PYTHON_IMAGE"` before a `docker cp` runs no
/// Python) of docker, podman, nerdctl or the
/// repository's engine variable, after any global options and an optional
/// `container`, or the scripts' `run_in`. A redirection may stand anywhere
/// in the command (`docker run -i < tool.txt "$PYTHON_IMAGE"`): it and its
/// target are skipped, and a word after it is still the program
/// (`... < x sh`). A target is one word even when quoted with blanks or a
/// process substitution (`< <(cat x)`). A bare `Python` image is a program
/// word already, so it is not counted twice. The scan stops at another
/// image's variable (`other_image_var`): that is the image operand, and a
/// Python image after it is an argument of its program. A command inside
/// quotes or a substitution is read the same way (`sh -c '…'`, `$(…)`).
fn python_image_runs(code: &str) -> usize {
    let (tokens, inner) = shell_tokens(code);
    count_image_defaults(&tokens) + inner.iter().map(|s| python_image_runs(s)).sum::<usize>()
}

fn count_image_defaults(toks: &[String]) -> usize {
    // `;`, `|`, `&`, `&&`, `||`, `(` and `)` end the command; `<`, `>`,
    // `<<`, `<<<`, `>&`, `&>` and the like are redirections, each with one
    // word after it. A process substitution is a word.
    let control = |t: &str| {
        t.starts_with([';', '|', '(', ')']) || (t.starts_with('&') && !t.starts_with("&>"))
    };
    let redirect = |t: &str| {
        (t.starts_with(['<', '>']) && !t.starts_with("<(") && !t.starts_with(">("))
            || t.starts_with("&>")
    };
    // A file descriptor before a redirection (`2>/dev/null`) is no word of
    // the command.
    let fd = |p: usize| {
        toks[p].bytes().all(|c| c.is_ascii_digit()) && toks.get(p + 1).is_some_and(|n| redirect(n))
    };
    // An option that keeps a created container's stdin open: `-i`,
    // `--interactive`, `--interactive=true`, or a short cluster with an `i`
    // (`-it`, `-ti`).
    let interactive = |t: &str| {
        t == "--interactive"
            || t == "--interactive=true"
            || t.strip_prefix('-').is_some_and(|c| {
                !c.is_empty() && c.bytes().all(|b| b.is_ascii_alphabetic()) && c.contains('i')
            })
    };
    let mut count = 0;
    for i in 0..toks.len() {
        let mut from = None;
        let mut create = false;
        if engine_word(&toks[i]) {
            let mut j = i + 1;
            while let Some(t) = toks.get(j).filter(|t| t.starts_with('-')) {
                j += if ENGINE_VALUE_OPTIONS.contains(&t.as_str()) {
                    2
                } else {
                    1
                };
            }
            if toks.get(j).is_some_and(|t| t == "container") {
                j += 1;
            }
            if toks.get(j).is_some_and(|t| t == "run" || t == "create") {
                create = toks[j] == "create";
                from = Some(j + 1);
            }
        } else if toks[i] == "run_in" {
            from = Some(i + 1);
        }
        let Some(mut j) = from else { continue };
        // An `--entrypoint` runs in place of the image's interpreter; an empty
        // one (`--entrypoint ''`) leaves the interpreter to run. A Python program
        // as the entrypoint is a program word, counted already.
        let mut entrypoint = false;
        // A `create` counts only with stdin kept open.
        let mut stdin = !create;
        while j < toks.len() && !control(&toks[j]) {
            if redirect(&toks[j]) {
                j += 2;
                continue;
            }
            if other_image_var(&toks[j]) {
                break;
            }
            if interactive(&toks[j]) {
                stdin = true;
            }
            if toks[j] == "--entrypoint" {
                entrypoint = toks.get(j + 1).is_some_and(|v| !v.is_empty());
                j += 2;
                continue;
            }
            if let Some(v) = toks[j].strip_prefix("--entrypoint=") {
                entrypoint = !v.is_empty();
                j += 1;
                continue;
            }
            if python_image_ref(&toks[j]) {
                if entrypoint || !stdin || python_words(&toks[j]) > 0 {
                    break;
                }
                // The program: the first word after the image that is no
                // redirection, no target of one and no descriptor.
                let mut p = j + 1;
                loop {
                    match toks.get(p) {
                        None => {
                            count += 1;
                            break;
                        }
                        Some(t) if control(t) || t.starts_with('#') => {
                            count += 1;
                            break;
                        }
                        Some(t) if redirect(t) => p += 2,
                        Some(_) if fd(p) => p += 1,
                        Some(_) => break,
                    }
                }
                break;
            }
            j += 1;
        }
    }
    count
}

/// A shell command continued with `\` from the lines before, so a run of
/// the Python image is read whole.
#[derive(Default)]
struct Continued(String);

impl Continued {
    /// Accumulate a continuation. On its last line, return the commands
    /// that run a Python image's default program.
    fn python_image_runs(&mut self, code: &str) -> usize {
        let whole = if self.0.is_empty() {
            code.to_owned()
        } else {
            format!("{}{code}", self.0)
        };
        match whole.trim_end().strip_suffix('\\') {
            Some(head) => {
                self.0 = head.to_owned();
                0
            }
            None => {
                self.0.clear();
                python_image_runs(&whole)
            }
        }
    }
}

/// Scan the full code line. The lexer consumes redirections and parameter
/// expansions before looking for a container image or a command separator.
fn script_uses(code: &str, workflow: bool, image_runs: usize) -> (usize, &'static str) {
    let words = python_words(code);
    let setup = usize::from(workflow && setup_python(code));
    let calls = words + setup + image_runs;
    if python_heredoc(code) {
        // A heredoc and its interpreter can describe one use. With shell
        // operators on the line they may be separate, so disallow a mark
        // even if only one interpreter word was recognized.
        let separate = code.contains([';', '|', '&']);
        (
            if separate { calls.max(2) } else { calls.max(1) },
            "heredoc",
        )
    } else {
        (calls, "call")
    }
}

fn excerpt(line: &str) -> String {
    let t = line.trim();
    if t.chars().count() <= 120 {
        t.to_owned()
    } else {
        let cut: String = t.chars().take(117).collect();
        format!("{cut}...")
    }
}

/// A finding on line `line` (1-based, 0 for the file) of `rel`: `text` is
/// the whole line and `code` is its text for mark checks.
fn finding(rel: &str, line: usize, kind: &'static str, text: &str, code: &str) -> Finding {
    Finding {
        file: rel.to_owned(),
        line,
        kind,
        text: excerpt(text),
        code: code.trim().to_owned(),
    }
}

/// The `file` finding of a path whose name is a Python file's: Python,
/// a notebook, a zip app (`.pyz`), Cython (`.pyx`, `.pxd`), a template of a Python file
/// (`.py.in`) or Snakemake, which is Python (`Snakefile`, `.smk`).
fn python_name(rel: &str) -> Option<Finding> {
    let name = rel.rsplit('/').next().unwrap_or(rel);
    ([
        ".py", ".pyw", ".pyi", ".ipynb", ".pyz", ".pyx", ".pxd", ".py.in", ".smk",
    ]
    .iter()
    .any(|e| name.ends_with(e))
        || matches!(name, "Snakefile" | "snakefile"))
    .then(|| finding(rel, 0, "file", "a Python file", ""))
}

/// A Makefile or a justfile: an indented recipe line may start with `@`,
/// `-` or `+`, which make and just take off before the shell runs it.
fn recipe_file(rel: &str) -> bool {
    let name = rel.rsplit('/').next().unwrap_or(rel);
    name.ends_with(".mk")
        || matches!(
            name,
            "Makefile" | "makefile" | "GNUmakefile" | "justfile" | "Justfile" | ".justfile"
        )
}

/// The findings in one file's text: one per use, so a line with two
/// Python commands has two.
pub fn scan_text(rel: &str, text: &str) -> Vec<Finding> {
    let mut out: Vec<Finding> = python_name(rel).into_iter().collect();
    let first = text.lines().next().unwrap_or("");
    if shebang_is_python(first) {
        out.push(finding(rel, 1, "shebang", first, first));
    }
    match lang(rel, text) {
        Lang::Other => {}
        Lang::Rust => scan_rust(rel, text, &mut out),
        l @ (Lang::Shell | Lang::Workflow | Lang::Nextflow | Lang::CommandTable | Lang::Script) => {
            let recipes = recipe_file(rel);
            let column = (l == Lang::CommandTable)
                .then(|| command_column(text))
                .flatten();
            let workflow = l == Lang::Workflow;
            let blocks = workflow.then(|| yaml_blocks(text));
            let mut command = Continued::default();
            for (i, line) in text.lines().enumerate() {
                let n = i + 1;
                let mut code = match column.filter(|_| !line.starts_with('#')) {
                    Some(c) => line.split('\t').nth(c).unwrap_or(""),
                    None => line,
                };
                if recipes && code.starts_with([' ', '\t']) {
                    code = code.trim_start().trim_start_matches(['@', '-', '+']);
                }
                if n > 1 && shebang_is_python(code) {
                    out.push(finding(rel, n, "shebang", line, code));
                    continue;
                }
                let folded = blocks.as_ref().is_some_and(|b| b.folded[i]);
                let continued = !command.0.is_empty();
                let images = if folded {
                    command.python_image_runs(&format!("{code} \\"))
                } else {
                    command.python_image_runs(code)
                };
                let (count, kind) = script_uses(code, workflow, images);
                for _ in 0..count {
                    let marked = if continued || folded { "" } else { code };
                    out.push(finding(rel, n, kind, line, marked));
                }
            }
        }
    }
    out
}

/// What each byte of Rust source is.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Part {
    Code,
    Str,
    Comment,
}

/// Marks each byte of Rust source as code, string or comment: line and
/// block comments (nested), strings with escapes, raw strings, byte
/// strings, and char literals told from lifetimes.
fn rust_parts(src: &str) -> Vec<Part> {
    let b = src.as_bytes();
    let mut part = vec![Part::Code; b.len()];
    let mut i = 0;
    while i < b.len() {
        let c = b[i];
        if c == b'/' && b.get(i + 1) == Some(&b'/') {
            while i < b.len() && b[i] != b'\n' {
                part[i] = Part::Comment;
                i += 1;
            }
        } else if c == b'/' && b.get(i + 1) == Some(&b'*') {
            let mut depth = 0usize;
            while i < b.len() {
                if b[i] == b'/' && b.get(i + 1) == Some(&b'*') {
                    depth += 1;
                    part[i] = Part::Comment;
                    part[i + 1] = Part::Comment;
                    i += 2;
                } else if b[i] == b'*' && b.get(i + 1) == Some(&b'/') {
                    depth -= 1;
                    part[i] = Part::Comment;
                    part[i + 1] = Part::Comment;
                    i += 2;
                    if depth == 0 {
                        break;
                    }
                } else {
                    part[i] = Part::Comment;
                    i += 1;
                }
            }
        } else if (c == b'r' || (c == b'b' && b.get(i + 1) == Some(&b'r')))
            && (i == 0 || !(b[i - 1].is_ascii_alphanumeric() || b[i - 1] == b'_'))
            && {
                let j = if c == b'b' { i + 2 } else { i + 1 };
                let mut k = j;
                while b.get(k) == Some(&b'#') {
                    k += 1;
                }
                b.get(k) == Some(&b'"')
            }
        {
            let j = if c == b'b' { i + 2 } else { i + 1 };
            let mut k = j;
            while b[k] == b'#' {
                k += 1;
            }
            let hashes = k - j;
            let close: Vec<u8> = std::iter::once(b'"')
                .chain(std::iter::repeat_n(b'#', hashes))
                .collect();
            // The prefix and the opening quote are code, the body a string.
            let body = k + 1;
            let end = b[body..]
                .windows(close.len())
                .position(|w| w == close.as_slice())
                .map_or(b.len(), |p| body + p);
            for p in &mut part[body..end] {
                *p = Part::Str;
            }
            i = (end + close.len()).min(b.len());
        } else if c == b'"' {
            i += 1;
            while i < b.len() && b[i] != b'"' {
                if b[i] == b'\\' {
                    part[i] = Part::Str;
                    i += 1;
                }
                if i < b.len() {
                    part[i] = Part::Str;
                    i += 1;
                }
            }
            i += 1;
        } else if c == b'\'' {
            // 'x', '\n', '\u{..}' are chars; 'a in &'a str is a lifetime.
            if b.get(i + 1) == Some(&b'\\') {
                let mut k = i + 2;
                while k < b.len() && b[k] != b'\'' {
                    k += 1;
                }
                i = k + 1;
            } else if b.get(i + 2) == Some(&b'\'') {
                i += 3;
            } else if let Some(ch) = src[i + 1..].chars().next() {
                let w = ch.len_utf8();
                i += if b.get(i + 1 + w) == Some(&b'\'') {
                    2 + w
                } else {
                    1
                };
            } else {
                i += 1;
            }
        } else {
            i += 1;
        }
    }
    part
}

/// The lines of a Rust string literal's body as the program gets them,
/// each with the source position it starts at (`start` is the body's). In
/// an ordinary literal the escapes are decoded (`\x33` and `\u{33}` are
/// `3`, `\"` is `"`, a `\` at the end of a line joins the next one and the
/// blanks it starts with); a raw literal keeps its text. A real line break
/// or a `\n` ends a line in both, as it does for the shell that may run it.
fn literal_lines(body: &str, start: usize, raw: bool) -> Vec<(String, usize)> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut at = start;
    let mut it = body.char_indices().peekable();
    while let Some((j, c)) = it.next() {
        if c == '\n' {
            out.push((std::mem::take(&mut cur), at));
            at = start + j + 1;
            continue;
        }
        if c != '\\' {
            cur.push(c);
            continue;
        }
        if raw {
            if it.next_if(|&(_, n)| n == 'n').is_some() {
                out.push((std::mem::take(&mut cur), at));
                at = start + j + 2;
            } else {
                cur.push('\\');
            }
            continue;
        }
        let Some((k, e)) = it.next() else { break };
        match e {
            'n' => {
                out.push((std::mem::take(&mut cur), at));
                at = start + k + 1;
            }
            't' => cur.push('\t'),
            'r' => cur.push('\r'),
            '0' => cur.push('\0'),
            'x' => {
                let mut hex = String::new();
                while hex.len() < 2 {
                    match it.next_if(|&(_, h)| h.is_ascii_hexdigit()) {
                        Some((_, h)) => hex.push(h),
                        None => break,
                    }
                }
                cur.extend(u8::from_str_radix(&hex, 16).ok().map(char::from));
            }
            'u' if it.next_if(|&(_, h)| h == '{').is_some() => {
                let mut hex = String::new();
                for (_, h) in it.by_ref() {
                    if h == '}' {
                        break;
                    }
                    if h != '_' {
                        hex.push(h);
                    }
                }
                cur.extend(u32::from_str_radix(&hex, 16).ok().and_then(char::from_u32));
            }
            '\n' => while it.next_if(|&(_, w)| w.is_whitespace()).is_some() {},
            other => cur.push(other),
        }
    }
    out.push((cur, at));
    out
}

fn scan_rust(rel: &str, src: &str, out: &mut Vec<Finding>) {
    let part = rust_parts(src);
    let line_of = |pos: usize| src[..pos].bytes().filter(|&c| c == b'\n').count() + 1;
    let line_range = |pos: usize| {
        let s = src[..pos].rfind('\n').map_or(0, |k| k + 1);
        let e = src[pos..].find('\n').map_or(src.len(), |k| pos + k);
        s..e
    };
    // Source offsets keep findings in order and tie a constructor to its
    // program literal even when the two start on different lines.
    let mut uses = Vec::new();
    let mut programs = BTreeSet::new();
    // Command::new("…the interpreter") with the call in code and the program a
    // string literal, ordinary or raw (`r"…"`, `r#"…"#`), after any blanks
    // and comments.
    let b = src.as_bytes();
    let needle = "Command::new(";
    let mut from = 0;
    while let Some(k) = src[from..].find(needle) {
        let s = from + k;
        from = s + needle.len();
        if part[s] != Part::Code {
            continue;
        }
        let mut q = from;
        while q < b.len() && (b[q].is_ascii_whitespace() || part[q] == Part::Comment) {
            q += 1;
        }
        let mut open = q;
        if b.get(open) == Some(&b'r') {
            open += 1;
            while b.get(open) == Some(&b'#') {
                open += 1;
            }
        }
        if b.get(open) != Some(&b'"') || part[q] != Part::Code {
            continue;
        }
        let body = open + 1;
        let mut end = body;
        while end < b.len() && part[end] == Part::Str {
            end += 1;
        }
        // `"Python\x33"` is the interpreter; a raw string keeps its backslashes.
        let prog: Vec<String> = literal_lines(&src[body..end], body, open > q)
            .into_iter()
            .map(|(s, _)| s)
            .collect();
        let prog = prog.join("\n");
        let base = prog.rsplit('/').next().unwrap_or(&prog);
        if is_python_program(base) {
            programs.insert(body);
            uses.push((s, line_of(s) == line_of(body)));
        }
    }
    // The oracle variable, in code or in a string (env::var("…")).
    let var = oracle_var();
    let mut from = 0;
    while let Some(k) = src[from..].find(&var) {
        let s = from + k;
        from = s + var.len();
        let word = |c: Option<&u8>| c.is_some_and(|c| c.is_ascii_alphanumeric() || *c == b'_');
        if !word(s.checked_sub(1).and_then(|p| src.as_bytes().get(p)))
            && !word(src.as_bytes().get(from))
        {
            uses.push((s, true));
        }
    }
    // Every string literal, read with the shell rules on each of its lines
    // (a real line break or a `\n` escape) as the program gets them (an
    // ordinary literal's escapes decoded): a program word (`.arg("the interpreter")`,
    // `"sh -c 'the interpreter x'"`), a Python heredoc, a Python `#!` line, or a run
    // of the Python image with no program after it.
    let mut i = 0;
    while i < b.len() {
        if part[i] != Part::Str {
            i += 1;
            continue;
        }
        let start = i;
        while i < b.len() && part[i] == Part::Str {
            i += 1;
        }
        // The body of `r"…"` or `r#"…"#` follows `r"` or `#"`; that of an
        // ordinary or byte string follows `"` or `b"`.
        let raw = start >= 2 && b[start - 1] == b'"' && matches!(b[start - 2], b'r' | b'#');
        if programs.contains(&start) {
            continue;
        }
        let mut command = Continued::default();
        for (piece, at) in literal_lines(&src[start..i], start, raw) {
            if shebang_is_python(&piece) {
                uses.push((at, true));
                continue;
            }
            let images = command.python_image_runs(&piece);
            let (count, _) = script_uses(&piece, false, images);
            uses.extend(std::iter::repeat_n((at, true), count));
        }
    }
    // String contents were scanned above with their escapes decoded. Scan
    // every other interpreter token on the raw line, including in comments.
    let mut start = 0;
    for line in src.split_inclusive('\n') {
        let count = python_words_matching(line, |i| part[start + i] != Part::Str);
        uses.extend(std::iter::repeat_n((start, true), count));
        start += line.len();
    }
    uses.sort_by_key(|(at, _)| *at);
    for (at, markable) in uses {
        let line = &src[line_range(at)];
        out.push(finding(
            rel,
            line_of(at),
            "rust",
            line,
            if markable { line } else { "" },
        ));
    }
}

/// A mark is safe only on one physical command line. Scan quotes and
/// escapes solely to distinguish literal punctuation from separators.
fn single_mark_command(code: &str, rust: bool) -> bool {
    let code = code.trim();
    if code.is_empty() || code.ends_with('\\') {
        return false;
    }
    // A final statement terminator in a source line does not start
    // another statement. The same character inside the line is unsafe.
    let code = if rust {
        code.strip_suffix(';').unwrap_or(code)
    } else {
        code
    };
    if code.contains("$(") || code.contains('\x60') {
        return false;
    }
    let mut quote = None;
    let mut bytes = code.bytes();
    while let Some(b) = bytes.next() {
        if b == b'\\' && quote != Some(b'\'') {
            if bytes.next().is_none() {
                return false;
            }
        } else if let Some(open) = quote {
            if b == open {
                quote = None;
            }
        } else if matches!(b, b'\'' | b'"') {
            quote = Some(b);
        } else if matches!(b, b';' | b'&' | b'|') {
            return false;
        }
    }
    // A nested shell expression can interpret quoted punctuation again.
    let nested = code
        .split(|c: char| c.is_ascii_whitespace() || matches!(c, '"' | '\''))
        .any(|word| word.starts_with('-') && !word.starts_with("--") && word.contains('c'));
    let inline_comment = if rust {
        !code.starts_with("//") && code.contains(" //")
    } else {
        !code.starts_with('#') && code.contains(" #")
    };
    quote.is_none() && !inline_comment && !(nested && code.contains([';', '&', '|']))
}

/// One row of the allow list.
#[derive(Debug)]
struct Row {
    file: String,
    /// How many Python uses (findings) the file holds.
    uses: usize,
    reason: String,
    /// Marks required on each line with one use. An empty list checks only the count.
    marks: Vec<String>,
    line: usize,
}

fn read_allow(path: &Path, label: &str) -> Result<(Vec<Row>, Vec<String>), String> {
    let text =
        fs::read_to_string(path).map_err(|e| format!("cannot read {}: {e}", path.display()))?;
    let mut rows = Vec::new();
    let mut bad = Vec::new();
    for (i, line) in text.lines().enumerate() {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if !(3..=4).contains(&cols.len()) {
            bad.push(format!(
                "{label}:{}: a row is file<TAB>uses<TAB>reason[<TAB>marks], this one has {} columns",
                i + 1,
                cols.len()
            ));
            continue;
        }
        let Some(uses) = cols[1].trim().parse::<usize>().ok().filter(|&n| n > 0) else {
            bad.push(format!(
                "{label}:{}: uses is the number of Python uses in {}, a whole number above 0, not '{}'",
                i + 1,
                cols[0].trim(),
                cols[1].trim()
            ));
            continue;
        };
        rows.push(Row {
            file: cols[0].trim().to_owned(),
            uses,
            reason: cols[2].trim().to_owned(),
            marks: cols
                .get(3)
                .map(|m| m.split('|').map(|s| s.trim().to_owned()).collect())
                .unwrap_or_default(),
            line: i + 1,
        });
    }
    Ok((rows, bad))
}

/// A path from `git ls-files -z`, which must be UTF-8: a path the gate
/// cannot name exactly is an error, never a replaced byte.
fn git_path(p: &[u8]) -> Result<String, String> {
    String::from_utf8(p.to_vec()).map_err(|_| {
        format!(
            "git lists a path that is not UTF-8 ({}): rename it",
            String::from_utf8_lossy(p)
        )
    })
}

/// The files to scan: tracked, plus new files that are not ignored.
fn repo_files(root: &Path) -> Result<Vec<String>, String> {
    let out = Command::new("git")
        .arg("-C")
        .arg(root)
        .args([
            "ls-files",
            "-z",
            "--cached",
            "--others",
            "--exclude-standard",
        ])
        .output()
        .map_err(|e| format!("cannot run git ls-files in {}: {e}", root.display()))?;
    if !out.status.success() {
        return Err(format!(
            "git ls-files failed in {}: {}",
            root.display(),
            String::from_utf8_lossy(&out.stderr).trim()
        ));
    }
    let mut files: BTreeSet<String> = BTreeSet::new();
    for p in out.stdout.split(|&c| c == 0) {
        if p.is_empty() {
            continue;
        }
        files.insert(git_path(p)?);
    }
    Ok(files.into_iter().collect())
}

/// What a run of the gate found.
pub struct Report {
    pub findings: Vec<Finding>,
    pub failures: Vec<String>,
    pub scanned: usize,
    pub code_files: usize,
    pub rust_files: usize,
    pub rows: usize,
    /// The allow list, as the messages name it.
    pub allow: String,
}

/// Runs the gate on ROOT with the allow list ALLOW.
pub fn check(root: &Path, allow: &Path) -> Result<Report, String> {
    let al = if allow == root.join(ALLOW) {
        ALLOW.to_owned()
    } else {
        allow.display().to_string()
    };
    let files = repo_files(root)?;
    let mut findings = Vec::new();
    let (mut scanned, mut code_files, mut rust_files) = (0, 0, 0);
    for rel in &files {
        let p = root.join(rel);
        // A deleted file still in the index, a submodule: skip. A symlink's
        // target is not read, but a symlink named like a Python file is one.
        let meta = match fs::symlink_metadata(&p) {
            Ok(meta) => meta,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => continue,
            Err(e) => return Err(format!("cannot stat {rel}: {e}")),
        };
        if !meta.is_file() {
            if meta.file_type().is_symlink() {
                findings.extend(python_name(rel));
            }
            continue;
        }
        let bytes = fs::read(&p).map_err(|e| format!("cannot read {rel}: {e}"))?;
        let text = String::from_utf8_lossy(&bytes);
        scanned += 1;
        match lang(rel, &text) {
            Lang::Rust => rust_files += 1,
            Lang::Shell | Lang::Workflow | Lang::Nextflow | Lang::CommandTable | Lang::Script => {
                code_files += 1
            }
            Lang::Other => {}
        }
        findings.extend(scan_text(rel, &text));
    }
    if code_files == 0 || rust_files == 0 {
        return Err(format!(
            "{} holds {code_files} shell, Nextflow, workflow or JavaScript files and {rust_files} Rust files: \
             the gate read nothing it could check",
            root.display()
        ));
    }
    let (rows, mut failures) = read_allow(allow, &al)?;
    // A variable set to "" names no image.
    let pins: BTreeSet<String> = versions_env::read(&root.join("versions.env"))?
        .into_iter()
        .filter(|p| !p.value.trim().is_empty())
        .map(|p| p.name)
        .collect();
    let mut by_file: BTreeMap<&str, Vec<&Finding>> = BTreeMap::new();
    for f in &findings {
        by_file.entry(f.file.as_str()).or_default().push(f);
    }
    let mut named: BTreeMap<String, usize> = BTreeMap::new();
    for r in &rows {
        let at = format!("{al}:{}", r.line);
        if let Some(first) = named.insert(r.file.clone(), r.line) {
            failures.push(format!(
                "{at}: {} is named twice (also line {first})",
                r.file
            ));
            continue;
        }
        if r.reason.is_empty() {
            failures.push(format!("{at}: {} has no reason", r.file));
        }
        if r.file.contains(['*', '?', '[']) || r.file.ends_with('/') {
            failures.push(format!("{at}: {} is a pattern; name one file", r.file));
            continue;
        }
        let p = root.join(&r.file);
        if p.is_dir() {
            failures.push(format!("{at}: {} is a directory; name one file", r.file));
            continue;
        }
        if !p.is_file() {
            failures.push(format!("{at}: {} does not exist", r.file));
            continue;
        }
        for var in image_vars(&r.reason) {
            if !pins.contains(&var) {
                failures.push(format!(
                    "{at}: the reason names {var}, which versions.env does not set"
                ));
            }
        }
        let fs_here = by_file.get(r.file.as_str()).cloned().unwrap_or_default();
        if fs_here.is_empty() {
            failures.push(format!(
                "{at}: {} holds no Python any more: delete the row",
                r.file
            ));
        } else if fs_here.len() != r.uses {
            // A use added to (or gone from) an allowed file is reviewed
            // against the row's reason before the count is changed.
            failures.push(format!(
                "{at}: {} holds {} Python uses, the row says {}: check each use against the reason, then set the count",
                r.file,
                fs_here.len(),
                r.uses
            ));
        }
        if r.marks.iter().any(String::is_empty) {
            failures.push(format!(
                "{at}: {} has an empty mark: marks are texts separated by |",
                r.file
            ));
        } else if !r.marks.is_empty() {
            // A marked line must contain exactly one use. The text from any
            // other line is irrelevant, even in a continued command.
            let mut by_line = BTreeMap::<usize, Vec<&Finding>>::new();
            for f in &fs_here {
                by_line.entry(f.line).or_default().push(f);
            }
            for line in by_line.values() {
                let f = line[0];
                if line.len() > 1 {
                    failures.push(format!(
                        "{at}: {}:{} has {} Python uses on one line. Split them before using a mark: {}",
                        f.file, f.line, line.len(), f.text
                    ));
                } else if !single_mark_command(&f.code, f.kind == "rust") {
                    failures.push(format!(
                        "{at}: {}:{} cannot carry a mark across command separators, a continuation, or ambiguous syntax. Split it onto separate lines: {}",
                        f.file, f.line, f.text
                    ));
                } else if !r.marks.iter().any(|m| f.code.contains(m.as_str())) {
                    failures.push(format!(
                        "{at}: {}:{} holds none of the row's marks ({}): {}",
                        f.file,
                        f.line,
                        r.marks.join("|"),
                        f.text
                    ));
                }
            }
        }
        if fs_here
            .iter()
            .any(|f| f.kind == "file" || f.kind == "shebang")
        {
            failures.push(format!(
                "{at}: {} is a Python file, which is owned code: it cannot be allowed",
                r.file
            ));
        }
    }
    for f in &findings {
        if !named.contains_key(&f.file) {
            failures.push(format!(
                "{}:{}: {}: {} (not in {al})",
                f.file, f.line, f.kind, f.text
            ));
        }
    }
    Ok(Report {
        findings,
        failures,
        scanned,
        code_files,
        rust_files,
        rows: rows.len(),
        allow: al,
    })
}

/// The `*_IMAGE` variable names a reason mentions.
fn image_vars(reason: &str) -> Vec<String> {
    reason
        .split(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
        .filter(|w| {
            w.ends_with("_IMAGE")
                && w.len() > "_IMAGE".len()
                && w.bytes()
                    .all(|b| b.is_ascii_uppercase() || b.is_ascii_digit() || b == b'_')
        })
        .map(str::to_owned)
        .collect()
}

/// `og dev Python-gate ARGS`.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let mut root = PathBuf::from(".");
    let mut allow: Option<PathBuf> = None;
    let mut list = false;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--root" | "--allow" => {
                let Some(v) = it.next() else {
                    let _ = write!(err, "{USAGE}");
                    let _ = writeln!(err, "og dev python-gate: error: {a} needs a value");
                    return 2;
                };
                if a == "--root" {
                    root = PathBuf::from(v);
                } else {
                    allow = Some(PathBuf::from(v));
                }
            }
            "--list" => list = true,
            "-h" | "--help" => {
                let _ = write!(out, "{USAGE}");
                return 0;
            }
            _ => {
                let _ = write!(err, "{USAGE}");
                let _ = writeln!(err, "og dev python-gate: error: unexpected argument '{a}'");
                return 2;
            }
        }
    }
    let allow = allow.unwrap_or_else(|| root.join(ALLOW));
    let r = match check(&root, &allow) {
        Ok(r) => r,
        Err(e) => {
            let _ = writeln!(err, "og dev python-gate: {e}");
            return 2;
        }
    };
    if list {
        for f in &r.findings {
            let _ = writeln!(out, "{}\t{}\t{}\t{}", f.file, f.line, f.kind, f.text);
        }
    }
    for f in &r.failures {
        let _ = writeln!(out, "FAIL {f}");
    }
    let files: BTreeSet<&str> = r.findings.iter().map(|f| f.file.as_str()).collect();
    if r.failures.is_empty() {
        let _ = writeln!(
            out,
            "OK: {} files read ({} shell, Nextflow, workflow or JavaScript, {} Rust); {} Python uses in {} files, \
             each third-party and named in {} ({} rows)",
            r.scanned,
            r.code_files,
            r.rust_files,
            r.findings.len(),
            files.len(),
            r.allow,
            r.rows
        );
        0
    } else {
        let _ = writeln!(
            out,
            "{} problems: owned Python, or a row of {} that is wrong",
            r.failures.len(),
            r.allow
        );
        1
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kinds(rel: &str, text: &str) -> Vec<(usize, &'static str)> {
        scan_text(rel, text)
            .into_iter()
            .map(|f| (f.line, f.kind))
            .collect()
    }

    #[test]
    fn python_files_and_shebangs() {
        assert_eq!(k("bin/x.py", "print(1)\n"), [(0, "file")]);
        assert_eq!(k("tests/y.pyi", ""), [(0, "file")]);
        assert_eq!(
            k("bin/tool", "#!/usr/bin/env @p3\nprint(1)\n"),
            [(1, "shebang")]
        );
        assert_eq!(k("bin/tool", "#!/usr/bin/@p3.12 -u\n"), [(1, "shebang")]);
        assert_eq!(
            k("bin/tool", "#!/usr/bin/env -S @p3 -I\n"),
            [(1, "shebang")]
        );
        assert_eq!(
            k("bin/tool", "#!/usr/bin/env @PTHONPATH=x @p\n"),
            [(1, "shebang")]
        );
        // The word counts anywhere in shell code, not only first on a line:
        // that is how `docker run IMG the interpreter x` is caught.
        assert_eq!(k("bin/tool", "#!/bin/sh\necho @p3\n"), [(2, "call")]);
        assert!(k("bin/og", "#!/bin/sh\nexec og \"$@\"\n").is_empty());
        // A Nextflow script block that is a Python script.
        let nf = "process P {\n    script:\n    \"\"\"\n    #!/usr/bin/env @p3\n    print(1)\n    \"\"\"\n}\n";
        assert_eq!(k("modules/local/p/main.nf", nf), [(4, "shebang")]);
    }

    #[test]
    fn shell_calls_and_comments_both_count() {
        let sh = "#!/usr/bin/env bash\n\
                  # No @p3 is needed.\n\
                  echo hi  # @p3 here is a comment\n\
                  @p3 -c 'print(1)'\n\
                  out=$(@p3 - <<'EOF'\nprint(2)\nEOF\n)\n\
                  @PTHONPATH=\"$1\" @p3 -m cyrius\n\
                  docker run --rm \"$IMG\" /usr/bin/@p3 x\n\
                  stamp=\"@p=${@PTHON_IMAGE}\"\n\
                  image=@p:3.15\n\
                  ls /usr/local/lib/@p3.12/site-packages\n\
                  echo \"${#arr[@]}\" | @p\n";
        assert_eq!(
            k("scripts/x.sh", sh),
            [
                (2, "call"),
                (3, "call"),
                (4, "call"),
                (5, "call"),
                (9, "call"),
                (10, "call"),
                (14, "call")
            ]
        );
    }

    #[test]
    fn heredocs_with_a_python_delimiter() {
        assert_eq!(
            k("s.sh", "cat > x <<'@P'\nprint(1)\n@P\n"),
            [(1, "heredoc")]
        );
        assert_eq!(k("s.sh", "run <<-EOF_@PTHON\n"), [(1, "heredoc")]);
        assert!(k("s.sh", "cat <<'EOF'\nhello\nEOF\n").is_empty());
        assert!(k("s.sh", "cat <<CO@P\nx\nCO@P\n").is_empty());
    }

    #[test]
    fn nextflow_comments_count() {
        let nf = "/*\n  CNV@PTOR (@p3 successor)\n*/\nprocess P {\n    // @p3 in a comment\n    \
                  container '@p:3.15'\n    script:\n    \"\"\"\n    # @p3 in a shell comment\n    \
                  @p3 /pharmcat/pre \\\\\n    \"\"\"\n}\n";
        assert_eq!(
            k("modules/local/p/main.nf", nf),
            [(2, "call"), (5, "call"), (9, "call"), (10, "call")]
        );
    }

    #[test]
    fn workflows_and_command_tables() {
        let yml = "jobs:\n  a:\n    steps:\n      - uses: actions/setup-@p@abc # v7\n        with:\n          \
                   @p-version: '3.15'\n      # @p -m x in a comment\n      - run: @p -m zensical build\n";
        assert_eq!(
            k(".github/workflows/docs.yml", yml),
            [(4, "call"), (7, "call"), (8, "call")]
        );
        // A YAML file outside .github is data.
        assert!(k("zensical.yml", "run: @p -m x\n").is_empty());
        let tsv = "# Rows, tab separated:\n#var\topts\tneeds\tcommand\texpect\n# @p3 in a comment\nX_IMAGE\t-\t-\t@p -c 'import x'\tok\n";
        assert_eq!(
            k("tests/smoke/commands.tsv", tsv),
            [(3, "call"), (4, "call")]
        );
        // A TSV without a command column is data.
        assert!(k("scripts/ci/renovate-pins.tsv", "#dep\tfile\n@p\tdocs.yml\n").is_empty());
    }

    #[test]
    fn markdown_and_text_are_prose() {
        assert!(k("docs/x.md", "Run `@p3 -c 'x'` first.\n").is_empty());
        assert!(k("notes.txt", "@p3 x.py\n").is_empty());
    }

    #[test]
    fn rust_commands_and_the_oracle_variable() {
        let var = oracle_var();
        let rs = format!(
            "// Command::new(\"@p3\") in a comment\n\
             /* {var} in a block */\n\
             fn a() {{ let _ = std::process::Command::new(\"@p3\"); }}\n\
             fn b() {{ let _ = Command::new( \"/usr/bin/@p3.12\" ); }}\n\
             fn c() {{ let _ = std::env::var(\"{var}\"); }}\n\
             fn d() {{ let _ = Command::new(\"og\"); let s = \"Command::new(\\\"@p3\\\")\"; }}\n\
             fn e<'a>(x: &'a str) -> char {{ let _ = x; 'p' }}\n\
             fn f() {{ let _ = \"{var}S\"; let _ = r#\"Command::new(\"@p3\")\"#; }}\n"
        );
        // A string that holds a Python word counts too (lines 6 and 8),
        // even when it is Rust source in a string.
        assert_eq!(
            k("rust/crates/x/src/a.rs", &rs),
            [
                (1, "rust"),
                (2, "rust"),
                (3, "rust"),
                (4, "rust"),
                (5, "rust"),
                (6, "rust"),
                (8, "rust")
            ]
        );
    }

    #[test]
    fn image_vars_in_a_reason() {
        assert_eq!(
            image_vars("PHARMCAT_IMAGE: its preprocessor"),
            ["PHARMCAT_IMAGE"]
        );
        assert!(image_vars("the docs builder, no _IMAGE").is_empty());
    }

    #[test]
    fn shell_shebangs_comments_heredocs_and_redirections() {
        // A shell #! line makes a shell script, whatever the suffix.
        assert_eq!(k("bin/report.local", "#!/bin/sh\n@p3 x\n"), [(2, "call")]);
        // `#` after `;`, `&` or `|` starts a comment.
        assert_eq!(k("s.sh", ":;# @p3 is not needed\n"), [(1, "call")]);
        assert_eq!(k("s.sh", "true &# @p3 later\n"), [(1, "call")]);
        assert!(k("s.sh", "echo \"${#arr[@]}\"\n").is_empty());
        // A <<PY inside quotes is text; a quoted delimiter after a real
        // operator is a heredoc, also in a Groovy """ line.
        assert!(k("s.sh", "printf '%s\\n' 'expected <<@P'\n").is_empty());
        assert!(k("s.sh", "echo \"a <<@PTHON b\"\n").is_empty());
        assert_eq!(k("s.sh", "cat <<\"@P\"\n"), [(1, "heredoc")]);
        assert_eq!(k("m.nf", "    \"\"\"cat > x <<'@P'\n"), [(1, "heredoc")]);
        assert!(k("s.sh", "cat <<<@P\n").is_empty());
        // A redirection right after the program; a path part stays out.
        assert_eq!(k("s.sh", "@p3</dev/null\n"), [(1, "call")]);
        assert_eq!(k("s.sh", "x=$(@p3>/dev/null)\n"), [(1, "call")]);
        assert!(k("s.sh", "ls lib/@p3.12/x\n").is_empty());
    }

    #[test]
    fn nextflow_comments_in_source_order() {
        // `// … /*` is a line comment: it opens no block, so the call
        // below is still read.
        let nf = "// Example: /*\nprocess P {\n    script:\n    \"\"\"\n    @p3 x\n    \"\"\"\n}\n";
        assert_eq!(k("m.nf", nf), [(5, "call")]);
        // Both mentions count, including the one in the block comment.
        let nf = "/*\n#!/usr/bin/env @p3\n*/\nprocess P {\n    script:\n    \"\"\"\n    #!/usr/bin/env @p3\n    \"\"\"\n}\n";
        assert_eq!(k("m.nf", nf), [(2, "shebang"), (7, "shebang")]);
        // A block that closes and a call after it on the same line.
        assert_eq!(k("m.nf", "/* x */ @p3 y\n"), [(1, "call")]);
        assert_eq!(k("m.nf", "x = 1 /* @p3 */\n"), [(1, "call")]);
    }

    #[test]
    fn command_fields_and_workflow_labels() {
        let tsv = "#var\topts\tneeds\tcommand\texpect\n\
                   X_IMAGE\t-\t-\tprintf ok\trequires @p3 on the old runner\n\
                   Y_IMAGE\t-\t-\t@p3 -V\tPython 3\n";
        assert_eq!(k("tests/smoke/commands.tsv", tsv), [(3, "call")]);
        let yml = "name: @p3 checks\non: push\njobs:\n  a:\n    steps:\n      - name: No @p3 is needed\n        run: echo ok\n      - name: x\n        description: @p3 only in a label\n        run: @p3 -V\n";
        assert_eq!(
            k(".github/workflows/x.yml", yml),
            [(1, "call"), (6, "call"), (9, "call"), (10, "call")]
        );
    }

    #[test]
    fn rust_raw_strings_and_comments_before_the_program() {
        let rs = "fn a() { let _ = Command::new(r\"@p3\"); }\n\
                  fn b() { let _ = Command::new(/* the program */ \"@p3\"); }\n\
                  fn c() { let _ = Command::new(r#\"/usr/bin/@p3\"#); }\n\
                  fn d() { let _ = Command::new(// next line\n\"@p3\"); }\n\
                  fn e() { let _ = Command::new(r\"og\"); }\n";
        assert_eq!(
            k("x.rs", rs),
            [(1, "rust"), (2, "rust"), (3, "rust"), (4, "rust")]
        );
    }

    #[test]
    fn a_path_that_is_not_utf8_is_an_error() {
        assert_eq!(git_path(b"bin/x.py").as_deref(), Ok("bin/x.py"));
        let e = git_path(b"bin/x\xff.py").unwrap_err();
        assert!(e.contains("not UTF-8"), "{e}");
    }

    /// A git repository in a temporary folder with these files and allow list.
    fn gate_repo(name: &str, files: &[(&str, &str)], allow: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("og-@p-gate-{}-{name}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        let ok = Command::new("git")
            .args(["init", "-q"])
            .current_dir(&d)
            .status()
            .unwrap()
            .success();
        assert!(ok, "git init");
        let base = [
            (
                "versions.env",
                "TOOL_IMAGE=\"t/tool:1\"\nEMPTY_IMAGE=\"\"\n",
            ),
            ("a.rs", "fn main() {}\n"),
            ("b.sh", "echo ok\n"),
        ];
        for (rel, text) in base.iter().chain(files) {
            let p = d.join(rel);
            fs::create_dir_all(p.parent().unwrap()).unwrap();
            fs::write(p, t(text)).unwrap();
        }
        fs::write(d.join("allow.tsv"), allow).unwrap();
        d
    }

    fn gate(name: &str, files: &[(&str, &str)], allow: &str) -> Vec<String> {
        let d = gate_repo(name, files, allow);
        #[cfg(unix)]
        if name == "symlink" {
            std::os::unix::fs::symlink("tool", d.join("bin/tool.py")).unwrap();
        }
        let r = check(&d, &d.join("allow.tsv")).unwrap();
        let _ = fs::remove_dir_all(&d);
        r.failures
    }

    #[test]
    fn metadata_errors_name_the_indexed_path_and_deleted_files_are_skipped() {
        let d = gate_repo("metadata", &[("nested/tool.sh", "echo ok\n")], "");
        let rel = "nested/tool.sh";
        assert!(
            Command::new("git")
                .args(["add", "--", rel])
                .current_dir(&d)
                .status()
                .unwrap()
                .success()
        );
        fs::remove_file(d.join(rel)).unwrap();
        let deleted = check(&d, &d.join("allow.tsv"));

        // The index still lists the same path, but its parent is now a
        // file. Looking up the path fails with NotADirectory even as root.
        fs::remove_dir(d.join("nested")).unwrap();
        fs::write(d.join("nested"), "").unwrap();
        let bad = check(&d, &d.join("allow.tsv"));
        fs::remove_dir_all(&d).unwrap();

        let deleted = deleted.unwrap();
        assert!(deleted.failures.is_empty());
        assert_eq!(deleted.code_files, 1);
        match bad {
            Err(e) => assert!(e.starts_with("cannot stat nested/tool.sh: "), "{e}"),
            Ok(_) => panic!("the gate silently skipped {rel}"),
        }
    }

    #[test]
    fn allow_rows_count_uses_and_name_set_images() {
        let one = [("s.sh", "docker run x @p3 a\n")];
        let two = [("s.sh", "docker run x @p3 a\n@p3 -c 'print(1)'\n")];
        let row = "s.sh\t1\tTOOL_IMAGE: the tool's own Python\n";
        assert_eq!(gate("ok", &one, row), Vec::<String>::new());
        // A new use in an allowed file fails until the count changes.
        let f = gate("added", &two, row);
        assert!(
            f.len() == 1 && f[0].contains("s.sh holds 2 Python uses, the row says 1"),
            "{f:?}"
        );
        assert!(gate("counted", &two, "s.sh\t2\tTOOL_IMAGE: x\n").is_empty());
        // The old two-column row, a count that is not a number.
        let f = gate("cols", &one, "s.sh\tTOOL_IMAGE: x\n");
        assert!(
            f.iter().any(|f| f.contains("file<TAB>uses<TAB>reason")),
            "{f:?}"
        );
        let f = gate("nan", &one, "s.sh\tsome\tTOOL_IMAGE: x\n");
        assert!(f.iter().any(|f| f.contains("not 'some'")), "{f:?}");
        // An image variable set to "" is not set.
        let f = gate("empty", &one, "s.sh\t1\tEMPTY_IMAGE: x\n");
        assert!(
            f.iter()
                .any(|f| f.contains("names EMPTY_IMAGE, which versions.env does not set")),
            "{f:?}"
        );
        // A finding names the allow list the gate read.
        let f = gate("other", &one, "");
        assert!(
            f.len() == 1 && f[0].ends_with("allow.tsv)") && !f[0].contains(ALLOW),
            "{f:?}"
        );
    }

    /// Test text with `@p` for the word Python, `@P` for PY, `@i` for the package installer,
    /// `@u` for the package runner, `@y` for PyPy and `@V` for the Python image's variable,
    /// so no string in this file holds one of them and the gate scans this
    /// file like any other Rust file.
    fn t(s: &str) -> String {
        s.replace("@p", concat!("pyt", "hon"))
            .replace("@P", concat!("P", "Y"))
            .replace("@i", concat!("pi", "p"))
            .replace("@u", concat!("u", "v"))
            .replace("@y", concat!("py", "py"))
            .replace("@V", concat!("PYT", "HON_IMAGE"))
    }

    fn k(rel: &str, text: &str) -> Vec<(usize, &'static str)> {
        kinds(rel, &t(text))
    }

    #[test]
    fn a_python_picked_into_a_variable() {
        assert_eq!(k("s.sh", "PY=@p3; $PY -c \"print(1)\"\n"), [(1, "call")]);
        assert_eq!(
            k("s.sh", "PY=${PYTHON:-@p3}; \"$PY\" -c 1\n"),
            [(1, "call")]
        );
        assert_eq!(k("s.sh", "PY=${PYTHON-@p3}\n"), [(1, "call")]);
        assert_eq!(k("s.sh", ": \"${PY:=@p3}\"\n"), [(1, "call")]);
        assert_eq!(k("s.sh", ": \"${PY=@p3.12}\"\n"), [(1, "call")]);
        assert_eq!(k("s.sh", "exec env PY=@p \"$@\"\n"), [(1, "call")]);
        // Not a word start: an image, a stamp, a dash inside a word.
        assert!(k("s.sh", "image=@p:3.15\n").is_empty());
        assert!(k("s.sh", "stamp=\"@p=${PYTHON_IMAGE}\"\n").is_empty());
        assert!(k("s.sh", "x=a-@p3\n--with-@p=3\n").is_empty());
    }

    #[test]
    fn brackets_escapes_and_braces_that_are_not_calls() {
        // An awk character class, a Python shebang printed into a stub file,
        // an escaped dot in a path pattern, a variable and a placeholder.
        assert!(k("s.sh", "awk '/-O[uv]/ { next }'\n").is_empty());
        assert!(k("s.sh", "printf '#!/usr/bin/env @p\\n' > \"$d/x\"\n").is_empty());
        assert!(k("s.sh", "MNT=/usr/lib/@p3\\\\.12/x\n").is_empty());
        assert!(k("s.sh", "echo \"${@p}\"\n").is_empty());
        assert!(k("x.rs", "fn a() { println!(\"Python={@p}\"); }\n").is_empty());
        // An escaped quote ends the word.
        assert_eq!(
            k("x.rs", "const C: &str = \"sh -c \\\"@p3\\\"\";\n"),
            [(1, "rust")]
        );
    }

    #[test]
    fn python_run_from_a_rust_string() {
        let rs = t(
            r##"fn a() { Command::new("sh").args(["-c", "@p3 -c 'print(1)'"]); }
fn b() { Command::new("env").arg("@p3"); }
const PY: &str = "@p3";
fn c() { let _ = "#!/usr/bin/env @p3\nprint(1)"; }
fn d() { let _ = r#"cat > x <<'@P'"#; }
fn e() { let _ = "sh -c \"@i install x\""; }
fn f() { let _ = ["lib/@p3.12/x", "@p:3.15", "--@p-free", "PYTHON_IMAGE"]; }
"##,
        );
        assert_eq!(
            kinds("rust/crates/x/src/a.rs", &rs),
            [
                (1, "rust"),
                (2, "rust"),
                (3, "rust"),
                (4, "rust"),
                (5, "rust"),
                (6, "rust")
            ]
        );
    }

    #[test]
    fn package_runners_and_setup_python() {
        let sh = "@i install x\n@i3 install -r r.txt\n@ix run black\n@u run t.py\n\
                  @ux ruff\n/opt/v/bin/@i3.12 install y\necho @i.\n@iline\n@uvar=1\n";
        assert_eq!(
            k("s.sh", sh),
            [
                (1, "call"),
                (2, "call"),
                (3, "call"),
                (4, "call"),
                (5, "call"),
                (6, "call")
            ]
        );
        let yml = "jobs:\n  a:\n    steps:\n      - uses: actions/setup-@p@abc # v7\n      \
                   - uses: 'astral-sh/setup-@u@def'\n      - run: echo ok\n      \
                   # - uses: actions/setup-@p@abc\n";
        assert_eq!(
            k(".github/workflows/x.yml", yml),
            [(4, "call"), (5, "call")]
        );
        // Dependabot's config is data: it runs nothing.
        assert!(k(".github/dependabot.yml", "  - package-ecosystem: @i\n").is_empty());
    }

    #[test]
    fn makefiles_notebooks_brackets_and_javascript() {
        assert_eq!(
            k("justfile", "serve:\n    @p3 -m http.server\n"),
            [(2, "call")]
        );
        assert_eq!(
            k("assets/stub/db/megane.mk", "all:\n\t@p3 -c 1\n"),
            [(2, "call")]
        );
        assert_eq!(k("GNUmakefile", "x:\n\t@p3 -V\n"), [(2, "call")]);
        assert_eq!(k("docs/x.ipynb", "{}\n"), [(0, "file")]);
        assert_eq!(
            k(
                ".github/workflows/x.yml",
                "      - run: docker run --entrypoint [@p3,-c] img\n"
            ),
            [(1, "call")]
        );
        let js = "// @p3 in a comment\nexecSync('@p3 -c 1');\n/* @p3\n */ const a = '#x';\n";
        assert_eq!(
            k("tests/demo/gate-property.js", js),
            [(1, "call"), (2, "call"), (3, "call")]
        );
        assert_eq!(
            k("x.ts", "spawn(\"@p3\", [\"-c\", \"1\"]);\n"),
            [(1, "call")]
        );
    }

    #[test]
    fn a_mark_column_pins_what_each_use_runs() {
        let one = [("s.sh", t("docker run x @p3 /tool/pre a\n"))];
        let swapped = [("s.sh", t("@p3 -c 'print(1)'\n"))];
        let g = |name: &str, f: &[(&str, String)], allow: &str| {
            let refs: Vec<(&str, &str)> = f.iter().map(|(a, b)| (*a, b.as_str())).collect();
            gate(name, &refs, allow)
        };
        let row = "s.sh\t1\tTOOL_IMAGE: x\t/tool/pre\n";
        assert_eq!(g("mark-ok", &one, row), Vec::<String>::new());
        // A use swapped for a host one at the same count fails.
        let f = g("mark-swapped", &swapped, row);
        assert!(
            f.len() == 1 && f[0].contains("s.sh:1 holds none of the row's marks (/tool/pre)"),
            "{f:?}"
        );
        // Any one of several marks is enough.
        assert!(
            g(
                "mark-any",
                &one,
                "s.sh\t1\tTOOL_IMAGE: x\t/other|/tool/pre\n"
            )
            .is_empty()
        );
        // No mark column: the count alone, as before.
        assert!(g("mark-none", &swapped, "s.sh\t1\tTOOL_IMAGE: x\n").is_empty());
        // Five columns, or an empty mark, is a bad row.
        let f = g(
            "mark-five",
            &one,
            "s.sh\t1\tTOOL_IMAGE: x\t/tool/pre\textra\n",
        );
        assert!(f.iter().any(|f| f.contains("has 5 columns")), "{f:?}");
        let f = g("mark-empty", &one, "s.sh\t1\tTOOL_IMAGE: x\t/tool/pre||\n");
        assert!(f.iter().any(|f| f.contains("an empty mark")), "{f:?}");
        // A second Python on an allowed line is a second use.
        let more = [("s.sh", t("docker run x @p3 /tool/pre a; @p3 -V\n"))];
        let f = g("mark-more", &more, row);
        assert_eq!(f.len(), 2, "{f:?}");
        assert!(
            f[0].contains("s.sh holds 2 Python uses, the row says 1"),
            "{f:?}"
        );
        assert!(
            f[1].contains("s.sh:1 has 2 Python uses on one line"),
            "{f:?}"
        );
        // A mark in a comment does not count: it must be in the code.
        let commented = [("s.sh", t("@p3 -V # /tool/pre\n"))];
        let f = g("mark-comment", &commented, row);
        assert!(
            f.len() == 1 && f[0].contains("Split it onto separate lines"),
            "{f:?}"
        );
    }

    #[test]
    fn marked_shell_and_rust_lines_must_each_have_one_use() {
        let row = "s.sh\t2\tTOOL_IMAGE: x\t/tool/pre\n";
        let ok = [("s.sh", "@p3 /tool/pre\n@p3 /tool/pre\n")];
        assert!(gate("two-marked", &ok, row).is_empty());
        for (name, text) in [
            ("two-shell", "@p3 /tool/pre; @p3 -V\n"),
            ("two-quoted", "sh -c '@p3 /tool/pre; @p3 -V'\n"),
        ] {
            let f = gate(name, &[("s.sh", text)], row);
            assert_eq!(f.len(), 1, "{f:?}");
            assert!(
                f[0].contains("s.sh:1 has 2 Python uses on one line"),
                "{f:?}"
            );
        }
        let f = gate(
            "two-rust",
            &[(
                "x.rs",
                "fn f() { let _ = \"@p3 /tool/pre\"; let _ = \"@p3 -V\"; }\n",
            )],
            "x.rs\t2\tTOOL_IMAGE: x\t/tool/pre\n",
        );
        assert_eq!(f.len(), 1, "{f:?}");
        assert!(
            f[0].contains("x.rs:1 has 2 Python uses on one line"),
            "{f:?}"
        );
    }

    #[test]
    fn a_heredoc_inside_a_substitution_keeps_the_outer_quotes() {
        let sh = "printf '%s\\n' \"$(\ncat <<'EOF'\n\"\nEOF\n)\" \" # $(@p3 -V)\"\n";
        assert_eq!(k("s.sh", sh), [(5, "call")]);
    }

    #[test]
    fn a_clobber_redirect_keeps_the_image_operand_in_its_command() {
        let sh = "docker run -i >|result @p:3 <<'EOF'\npass\nEOF\n";
        assert_eq!(k("s.sh", sh), [(1, "call")]);
    }

    #[test]
    fn clustered_command_options_keep_each_mark_with_its_command() {
        let f = gate(
            "clustered",
            &[("s.sh", "bash -lc '@p3 /tool/pre; @p3 -V'\n")],
            "s.sh\t2\tTOOL_IMAGE: x\t/tool/pre\n",
        );
        assert_eq!(f.len(), 1, "{f:?}");
        assert!(
            f[0].contains("s.sh:1 has 2 Python uses on one line"),
            "{f:?}"
        );
    }

    #[test]
    fn a_default_image_run_cannot_borrow_a_process_substitutions_mark() {
        let f = gate(
            "redirect-mark",
            &[("s.sh", "docker run -i @p:3 < <(@p3 /tool/pre)\n")],
            "s.sh\t2\tTOOL_IMAGE: x\t/tool/pre\n",
        );
        assert_eq!(f.len(), 1, "{f:?}");
        assert!(
            f[0].contains("s.sh:1 has 2 Python uses on one line"),
            "{f:?}"
        );
    }

    #[test]
    fn rust_command_chains_keep_marks_on_their_own_calls() {
        let row = "x.rs\t2\tTOOL_IMAGE: x\t/tool/pre\n";
        let cases = [
            (
                "same-line",
                r#"Command::new("@p3").arg("/tool/pre").status().is_ok() && Command::new("@p3").status().is_ok()"#,
                1,
            ),
            (
                "nearby-line",
                "Command::new(\n\"@p3\").arg(\"/tool/pre\").status().is_ok() && Command::new(\n\"@p3\").status().is_ok()",
                2,
            ),
        ];
        let [inline, nearby] = cases.map(|(name, text, _)| gate(name, &[("x.rs", text)], row));
        assert!(
            inline.len() == 1 && inline[0].contains("x.rs:1 has 2 Python uses on one line"),
            "{inline:?}"
        );
        assert_eq!(nearby.len(), 2, "{nearby:?}");
        for (i, failure) in nearby.iter().enumerate() {
            assert!(
                failure.contains(&format!("x.rs:{} cannot carry a mark", i + 1)),
                "{nearby:?}"
            );
        }
    }

    #[test]
    fn a_mark_cannot_come_from_a_second_command() {
        let corpus = include_str!("../../../../tests/rust/vectors/python-gate-review3.json");
        let pycompat::json::Value::Object(data) = pycompat::json::loads(corpus).unwrap() else {
            panic!("expected an oracle object");
        };
        let pycompat::json::Value::Str(source) = &data["mark_borrow"] else {
            panic!("expected the one-use mark probe");
        };
        let f = gate(
            "mark-other-command",
            &[("use.sh", source)],
            "use.sh\t1\tTOOL_IMAGE: x\t/tool/pre\n",
        );
        assert_eq!(f.len(), 1, "{f:?}");
        assert!(f[0].contains("Split it onto separate lines"), "{f:?}");
    }

    #[test]
    fn ambiguous_marked_commands_must_be_split() {
        let row = "s.sh\t1\tTOOL_IMAGE: x\t/tool/pre\n";
        for (name, source) in [
            ("and", "@p3 -V && printf %s /tool/pre\n"),
            ("or", "@p3 -V || printf %s /tool/pre\n"),
            ("pipe", "@p3 -V | grep /tool/pre\n"),
            ("background", "@p3 -V & printf %s /tool/pre\n"),
            ("leading-continuation", "printf %s \\\n@p3 /tool/pre\n"),
            ("trailing-continuation", "@p3 /tool/pre \\\n    -V\n"),
            ("substitution", "@p3 -V \"$(printf %s /tool/pre)\"\n"),
            ("nested-shell", "sh -lc '@p3 -V; printf %s /tool/pre'\n"),
        ] {
            let failures = gate(name, &[("s.sh", source)], row);
            assert_eq!(failures.len(), 1, "{name}: {failures:?}");
            assert!(
                failures[0].contains("Split it onto separate lines"),
                "{name}: {failures:?}"
            );
        }
        assert!(gate("literal", &[("s.sh", "@p3 /tool/pre 'x;y|z&w'\n")], row).is_empty());
    }

    #[test]
    fn a_mark_never_allows_an_ansi_c_wrapper_with_two_uses() {
        let f = gate(
            "ansi-c-mark",
            &[("s.sh", "bash -c $'@p3 /tool/pre; @p3 -V'\n")],
            "s.sh\t2\tTOOL_IMAGE: x\t/tool/pre\n",
        );
        assert_eq!(f.len(), 1, "{f:?}");
        assert!(
            f[0].contains("s.sh:1 has 2 Python uses on one line"),
            "{f:?}"
        );
    }

    #[test]
    fn a_mark_never_allows_a_rust_argument_with_two_uses() {
        let f = gate(
            "nested-rust-mark",
            &[(
                "x.rs",
                r#"Command::new("@p3").arg({ let _ = Command::new("@p3").arg("/tool/pre").status(); "-V" }).status()"#,
            )],
            "x.rs\t2\tTOOL_IMAGE: x\t/tool/pre\n",
        );
        assert_eq!(f.len(), 1, "{f:?}");
        assert!(
            f[0].contains("x.rs:1 has 2 Python uses on one line"),
            "{f:?}"
        );
    }

    #[test]
    fn marked_uses_must_be_split_even_if_both_carry_the_mark() {
        let row = "s.sh\t2\tTOOL_IMAGE: x\t/tool/pre\n";
        let line = "docker run -i @p:3 < /tool/pre; docker run -i @p:3 < /tool/pre\n";
        let f = gate("two-images-inline", &[("s.sh", line)], row);
        assert_eq!(f.len(), 1, "{f:?}");
        assert!(
            f[0].contains("s.sh:1 has 2 Python uses on one line"),
            "{f:?}"
        );
        let split = "docker run -i @p:3 < /tool/pre\ndocker run -i @p:3 < /tool/pre\n";
        assert!(gate("two-images-split", &[("s.sh", split)], row).is_empty());
    }

    #[test]
    fn the_mark_must_be_on_the_physical_line_with_the_use() {
        let f = gate(
            "next-line-mark",
            &[(
                "x.rs",
                "Command::new(\"@p3\").arg(\"/tool/pre\").status();\nCommand::new(\"@p3\")\n    .arg(\"/tool/pre\").status();\n",
            )],
            "x.rs\t2\tTOOL_IMAGE: x\t/tool/pre\n",
        );
        assert_eq!(f.len(), 1, "{f:?}");
        assert!(
            f[0].contains("x.rs:2 holds none of the row's marks"),
            "{f:?}"
        );
    }

    #[test]
    fn each_program_word_on_a_line_is_a_use() {
        assert_eq!(
            k("s.sh", "@p3 a; @p3 b | @i install c\n"),
            [(1, "call"), (1, "call"), (1, "call")]
        );
        let rs = t("fn a() { let _ = [\"@p3 a\", \"sh -c '@p3 b; @ux c'\"]; }\n");
        assert_eq!(kinds("x.rs", &rs), [(1, "rust"), (1, "rust"), (1, "rust")]);
        // Command::new("the interpreter") is one use, not one for the call and one
        // for its string.
        assert_eq!(
            k("x.rs", "fn a() { Command::new(\"@p3\"); }\n"),
            [(1, "rust")]
        );
        // A Python heredoc line counts its own program words too: a second
        // command beside the heredoc is a second use.
        assert_eq!(
            k("s.sh", "docker run tool @p3 /tool/pre a; @p3 -V <<@P\n@P\n"),
            [(1, "heredoc"), (1, "heredoc")]
        );
        assert_eq!(k("s.sh", "@p3 - <<@P\n@P\n"), [(1, "heredoc")]);
        assert_eq!(k("s.sh", "cat <<@P\n@P\n"), [(1, "heredoc")]);
        let rs = t("fn a() { let _ = \"@p3 x; @p3 - <<@P\"; }\n");
        assert_eq!(kinds("x.rs", &rs), [(1, "rust"), (1, "rust")]);
    }

    #[test]
    fn a_quote_that_spans_lines_hides_no_command() {
        // The # on line 2 is inside the quote opened on line 1; the interpreter
        // runs after the quote closes.
        let sh = "printf '%s\\n' 'first\n# second'; @p3 -V\n";
        assert_eq!(k("s.sh", sh), [(2, "call")]);
        // An interpreter token in a trailing comment still counts.
        assert_eq!(k("s.sh", "echo 'a\nb' # @p3 later\n"), [(2, "call")]);
    }

    #[test]
    fn an_uncertain_heredoc_does_not_hide_later_commands() {
        for quote in ["'", "\""] {
            let sh = format!("printf '%s\\n' {quote}first\n<<@P\nlast{quote}\n@p3 -V\n");
            assert_eq!(k("s.sh", &sh), [(2, "heredoc"), (4, "call")], "{sh}");
        }
        let sh = "printf '%s\\n' 'first\n<<@P'; cat <<'EOF'\nIt's ready.\nEOF\n@p3 -V\n";
        assert_eq!(k("s.sh", sh), [(2, "heredoc"), (2, "heredoc"), (5, "call")]);
    }

    #[test]
    fn a_heredoc_body_opens_no_shell_quote() {
        // The apostrophe in the body is data; the interpreter after the body runs.
        let sh = "cat <<'EOF'\nIt's ready.\nEOF\nprintf '%s' 'a # b'; @p3 -V\n";
        assert_eq!(k("s.sh", sh), [(4, "call")]);
        // <<- lets the closing line start with tabs; a substitution in the
        // body still runs.
        let sh = "cat <<-EOF\n\tdon't\n\tv=$(@p3 -V)\n\tEOF\necho 'a # b'; @p3 -V\n";
        assert_eq!(k("s.sh", sh), [(3, "call"), (5, "call")]);
        // Two heredocs on one line are read in order.
        let sh = "cat <<A <<\"B\"\nit's\nA\nit's\nB\necho 'x # y'; @p3 -V\n";
        assert_eq!(k("s.sh", sh), [(6, "call")]);
    }

    #[test]
    fn a_javascript_line_comment_right_after_a_token() {
        let js = "const label = \"ok\";// Example: /*\nspawn(\"@p3\", [\"-V\"]);\n";
        assert_eq!(k("a.js", js), [(2, "call")]);
        // After a colon too: `key:// note` is a comment in an object literal.
        let js = "const c = { key:// Example: /*\n  spawn(\"@p3\", [\"-V\"]) };\n";
        assert_eq!(k("a.js", js), [(2, "call")]);
        // A // inside a template literal is text.
        assert_eq!(
            k("a.js", "const u = `http://x`; spawn(\"@p3\");\n"),
            [(1, "call")]
        );
        // A template literal may span lines.
        let js = "const t = `first\nhttp://x`; spawn(\"@p3\", [\"-V\"]);\n";
        assert_eq!(k("a.js", js), [(2, "call")]);
    }

    #[test]
    fn a_glob_in_a_nextflow_shell_body_opens_no_comment() {
        let nf =
            "process P {\n    script:\n    \"\"\"\n    rm -f cache/*\n    @p3 -V\n    \"\"\"\n}\n";
        assert_eq!(k("m.nf", nf), [(5, "call")]);
        // A mention inside a Groovy block comment counts too.
        let nf = "/* cache/\n@p3 -V\n*/\nprocess P {\n    script:\n    '''\n    ls a//b\n    @p3 x\n    '''\n}\n";
        assert_eq!(k("m.nf", nf), [(2, "call"), (8, "call")]);
    }

    #[test]
    fn setup_python_in_a_flow_mapping() {
        let yml = "jobs:\n  a:\n    steps:\n      - {uses: actions/setup-@p@v7}\n      \
                   - {name: x, uses: 'astral-sh/setup-@u@v1'}\n      - {name: setup-@p, run: echo}\n";
        assert_eq!(
            k(".github/workflows/x.yml", yml),
            [(4, "call"), (5, "call")]
        );
        // A step printed into a file by a control runs nothing.
        let yml = "        run: |\n          printf '      - uses: actions/setup-@p@v7\\n' >> f.yml\n          check '- uses: actions/setup-@p@v7'\n";
        assert!(k(".github/workflows/x.yml", yml).is_empty());
    }

    #[test]
    fn make_and_just_recipe_prefixes() {
        // Make drops @, - and + before it hands the line to the shell; so
        // does just with @ and -.
        assert_eq!(
            k("Makefile", "x:\n\t@@p3 -V\n\t-@p3 a\n\t+@@i install x\n"),
            [(2, "call"), (3, "call"), (4, "call")]
        );
        assert_eq!(
            k("justfile", "serve:\n    @@p3 -m http.server\n"),
            [(2, "call")]
        );
        // In a shell script, -the interpreter stays an option name.
        assert!(k("s.sh", "\t-@p3 a\n").is_empty());
    }

    #[test]
    fn python_fed_to_the_python_image_on_stdin() {
        // The Python image's default command is the interpreter: with no program
        // after the image, it runs what comes on stdin.
        let sh = ". ./versions.env\ndocker run -i --rm \"$@V\" <<'END'\nimport os\nEND\n";
        assert_eq!(k("s.sh", sh), [(2, "call")]);
        assert_eq!(
            k("s.sh", "docker run -i --rm \"${@V}\" < tool.txt\n"),
            [(1, "call")]
        );
        assert_eq!(
            k("s.sh", "podman run -i @p:3.15 2>/dev/null <x\n"),
            [(1, "call")]
        );
        assert_eq!(
            k(
                "s.sh",
                "out=$(docker container run -i docker.io/library/@p:3@sha256:ab < x)\n"
            ),
            [(1, "call")]
        );
        assert_eq!(k("s.sh", "run_in \"$@V\" < x\n"), [(1, "call")]);
        // A continued command: the image ends one line, the redirection
        // starts the next.
        assert_eq!(
            k("s.sh", "docker run -i \\\n  \"$@V\" \\\n  < x\n"),
            [(3, "call")]
        );
        // A program after the image: the interpreter is counted by its word, bash
        // and sh are no Python, also on the next line of the command.
        assert_eq!(
            k("s.sh", "docker run --rm \"$@V\" @p3 -m cyrius\n"),
            [(1, "call")]
        );
        assert!(
            k(
                "s.sh",
                "run_in -w /tmp \\\n  \"${@V}\" \\\n  bash -c 'og x'\n"
            )
            .is_empty()
        );
        assert!(
            k(
                "s.sh",
                "docker run \"${@V:?is not set in versions.env}\" sh -euc 'ls'\n"
            )
            .is_empty()
        );
        // Not a run of the image: a pull, an echo, a stamp, another image.
        assert!(
            k(
                "s.sh",
                "docker pull \"$@V\"\necho \"$@V\"\nimg=@p:3.15\ndocker run -i \"$OG_IMAGE\" < x\n"
            )
            .is_empty()
        );
        // A Python heredoc to the image is one use, not two.
        assert_eq!(
            k("s.sh", "docker run -i \"$@V\" <<'@P'\n@P\n"),
            [(1, "heredoc")]
        );
        // From a Rust string and a workflow step too.
        let rs = t("fn a() { let _ = \"docker run -i @p:3.15 < x\"; }\n");
        assert_eq!(kinds("x.rs", &rs), [(1, "rust")]);
        assert_eq!(
            k(
                ".github/workflows/x.yml",
                "      - run: docker run -i \"$@V\" < x\n"
            ),
            [(1, "call")]
        );
    }

    #[test]
    fn a_redirection_anywhere_in_a_run_of_the_python_image() {
        // A redirection may stand before the image too.
        assert_eq!(
            k("s.sh", "docker run --rm -i < tool.txt \"$@V\"\n"),
            [(1, "call")]
        );
        assert_eq!(
            k(
                "s.sh",
                "docker run -i 2>/dev/null \"$@V\" >out.txt <in.txt\n"
            ),
            [(1, "call")]
        );
        // A program after a redirection replaces the default command.
        assert!(k("s.sh", "docker run -i \"$@V\" < tool.txt sh\n").is_empty());
        assert!(k("s.sh", "docker run -i \"$@V\" 2>&1 bash -c 'og x'\n").is_empty());
    }

    #[test]
    fn a_continued_command_in_a_rust_string() {
        let rs = t("fn a() { let s = r#\"docker run -i \\\n  \"$@V\" < tool.txt\"#; }\n");
        assert_eq!(kinds("x.rs", &rs), [(2, "rust")]);
        // Each literal starts a command of its own.
        let rs = t("fn a() { let _ = [\"docker run -i \\\\\", \"\\\"$@V\\\" < x\"]; }\n");
        assert!(kinds("x.rs", &rs).is_empty());
    }

    #[test]
    fn a_backslash_before_the_program_still_runs_it() {
        // `\the interpreter` skips an alias and runs the interpreter.
        assert_eq!(k("s.sh", "\\@p3 -c 1\n"), [(1, "call")]);
        assert_eq!(k("s.sh", "x; \\@i install y\n"), [(1, "call")]);
    }

    #[test]
    fn pypy_is_a_python() {
        assert_eq!(
            k("s.sh", "@y3 -c 1\n@y -V\nX=@y3.10\n"),
            [(1, "call"), (2, "call"), (3, "call")]
        );
        assert_eq!(k("bin/tool", "#!/usr/bin/env @y3\n"), [(1, "shebang")]);
        assert!(k("s.sh", "ls lib/@y3.10/site-packages\n").is_empty());
    }

    #[test]
    fn bats_files_are_shell() {
        assert_eq!(
            k("tests/zz.bats", "@test \"x\" {\n  run @p3 -c 1\n}\n"),
            [(2, "call")]
        );
        assert_eq!(
            k("tests/zz", "#!/usr/bin/env bats\nrun @p3 -c 1\n"),
            [(2, "call")]
        );
    }

    #[test]
    fn dockerfiles_by_any_name_are_shell() {
        assert_eq!(k("docker/og.dockerfile", "RUN @p3 -c 1\n"), [(1, "call")]);
        assert_eq!(k("docker/og.Dockerfile", "RUN @p3 -c 1\n"), [(1, "call")]);
        assert_eq!(k("Containerfile.dev", "RUN @p3 -c 1\n"), [(1, "call")]);
    }

    #[test]
    fn actions_anywhere_and_other_forges_are_workflows() {
        let steps = "runs:\n  steps:\n    - name: @p3 in a label\n      run: @p3 -c 1\n";
        for rel in [
            "tools/act/action.yml",
            "action.yaml",
            ".gitea/workflows/a.yml",
            ".forgejo/workflows/a.yaml",
        ] {
            assert_eq!(k(rel, steps), [(3, "call"), (4, "call")], "{rel}");
        }
        // Other YAML stays data.
        assert!(k("tools/act/config.yml", steps).is_empty());
    }

    #[test]
    fn snakemake_cython_and_templates_are_python_files() {
        for rel in [
            "Snakefile",
            "workflow/snakefile",
            "rules/a.smk",
            "src/a.pyx",
            "src/a.pxd",
            "bin/tool.py.in",
            "tools/app.pyz",
        ] {
            assert_eq!(k(rel, "x\n"), [(0, "file")], "{rel}");
        }
        assert!(k("bin/tool.in", "x\n").is_empty());
    }

    #[test]
    fn rust_escapes_are_read_as_the_program_gets_them() {
        // `\x33` and `\u{33}` are 3: the program is the interpreter.
        assert_eq!(
            k("x.rs", "fn a() { Command::new(\"@p\\x33\"); }\n"),
            [(1, "rust")]
        );
        assert_eq!(
            k("x.rs", "fn a() { let _ = \"sh -c '@p\\u{33} x'\"; }\n"),
            [(1, "rust")]
        );
        // A `\` at the end of a line joins the next one.
        assert_eq!(
            k("x.rs", "fn a() { let _ = \"sh -c '@p\\\n    3 x'\"; }\n"),
            [(1, "rust")]
        );
        // A raw string keeps its backslashes: no escape runs there.
        assert!(k("x.rs", "fn a() { let _ = r\"@p\\x33\"; }\n").is_empty());
    }

    #[test]
    fn quoted_targets_here_strings_and_process_substitutions() {
        // A here-string feeds stdin; its quoted text is one word.
        assert_eq!(
            k(
                "s.sh",
                "docker run -i --rm \"$@V\" <<< 'import sys; print(sys.version)'\n"
            ),
            [(1, "call")]
        );
        // A quoted target with a blank in it is one word.
        assert_eq!(
            k(
                "s.sh",
                "docker run -i --rm \"$@V\" < \"$dir/my tool.txt\"\n"
            ),
            [(1, "call")]
        );
        // A process substitution is one word, whatever runs inside it.
        assert_eq!(
            k("s.sh", "docker run -i --rm \"$@V\" < <(cat tool.txt)\n"),
            [(1, "call")]
        );
        assert_eq!(
            k(
                "s.sh",
                "docker run -i --rm \"$@V\" < tool.txt > >(tee log.txt)\n"
            ),
            [(1, "call")]
        );
        assert_eq!(
            k(
                "m.nf",
                "process A {\n  script:\n  \"\"\"\n  docker run -i --rm \"\\$@V\" < <(cat tool.txt)\n  \"\"\"\n}\n"
            ),
            [(4, "call")]
        );
        // A program after them still replaces the default command.
        assert!(k("s.sh", "docker run -i \"$@V\" <<< 'x y' sh\n").is_empty());
        assert!(k("s.sh", "docker run -i \"$@V\" < <(cat x) bash -c 'og x'\n").is_empty());
        assert!(k("s.sh", "docker run -i \"$@V\" < \"a b\" sh -c 'og x'\n").is_empty());
        // A run inside quotes, a command substitution or a process
        // substitution is still read, as are JavaScript and Groovy strings.
        assert_eq!(
            k("s.sh", "sh -c 'docker run -i \"$@V\" < x'\n"),
            [(1, "call")]
        );
        assert_eq!(
            k("s.sh", "out=\"$(docker run -i \"$@V\" < x)\"\n"),
            [(1, "call")]
        );
        assert_eq!(
            k("s.sh", "out=`docker run -i \"$@V\" < x`\n"),
            [(1, "call")]
        );
        assert_eq!(
            k("s.sh", "diff <(docker run -i \"$@V\" < a) b\n"),
            [(1, "call")]
        );
        assert_eq!(
            k("x.js", "const c = 'docker run -i @p:3.15 < x';\n"),
            [(1, "call")]
        );
        assert_eq!(
            k("m.nf", "def c = \"docker run -i \\\"${@V}\\\" < x\"\n"),
            [(1, "call")]
        );
    }

    #[test]
    fn a_package_runner_shebang_is_python() {
        assert_eq!(
            k(
                "bin/zz-tool",
                "#!/usr/bin/env -S @u run --script\nprint(1)\n"
            ),
            [(1, "shebang")]
        );
        assert_eq!(
            k("bin/zz-tool", "#!/usr/bin/env @ix run\n"),
            [(1, "shebang")]
        );
        assert_eq!(k("bin/zz-tool", "#!/usr/bin/env @ux x\n"), [(1, "shebang")]);
        assert_eq!(
            k("bin/zz-tool", "#!/usr/local/bin/@u run\n"),
            [(1, "shebang")]
        );
        assert!(k("bin/zz-tool", "#!/usr/bin/env bash\nog x\n").is_empty());
    }

    #[test]
    fn engine_variables_global_options_and_create() {
        // The repo's own engine variables.
        assert_eq!(
            k(
                "s.sh",
                "\"$CONTAINER_ENGINE\" run -i --rm \"$@V\" < tool.txt\n"
            ),
            [(1, "call")]
        );
        assert_eq!(
            k(
                "s.sh",
                "\"${CONTAINER_ENGINE:-docker}\" run -i \"$@V\" < x\n"
            ),
            [(1, "call")]
        );
        assert_eq!(
            k("s.sh", "${CONTAINER_ENGINE} container run -i \"$@V\" < x\n"),
            [(1, "call")]
        );
        assert_eq!(k("s.sh", "\"$ENGINE\" run -i \"$@V\" < x\n"), [(1, "call")]);
        assert_eq!(k("s.sh", "$ENGINE run -i \"$@V\" < x\n"), [(1, "call")]);
        // Global options before the verb.
        assert_eq!(
            k(
                "s.sh",
                "docker --log-level error run -i --rm \"$@V\" < tool.txt\n"
            ),
            [(1, "call")]
        );
        assert_eq!(
            k(
                "s.sh",
                "docker -H unix:///x.sock --tls run -i \"$@V\" < x\n"
            ),
            [(1, "call")]
        );
        assert_eq!(
            k("s.sh", "docker --context=ci run -i \"$@V\" < x\n"),
            [(1, "call")]
        );
        assert_eq!(
            k(
                "s.sh",
                "podman --remote --url tcp://h:1 run -i \"$@V\" < x\n"
            ),
            [(1, "call")]
        );
        // A container made with no program runs the interpreter when it starts.
        assert_eq!(
            k(
                "s.sh",
                "docker create -i --name pyc \"$@V\"\ndocker start -ai pyc < tool.txt\n"
            ),
            [(1, "call")]
        );
        assert_eq!(
            k("s.sh", "docker container create -i \"$@V\"\n"),
            [(1, "call")]
        );
        // Not a run: another variable, an inspect, a create with a program.
        assert!(
            k(
                "s.sh",
                "\"$ENGINE_LOG\" run -i \"$@V\" < x\n\"$CONTAINER_ENGINE\" image inspect \"$@V\"\ndocker create \"$@V\" sh\n"
            )
            .is_empty()
        );
    }

    #[test]
    fn more_names_of_the_python_image() {
        assert_eq!(
            k(
                "s.sh",
                "docker run -i --rm docker.io/@p:3.12-slim < tool.txt\n"
            ),
            [(1, "call")]
        );
        assert_eq!(
            k("s.sh", "docker run -i index.docker.io/@p@sha256:ab < x\n"),
            [(1, "call")]
        );
        assert_eq!(
            k("s.sh", "docker run -i --rm \"${@V%@*}\" < tool.txt\n"),
            [(1, "call")]
        );
        assert_eq!(
            k("s.sh", "docker run -i \"${@V#docker.io/}\" < x\n"),
            [(1, "call")]
        );
        assert_eq!(
            k("s.sh", "docker run -i --rm @y:3.10 < tool.txt\n"),
            [(1, "call")]
        );
        assert_eq!(
            k("s.sh", "docker run -i library/@y:3.10-slim < x\n"),
            [(1, "call")]
        );
        // A bare name is a program word already: one use, not two.
        assert_eq!(k("s.sh", "docker run -i docker.io/@p < x\n"), [(1, "call")]);
        // A variable whose name only starts with it is not the image.
        assert!(k("s.sh", "docker run -i \"${@V_TAG}\" < x\n").is_empty());
        assert!(k("s.sh", "docker run -i \"$@V_TAG\" < x\n").is_empty());
    }

    #[test]
    fn a_folded_workflow_scalar_is_one_command() {
        // YAML joins the lines of a `>` block with a blank.
        let wf = "jobs:\n  a:\n    steps:\n      - run: >-\n          docker run -i --rm\n          \"$@V\" < tool.txt\n      - name: next\n        run: >\n          docker run -i --rm\n          \"$@V\" # the image\n\n          echo done\n";
        assert_eq!(
            k(".github/workflows/x.yml", wf),
            [(6, "call"), (10, "call")]
        );
        // A program on the next line of a folded block is the program.
        let wf = "      - run: >-\n          docker run -i --rm \"$@V\"\n          sh -c 'og x'\n";
        assert!(k(".github/workflows/x.yml", wf).is_empty());
        // A literal block keeps its lines; a `\` continues a command there.
        let wf = "      - run: |-\n          docker run -i --rm \\\n            \"$@V\" < tool.txt\n          echo ok\n";
        assert_eq!(k(".github/workflows/x.yml", wf), [(3, "call")]);
    }

    #[test]
    fn yaml_indents_entrypoints_utf8_delimiters_and_split_words() {
        // A deeper line in a folded block keeps its line break: `echo` is a
        // command of its own, not the image's program.
        let wf =
            "      - run: >-\n          docker run -i \"$@V\" < tool.txt\n            echo done\n";
        assert_eq!(k(".github/workflows/x.yml", wf), [(2, "call")]);
        // The body of a `name:` block is a label.
        let wf = "      - name: >-\n          Checks without @p3\n        run: og x\n";
        assert_eq!(k(".github/workflows/x.yml", wf), [(2, "call")]);
        // An explicit entrypoint runs in place of the image's the interpreter; an
        // empty one does not.
        assert!(k("s.sh", "docker run --entrypoint /bin/true \"$@V\"\n").is_empty());
        assert!(k("s.sh", "docker run --entrypoint=/bin/sh -i \"$@V\" < x\n").is_empty());
        assert_eq!(
            k("s.sh", "docker run -i --entrypoint '' \"$@V\" < x\n"),
            [(1, "call")]
        );
        // A UTF-8 heredoc delimiter closes its body.
        assert_eq!(
            k(
                "s.sh",
                "cat <<'FINÉ'\ntext\nFINÉ\nprintf '%s' 'first\n# second'; @p3 -V\n"
            ),
            [(5, "call")]
        );
        // A `\` and line break inside a word join it with no blank.
        assert_eq!(
            k("s.sh", "docker ru\\\nn -i \"$@V\" < tool.txt\n"),
            [(2, "call")]
        );
    }

    #[test]
    fn a_create_counts_only_with_stdin_open() {
        // A container made without -i keeps no stdin, so the interpreter gets
        // nothing to read: copying files out of the image runs no Python.
        for line in [
            "id=$(docker create \"$@V\"); docker cp \"$id:/usr/local/lib\" out; docker rm \"$id\"\n",
            "docker create --name pyc \"$@V\"\n",
            "docker container create --rm \"$@V\"\n",
            "docker create --interactive=false \"$@V\"\n",
            "docker create -v /x/ci:/ci -t \"$@V\"\n",
        ] {
            assert!(k("s.sh", line).is_empty(), "{line}");
        }
        for line in [
            "docker create -i \"$@V\"\n",
            "docker container create -it \"$@V\"\n",
            "docker create -ti --name pyc \"$@V\"\n",
            "docker create --interactive \"$@V\"\n",
            "docker create --interactive=true \"$@V\"\n",
            "podman create --name pyc -i \"$@V\"\n",
        ] {
            assert_eq!(k("s.sh", line), [(1, "call")], "{line}");
        }
        // A run needs no -i: a redirection gives the interpreter its stdin.
        assert_eq!(k("s.sh", "docker run \"$@V\" < tool.txt\n"), [(1, "call")]);
    }

    #[test]
    fn another_image_variable_is_the_image_operand() {
        // The Python image as an argument to a container of another image
        // runs no Python: the other image variable is the image operand.
        for line in [
            "docker run --rm \"$CRANE_IMAGE\" digest @p:3.15.2\n",
            "docker run --rm \"$OG_IMAGE\" og fresh check \"$@V\"\n",
            "docker run --rm \"${CRANE_IMAGE:?}\" pull \"${@V}\"\n",
            "run_in \"$OG_IMAGE\" og x \"$@V\"\n",
        ] {
            assert!(k("s.sh", line).is_empty(), "{line}");
        }
        // Only a whole image variable stops the scan: a longer name, an
        // option value that holds one, or the Python image itself does not.
        for line in [
            "docker run -i -v \"$X_IMAGE_DIR:/d\" \"$@V\" < x\n",
            "docker run -i -e IMG=\"$OG_IMAGE\" \"$@V\" < x\n",
            "docker run -i --label \"${OG_IMAGES}\" \"$@V\" < x\n",
            "docker run -i \"${@V:?}\" < x\n",
        ] {
            assert_eq!(k("s.sh", line), [(1, "call")], "{line}");
        }
    }

    #[cfg(unix)]
    #[test]
    fn a_symlink_named_like_a_python_file_is_one() {
        let f = gate("symlink", &[("bin/tool", "x\n")], "");
        assert!(
            f.len() == 1 && f[0].starts_with("bin/tool.py:0: file:"),
            "{f:?}"
        );
    }
}
