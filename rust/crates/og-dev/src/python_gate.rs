//! Count interpreter mentions in source files and check their per-file limits.

use std::collections::BTreeMap;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::LazyLock;

use regex::Regex;

const USAGE: &str = "usage: og dev python-gate [--root DIR] [--allow FILE] [--list]\n";
pub const ALLOW: &str = "tests/python-allow.tsv";

static MENTIONS: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(concat!(
        r"(?-u:\b(?:python|pypy|pip)[0-9]*(?:\.[0-9]+)*\b)",
        r"|(?-u:\b(?:pipx|(?P<coordinate>uv)|uvx|PYTHON_IMAGE|OG_PYTHON)\b)",
        // Raw spellings that the earlier gate recognized when reading literals.
        r"|(?-u:\B)\\(?:x70|u\{0*70\})(?:ython|ypy|ip)[0-9]*(?:\.[0-9]+)*(?-u:\b)",
        // Consume the full run before a heredoc can match its last two brackets.
        r"|<{3,}",
        r#"|<<-?[ \t]*['"\\]?(?i:py[a-z0-9_]*|[a-z0-9_]*python[a-z0-9_]*|eopy)(?-u:\b)"#,
    ))
    .expect("valid interpreter mention pattern")
});

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Finding {
    pub file: String,
    pub line: usize,
    pub kind: &'static str,
    pub text: String,
}

fn decode_escapes(line: &str) -> String {
    if !line.contains('\\') {
        return line.to_owned();
    }
    let bytes = line.as_bytes();
    let mut out = String::with_capacity(line.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'\\' && i + 1 < bytes.len() {
            if bytes[i + 1] == b'x'
                && i + 3 < bytes.len()
                && let Ok(hex) = std::str::from_utf8(&bytes[i + 2..i + 4])
                && let Ok(val) = u8::from_str_radix(hex, 16)
            {
                out.push(char::from(val));
                i += 4;
                continue;
            } else if bytes[i + 1] == b'u'
                && i + 3 < bytes.len()
                && bytes[i + 2] == b'{'
                && let Some(rel_end) = bytes[i + 3..].iter().take(7).position(|&b| b == b'}')
                && (1..=6).contains(&rel_end)
            {
                let end = i + 3 + rel_end;
                if let Ok(hex) = std::str::from_utf8(&bytes[i + 3..end])
                    && let Ok(val) = u32::from_str_radix(hex, 16)
                    && let Some(ch) = char::from_u32(val)
                {
                    out.push(ch);
                    i = end + 1;
                    continue;
                }
            }
        }
        let ch = line[i..].chars().next().unwrap();
        out.push(ch);
        i += ch.len_utf8();
    }
    out
}

/// Whether the shebang gives its command to `env -S` (`-S`, `-iS`, `-vS`,
/// `--split-string`), which splits it with rules of its own.
fn env_splits(line: &str) -> bool {
    let mut words = line.trim_start_matches("#!").split_whitespace();
    if words.next().and_then(|c| c.rsplit('/').next()) != Some("env") {
        return false;
    }
    words
        .take_while(|w| w.starts_with('-'))
        .any(|w| match w.strip_prefix("--") {
            Some(long) => long.split('=').next() == Some("split-string"),
            // -u and -C take the rest of the word as their value.
            None => w
                .chars()
                .skip(1)
                .take_while(|c| !matches!(c, 'u' | 'C'))
                .any(|c| c == 'S'),
        })
}

/// An `env -S` shebang with each separator `\_` outside quotes as two
/// spaces, so every offset stays; any other line as it is. Inside double
/// quotes `\_` is a space of the word, and in single quotes it is itself:
/// there `env` reads only `\'` and `\\` as escapes.
fn split_separators(line: &str) -> String {
    if !env_splits(line) {
        return line.to_owned();
    }
    let mut out = String::with_capacity(line.len());
    let (mut in_single, mut in_double) = (false, false);
    let mut chars = line.chars();
    while let Some(ch) = chars.next() {
        match ch {
            '\\' if !in_single => {
                let next = chars.next();
                if next == Some('_') && !in_double {
                    out.push_str("  ");
                } else {
                    out.push(ch);
                    out.extend(next);
                }
                continue;
            }
            '\\' if chars.as_str().starts_with(['\'', '\\']) => {
                out.push(ch);
                out.extend(chars.next());
                continue;
            }
            '\'' if !in_double => in_single = !in_single,
            '"' if !in_single => in_double = !in_double,
            _ => {}
        }
        out.push(ch);
    }
    out
}

/// Where the shebang's command ends: at an unquoted `#` that begins a word,
/// as a shell reads a comment. A `#` inside a word (`env -S MARK=# cmd`) is
/// part of the command. `env -S` also escapes `'` and `\` in single quotes.
fn shebang_command_end(line: &str) -> usize {
    let env = env_splits(line);
    let mut in_single = false;
    let mut in_double = false;
    let mut escaped = false;
    let mut word_start = false;
    for (idx, ch) in line.char_indices().skip(2) {
        let at_word_start = word_start;
        word_start = ch.is_whitespace() && !in_single && !in_double && !escaped;
        if escaped {
            escaped = false;
            continue;
        }
        match ch {
            '\\' if !in_single || (env && line[idx + 1..].starts_with(['\'', '\\'])) => {
                escaped = true;
            }
            '\'' if !in_double => in_single = !in_single,
            '"' if !in_single => in_double = !in_double,
            '#' if !in_single && !in_double && at_word_start => return idx,
            _ => {}
        }
    }
    line.len()
}

fn finding(
    rel: &str,
    line: usize,
    kind: &'static str,
    text: &str,
    span: Option<(usize, usize)>,
) -> Finding {
    let trimmed_start = text.len() - text.trim_start().len();
    let trimmed = text.trim();
    let chars: Vec<char> = trimmed.chars().collect();
    let byte_to_char = |offset: usize| {
        let mut rel = offset.saturating_sub(trimmed_start).min(trimmed.len());
        while rel > 0 && !trimmed.is_char_boundary(rel) {
            rel -= 1;
        }
        trimmed[..rel].chars().count()
    };
    let text = if chars.len() > 120 {
        let match_char_end = span.map_or(0, |(_, end)| byte_to_char(end));
        if match_char_end <= 117 {
            format!("{}...", chars[..117].iter().collect::<String>())
        } else {
            let match_char_start = span.map_or(0, |(start, _)| byte_to_char(start));
            let center = (match_char_start + match_char_end) / 2;
            let window = 114usize;
            let mut start_idx = center.saturating_sub(window / 2);
            let end_idx = (start_idx + window).min(chars.len());
            if end_idx - start_idx < window {
                start_idx = end_idx.saturating_sub(window);
            }
            let prefix = if start_idx > 0 { "..." } else { "" };
            let suffix = if end_idx < chars.len() { "..." } else { "" };
            format!(
                "{prefix}{}{suffix}",
                chars[start_idx..end_idx].iter().collect::<String>()
            )
        }
    } else {
        trimmed.to_owned()
    };
    Finding {
        file: rel.to_owned(),
        line,
        kind,
        text,
    }
}

fn owned_path(rel: &str) -> Option<Finding> {
    let name = rel.rsplit('/').next().unwrap_or(rel);
    ([
        ".py", ".pyw", ".pyi", ".ipynb", ".pyz", ".pyx", ".pxd", ".py.in", ".smk",
    ]
    .iter()
    .any(|suffix| name.ends_with(suffix))
        || matches!(name, "Snakefile" | "snakefile"))
    .then(|| finding(rel, 0, "file", "a Python file", None))
}

fn covered(rel: &str, text: &str) -> bool {
    if text.starts_with("#!") {
        return true;
    }
    let name = rel.rsplit('/').next().unwrap_or(rel);
    let ext = name.rsplit_once('.').map_or("", |(_, ext)| ext);
    match ext {
        "sh" | "bash" | "ksh" | "zsh" | "mk" | "bats" | "dockerfile" | "Dockerfile" | "nf"
        | "config" | "groovy" | "rs" | "js" | "mjs" | "cjs" | "jsx" | "ts" | "mts" | "cts"
        | "tsx" => true,
        "yaml" | "yml" => {
            matches!(name, "action.yml" | "action.yaml")
                || [
                    ".github/workflows/",
                    ".github/actions/",
                    ".gitea/workflows/",
                    ".forgejo/workflows/",
                ]
                .iter()
                .any(|prefix| rel.starts_with(prefix))
        }
        "tsv" => text
            .lines()
            .take_while(|line| line.starts_with('#'))
            .chain(text.lines().find(|line| !line.starts_with('#')))
            .any(|line| {
                line.trim_start_matches('#')
                    .split('\t')
                    .any(|field| field.trim() == "command")
            }),
        _ => {
            name.starts_with("Dockerfile")
                || name.starts_with("Containerfile")
                || matches!(
                    name,
                    "Makefile" | "makefile" | "GNUmakefile" | "justfile" | "Justfile" | ".justfile"
                )
        }
    }
}

/// Emit one finding per raw occurrence, including multiple occurrences on a line.
pub fn scan_text(rel: &str, text: &str) -> Vec<Finding> {
    if let Some(owned) = owned_path(rel) {
        return vec![owned];
    }
    if !covered(rel, text) {
        return Vec::new();
    }
    let javascript = [".js", ".mjs", ".cjs"].iter().any(|ext| rel.ends_with(ext));
    let mut shader = false;
    let mut coordinate = false;
    let mut findings = Vec::new();
    for (index, line) in text.lines().enumerate() {
        let decoded = decode_escapes(line);
        let shebang = (index == 0 && decoded.starts_with("#!")).then(|| split_separators(&decoded));
        let shebang_end = shebang.as_deref().map(shebang_command_end);
        let source = shebang.as_deref().unwrap_or(&decoded);
        // Recognise a declared GLSL coordinate in a literal WebGL shader.
        // A template expression ends this special case. Continue checking
        // every other mention, including commands in the same file.
        if javascript && source.contains('`') {
            shader = source.trim_end().ends_with("`#version 300 es");
            coordinate = false;
        }
        if source.contains("${") {
            shader = false;
        }
        for hit in MENTIONS.captures_iter(source) {
            let mention = hit.get(0).expect("complete match");
            if shader && hit.name("coordinate").is_some() {
                let before = source[..mention.start()].trim();
                let after = source[mention.end()..].trim_start();
                if matches!(before, "in vec2" | "out vec2") && after == ";" {
                    coordinate = true;
                    continue;
                }
                if coordinate && after.starts_with(['.', '=', ')', ',']) {
                    continue;
                }
            }
            if !mention.as_str().starts_with("<<<") {
                let kind = if shebang_end.is_some_and(|end| mention.start() < end) {
                    "shebang"
                } else {
                    "mention"
                };
                findings.push(finding(
                    rel,
                    index + 1,
                    kind,
                    &decoded,
                    Some((mention.start(), mention.end())),
                ));
            }
        }
    }
    findings
}

fn read_allow(path: &Path, label: &str) -> Result<(BTreeMap<String, usize>, Vec<String>), String> {
    let text =
        fs::read_to_string(path).map_err(|err| format!("cannot read {}: {err}", path.display()))?;
    let mut rows = BTreeMap::new();
    let mut failures = Vec::new();
    for (index, line) in text.lines().enumerate() {
        if line.trim().is_empty() || line.starts_with('#') {
            continue;
        }
        let at = format!("{label}:{}", index + 1);
        let Some((file, count)) = line.split_once('\t') else {
            failures.push(format!("{at}: expected file<TAB>count"));
            continue;
        };
        let Ok(count) = count.parse::<usize>() else {
            failures.push(format!("{at}: expected a positive count for {file}"));
            continue;
        };
        if count == 0
            || file.is_empty()
            || !Path::new(file)
                .components()
                .all(|component| matches!(component, std::path::Component::Normal(_)))
            || file.contains(['*', '?', '['])
            || file.ends_with('/')
        {
            failures.push(format!("{at}: name one file with a positive count"));
        } else if rows.insert(file.to_owned(), count).is_some() {
            failures.push(format!("{at}: {file} is named twice"));
        }
    }
    Ok((rows, failures))
}

pub struct Report {
    pub findings: Vec<Finding>,
    pub failures: Vec<String>,
    pub scanned: usize,
    pub rows: usize,
}

pub fn check(root: &Path, allow: &Path) -> Result<Report, String> {
    let label = if allow == root.join(ALLOW) {
        ALLOW.to_owned()
    } else {
        allow.display().to_string()
    };
    let (mut limits, mut failures) = read_allow(allow, &label)?;
    let rows = limits.len();
    let mut findings = Vec::new();
    let mut scanned = 0;
    for rel in crate::git_files::listed(root)? {
        let path = root.join(&rel);
        let metadata = match fs::symlink_metadata(&path) {
            Ok(metadata) => metadata,
            Err(err) if err.kind() == std::io::ErrorKind::NotFound => continue,
            Err(err) => return Err(format!("cannot stat {rel}: {err}")),
        };
        let found = if metadata.is_file() {
            let bytes = fs::read(&path).map_err(|err| format!("cannot read {rel}: {err}"))?;
            scanned += 1;
            scan_text(&rel, &String::from_utf8_lossy(&bytes))
        } else if metadata.file_type().is_symlink() {
            owned_path(&rel).into_iter().collect()
        } else {
            continue;
        };

        let count = found.len();
        let limit = limits.remove(&rel).unwrap_or(0);
        if count > limit {
            failures.push(format!(
                "{rel}: {count} matches exceed the allowed count of {limit} in {label}"
            ));
        } else if count < limit {
            if count == 0 {
                failures.push(format!(
                    "{rel}: no matches remain. Remove its row from {label}."
                ));
            } else {
                failures.push(format!(
                    "{rel}: {count} matches remain. Lower its count from {limit} in {label}."
                ));
            }
        }
        for item in &found {
            if matches!(item.kind, "file" | "shebang") || count > limit {
                failures.push(format!(
                    "{}:{}: {}: {}",
                    item.file, item.line, item.kind, item.text
                ));
            }
        }
        findings.extend(found);
    }
    for rel in limits.keys() {
        failures.push(format!(
            "{rel}: no scanned file. Remove its row from {label}."
        ));
    }
    Ok(Report {
        findings,
        failures,
        scanned,
        rows,
    })
}

pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let mut root = PathBuf::from(".");
    let mut allow = None;
    let mut list = false;
    let mut args = args.iter();
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--root" | "--allow" => {
                let Some(value) = args.next() else {
                    let _ = write!(err, "{USAGE}");
                    let _ = writeln!(err, "og dev python-gate: error: {arg} needs a value");
                    return 2;
                };
                if arg == "--root" {
                    root = PathBuf::from(value);
                } else {
                    allow = Some(PathBuf::from(value));
                }
            }
            "--list" => list = true,
            "-h" | "--help" => {
                let _ = write!(out, "{USAGE}");
                return 0;
            }
            _ => {
                let _ = write!(err, "{USAGE}");
                let _ = writeln!(
                    err,
                    "og dev python-gate: error: unexpected argument '{arg}'"
                );
                return 2;
            }
        }
    }
    let allow = allow.unwrap_or_else(|| root.join(ALLOW));
    let report = match check(&root, &allow) {
        Ok(report) => report,
        Err(err_message) => {
            let _ = writeln!(err, "og dev python-gate: {err_message}");
            return 2;
        }
    };
    if list {
        for item in &report.findings {
            let _ = writeln!(
                out,
                "{}\t{}\t{}\t{}",
                item.file, item.line, item.kind, item.text
            );
        }
    }
    for failure in &report.failures {
        let _ = writeln!(out, "FAIL {failure}");
    }
    if report.failures.is_empty() {
        let _ = writeln!(
            out,
            "OK: {} files read, {} interpreter mentions within the {} file limits",
            report.scanned,
            report.findings.len(),
            report.rows
        );
        0
    } else {
        let _ = writeln!(
            out,
            "{} problems in the interpreter gate",
            report.failures.len()
        );
        1
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::process::Command;

    fn repo(name: &str) -> PathBuf {
        let root = std::env::temp_dir().join(format!("og-gate-{}-{name}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        assert!(
            Command::new("git")
                .args(["init", "-q"])
                .current_dir(&root)
                .status()
                .unwrap()
                .success()
        );
        root
    }

    fn run(name: &str, file: &str, text: &str, limits: &str) -> Report {
        let root = repo(name);
        fs::write(root.join(file), text).unwrap();
        let allow = root.join("limits.tsv");
        fs::write(&allow, limits).unwrap();
        let report = check(&root, &allow).unwrap();
        fs::remove_dir_all(root).unwrap();
        report
    }

    #[test]
    fn continuations_and_compact_comments_are_scanned_at_their_source_lines() {
        assert_eq!(
            scan_text("script.sh", "printf ok\npython3\\\n    -V\n"),
            [finding("script.sh", 2, "mention", "python3\\", None)]
        );
        for path in ["source.rs", "source.js"] {
            assert_eq!(
                scan_text(path, "/*python3*/\n"),
                [finding(path, 1, "mention", "/*python3*/", None)]
            );
        }
    }

    #[test]
    fn explorer_shader_coordinates_are_not_commands() {
        let source = include_str!("../tests/data/shader.txt");
        let hits = scan_text("viewer.js", source);
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!(hits[0].line, 8);
        assert_eq!(scan_text("script.sh", source).len(), 5);
    }

    #[test]
    fn here_strings_do_not_match_heredoc_delimiters() {
        let report = run("here-string", "script.sh", "cat <<<pyproject\n", "");
        assert!(report.failures.is_empty(), "{:?}", report.failures);
        assert!(scan_text("script.sh", "cat <<<<pyproject\n").is_empty());
        assert_eq!(scan_text("script.sh", "cat <<<python\n").len(), 1);
        assert_eq!(
            scan_text("script.sh", "cat <<'PY'\nprint(1)\nPY\n").len(),
            1
        );
    }

    #[test]
    fn only_ascii_letters_digits_and_underscores_stop_a_match() {
        let findings = scan_text(
            "code.sh",
            "my_python python_helper PYTHON_IMAGE_EXTRA python3d apypy 1pipx python3_12\n\
             python3.12 pypy3 pip3.12 pipx uvx uv; /usr/bin/python, (pypy)\n\
             äpython3ñ _pip_",
        );
        assert_eq!(findings.iter().filter(|f| f.line == 2).count(), 8);
        assert_eq!(findings.iter().filter(|f| f.line == 3).count(), 1);
        assert!(!findings.iter().any(|f| f.line == 1));
    }

    #[test]
    fn incidental_text_cannot_increase_a_files_count() {
        let probes = [
            ("stdin", "script.sh", "python3 -V < <(printf %s /tool/pre)"),
            ("stdout", "script.sh", "python3 -V > >(printf %s /tool/pre)"),
            (
                "eval",
                "script.sh",
                r#"eval "python3 -V; printf %s /tool/pre""#,
            ),
            (
                "ansi-newline",
                "script.sh",
                r"bash -lc $'python3 -V\nprintf %s /tool/pre'",
            ),
            ("comment", "script.sh", "python3 -V\t# /tool/pre"),
            (
                "rust-comment",
                "source.rs",
                r#"std::process::Command::new("python3") /* /tool/pre */.status();"#,
            ),
            (
                "old-probe",
                "script.sh",
                r#"python3 -V; printf "%s\n" /tool/pre"#,
            ),
        ];
        for (name, file, probe) in probes {
            let source = format!("# retained mention: python3\n{probe}\n");
            let limit = format!("{file}\t1\n");
            let report = run(name, file, &source, &limit);
            assert_eq!(report.findings.len(), 2, "{name}");
            assert!(
                report
                    .failures
                    .iter()
                    .any(|f| f.starts_with(&format!("{file}:2: mention:"))),
                "{name}"
            );
            assert!(
                report
                    .failures
                    .iter()
                    .any(|f| f.contains("allowed count of 1")),
                "{name}"
            );
        }
    }

    #[test]
    fn quoted_punctuation_needs_only_the_correct_count() {
        let report = run(
            "punctuation",
            "script.sh",
            r#"python3 -c "print(1); print(2)" /tool/pre"#,
            "script.sh\t1\n",
        );
        assert_eq!(report.findings.len(), 1);
        assert!(report.failures.is_empty(), "{:?}", report.failures);
    }

    #[test]
    fn count_reductions_and_removed_rows_are_reported() {
        let report = run("lower", "script.sh", "python3 -V\n", "script.sh\t2\n");
        assert!(report.failures[0].contains("Lower its count from 2"));
        let report = run(
            "remove",
            "script.sh",
            "# empty\n",
            "script.sh\t1\nmissing.sh\t1\n",
        );
        assert_eq!(report.failures.len(), 2);
        assert!(report.failures.iter().all(|f| f.contains("Remove its row")));
        let report = run("unlisted", "new.sh", "echo ready\n# python3\n", "");
        assert!(
            report
                .failures
                .iter()
                .any(|f| f.starts_with("new.sh:2: mention:"))
        );
    }

    #[test]
    fn table_rejects_zero_duplicate_invalid_and_marked_rows() {
        let report = run(
            "invalid",
            "script.sh",
            "python3 -V\n",
            "script.sh\t1\nscript.sh\t1\nzero.sh\t0\n../other.sh\t1\nmarked.sh\t1\treason\tmark\n",
        );
        assert_eq!(report.failures.len(), 4, "{:?}", report.failures);
    }

    #[test]
    fn owned_files_and_shebangs_cannot_be_listed() {
        let report = run("owned", "owned.py", "print(1)\n", "owned.py\t1\n");
        assert!(
            report
                .failures
                .iter()
                .any(|f| f.starts_with("owned.py:0: file:"))
        );
        let report = run(
            "shebang",
            "launcher",
            "#!/usr/bin/env -S uv run --script\n",
            "launcher\t1\n",
        );
        assert!(
            report
                .failures
                .iter()
                .any(|f| f.starts_with("launcher:1: shebang:"))
        );
        for path in ["Snakefile", "module.py.in", "app.pyz", "x.pyx"] {
            assert_eq!(scan_text(path, "").first().unwrap().kind, "file");
        }
    }

    #[test]
    fn a_hash_inside_a_shebang_word_is_not_a_comment() {
        // env -S splits MARK=# from the command after it: the shebang still
        // runs the interpreter and cannot be listed.
        let report = run(
            "shebang-hash-word",
            "launcher",
            "#!/usr/bin/env -S MARK=# python3\n",
            "launcher\t1\n",
        );
        assert!(
            report
                .failures
                .iter()
                .any(|f| f.starts_with("launcher:1: shebang:")),
            "{:?}",
            report.failures
        );
    }

    #[test]
    fn an_unquoted_env_separator_ends_a_shebang_word() {
        let kinds = |line: &str| -> Vec<_> {
            // Joined here, so this file gains no mention of its own.
            let line = line.replace("PY", &["pyth", "on3"].concat());
            scan_text("launcher", &format!("{line}\n"))
                .iter()
                .map(|f| f.kind)
                .collect()
        };
        for (line, want) in [
            // `\_` separates words, so the # after it begins a comment.
            (r"#!/usr/bin/env -S bash\_# PY", "mention"),
            (r"#!/usr/bin/env -iS bash\_# PY", "mention"),
            (r"#!/usr/bin/env --split-string=bash\_# PY", "mention"),
            // And the word after it is the interpreter.
            (r"#!/usr/bin/env -S MARK=1\_PY", "shebang"),
            // Inside quotes, or after an escaped backslash, it does not.
            (r#"#!/usr/bin/env -S MARK="a\_# b" PY"#, "shebang"),
            (r"#!/usr/bin/env -S MARK='a\_#' PY", "shebang"),
            (r"#!/usr/bin/env -S MARK='a\'\_#' PY -V", "shebang"),
            (r"#!/usr/bin/env -S MARK='a\\' bash\_# PY", "mention"),
            (r"#!/usr/bin/env -S MARK=a\\_# PY", "shebang"),
            (r"#!/usr/bin/env -S MARK=# PY", "shebang"),
            // No other command line reads it so.
            (r"#!/bin/bash bash\_# PY", "shebang"),
            (r"#!/usr/bin/env bash\_# PY", "shebang"),
            (r"#!/usr/bin/env -uS bash\_# PY", "shebang"),
        ] {
            assert_eq!(kinds(line), [want], "{line}");
        }
    }

    #[test]
    fn a_hash_that_begins_a_shebang_word_is_a_comment() {
        let kinds: Vec<_> = scan_text("launcher", "#!/usr/bin/env bash # python3\n")
            .iter()
            .map(|f| f.kind)
            .collect();
        assert_eq!(kinds, ["mention"]);
    }

    #[test]
    fn source_coverage_includes_workflows_command_tables_and_scripts_identified_by_shebang() {
        for (path, source) in [
            ("bin/helper", "#!/bin/sh\npython3 -V\n"),
            ("build/Dockerfile.test", "FROM python:3\n"),
            ("tools/action.yml", "name: python3\n"),
            (".forgejo/workflows/example.yml", "name: python3\n"),
            (
                "tests/smoke/commands.tsv",
                "#var\tcommand\texpect\nX\techo ok\tpython3\n",
            ),
        ] {
            assert_eq!(scan_text(path, source).len(), 1, "{path}");
        }
        for path in ["docs/demo.md", "config.yml", "tests/inputs.tsv"] {
            assert!(scan_text(path, "python3").is_empty(), "{path}");
        }
    }

    #[test]
    fn unreadable_indexed_paths_remain_errors_and_deleted_files_are_skipped() {
        let root = repo("indexed");
        let path = root.join("nested/tool.sh");
        fs::create_dir(path.parent().unwrap()).unwrap();
        fs::write(&path, "echo ok\n").unwrap();
        assert!(
            Command::new("git")
                .args(["add", "nested/tool.sh"])
                .current_dir(&root)
                .status()
                .unwrap()
                .success()
        );
        fs::remove_file(&path).unwrap();
        let allow = root.join("limits.tsv");
        fs::write(&allow, "").unwrap();
        assert!(check(&root, &allow).unwrap().failures.is_empty());
        fs::remove_dir(path.parent().unwrap()).unwrap();
        fs::write(path.parent().unwrap(), "").unwrap();
        assert!(
            matches!(check(&root, &allow), Err(err) if err.starts_with("cannot stat nested/tool.sh:"))
        );
        fs::remove_dir_all(root).unwrap();
    }
    #[test]
    fn a_non_utf8_name_cannot_be_silently_ignored() {
        assert!(
            matches!(crate::git_files::git_path(b"bin/x\xff.sh"), Err(err) if err.contains("not UTF-8"))
        );
    }

    #[test]
    fn many_unclosed_unicode_escapes_still_classify_the_line() {
        let line = format!("{}\"\\u{{000070}}ython3\"", r"\u{".repeat(40_000));
        let findings = scan_text("rust/src/main.rs", &line);
        assert_eq!(findings.len(), 1, "{findings:?}");
        assert_eq!(findings[0].kind, "mention");
    }

    #[test]
    fn detects_mid_word_escaped_interpreter_name() {
        let findings = scan_text("rust/src/main.rs", r#"Command::new("py\x74hon3");"#);
        assert_eq!(findings.len(), 1);
        assert_eq!(findings[0].kind, "mention");
    }
}
