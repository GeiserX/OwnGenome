//! Count interpreter mentions in source files and check their per-file limits.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::LazyLock;

use og_nf::groovy::{self, Part};
use regex::Regex;

const USAGE: &str = "usage: og dev python-gate [--root DIR] [--allow FILE] [--list]\n";
pub const ALLOW: &str = "tests/python-allow.tsv";

static MENTIONS: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(concat!(
        r"(?-u:\b(?:python|pypy|pip)[0-9]*(?:\.[0-9]+)*\b)",
        r"|(?-u:\b(?:pipx|uv|uvx|PYTHON_IMAGE|OG_PYTHON)\b)",
        // Raw spellings that the earlier gate recognized when reading literals.
        r"|(?-u:\B)\\(?:x70|u\{0*70\})(?:ython|ypy|ip)[0-9]*(?:\.[0-9]+)*(?-u:\b)",
    ))
    .expect("valid interpreter mention pattern")
});

static HEREDOCS: LazyLock<Regex> = LazyLock::new(|| {
    // Consume the full run before a heredoc can match its last two brackets.
    Regex::new(
        r#"<{3,}|<<-?[ \t]*['"\\]?(?i:py[a-z0-9_]*|[a-z0-9_]*python[a-z0-9_]*|eopy)(?-u:\b)"#,
    )
    .expect("valid heredoc label pattern")
});

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Finding {
    pub file: String,
    pub line: usize,
    pub kind: &'static str,
    pub text: String,
}

fn finding(rel: &str, line: usize, kind: &'static str, text: &str) -> Finding {
    let text = text.trim();
    let text = if text.chars().count() > 120 {
        format!("{}...", text.chars().take(117).collect::<String>())
    } else {
        text.to_owned()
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
    .then(|| finding(rel, 0, "file", "a Python file"))
}

enum Source {
    Text,
    Shell,
    Workflow(Option<(usize, bool)>),
    Nextflow {
        parts: Vec<Part>,
        depth: usize,
        script: Option<usize>,
    },
}

fn shell_shebang(line: &str) -> bool {
    let Some(line) = line.strip_prefix("#!") else {
        return false;
    };
    let mut words = line.split_ascii_whitespace();
    let Some(program) = words.next().and_then(|word| word.rsplit('/').next()) else {
        return false;
    };
    let program = if program == "env" {
        words
            .find(|word| !word.starts_with('-') && !word.contains('='))
            .and_then(|word| word.rsplit('/').next())
            .unwrap_or("")
    } else {
        program
    };
    matches!(
        program,
        "sh" | "bash" | "ash" | "dash" | "ksh" | "zsh" | "bats"
    )
}

fn source(rel: &str, text: &str) -> Option<Source> {
    let name = rel.rsplit('/').next().unwrap_or(rel);
    let ext = name.rsplit_once('.').map_or("", |(_, ext)| ext);
    let first = text.lines().next().unwrap_or("");
    let source = match ext {
        "sh" | "bash" | "ash" | "dash" | "ksh" | "zsh" | "mk" | "bats" | "dockerfile"
        | "Dockerfile" => Source::Shell,
        "nf" => Source::Nextflow {
            parts: groovy::parts(text),
            depth: 0,
            script: None,
        },
        "config" | "groovy" | "rs" | "js" | "mjs" | "cjs" | "jsx" | "ts" | "mts" | "cts"
        | "tsx" => Source::Text,
        "yaml" | "yml"
            if matches!(name, "action.yml" | "action.yaml")
                || [
                    ".github/workflows/",
                    ".github/actions/",
                    ".gitea/workflows/",
                    ".forgejo/workflows/",
                ]
                .iter()
                .any(|prefix| rel.starts_with(prefix)) =>
        {
            Source::Workflow(None)
        }
        "tsv"
            if text
                .lines()
                .take_while(|line| line.starts_with('#'))
                .chain(text.lines().find(|line| !line.starts_with('#')))
                .any(|line| {
                    line.trim_start_matches('#')
                        .split('\t')
                        .any(|field| field.trim() == "command")
                }) =>
        {
            Source::Text
        }
        _ if name.starts_with("Dockerfile")
            || name.starts_with("Containerfile")
            || matches!(name, "Makefile" | "makefile" | "GNUmakefile")
            || shell_shebang(first) =>
        {
            Source::Shell
        }
        _ if matches!(name, "justfile" | "Justfile" | ".justfile") || first.starts_with("#!") => {
            Source::Text
        }
        _ => return None,
    };
    Some(source)
}

/// A workflow run value or a line of its block scalar. Track other block
/// scalars too so examples in multiline descriptions stay prose.
fn workflow_run<'a>(line: &'a str, scalar: &mut Option<(usize, bool)>) -> Option<&'a str> {
    let content = line.trim_start();
    if content.is_empty() {
        return None;
    }
    let indent = line.len() - content.len();
    if let Some((key_indent, run)) = *scalar
        && indent > key_indent
    {
        return run.then_some(line);
    }
    *scalar = None;
    if content.starts_with('#') {
        return None;
    }
    let entry = content.strip_prefix("- ").map_or(content, str::trim_start);
    let (key, value) = entry.split_once(':')?;
    let run = matches!(key.trim_end(), "run" | "'run'" | "\"run\"");
    let value = value.trim_start();
    if let Some(indicator) = value.split_ascii_whitespace().next()
        && let Some(flags) = indicator.strip_prefix(['|', '>'])
        && flags
            .bytes()
            .all(|b| b.is_ascii_digit() || matches!(b, b'+' | b'-'))
    {
        *scalar = Some((line.len() - entry.len(), run));
    }
    run.then_some(value)
}

fn heredoc_mentions(text: &str) -> usize {
    HEREDOCS
        .find_iter(text)
        .filter(|label| {
            let label = label.as_str();
            // An interpreter word inside the label is already counted.
            !label.starts_with("<<<") && !MENTIONS.is_match(label)
        })
        .count()
}

fn nextflow_heredocs(
    line: &str,
    parts: &[Part],
    depth: &mut usize,
    script: &mut Option<usize>,
) -> usize {
    let content = line.trim_start();
    if parts.get(line.len() - content.len()) == Some(&Part::Code)
        && let Some((section, _)) = content.split_once(':')
    {
        match section {
            "script" | "shell" | "stub" => *script = Some(*depth),
            "input" | "output" | "when" | "exec" | "topic" => *script = None,
            _ => {}
        }
    }
    // Use the Groovy reader's string and comment boundaries. Only strings
    // in shell sections can contain heredoc labels.
    let mut count = 0;
    let mut start = 0;
    for chunk in parts.chunk_by(|a, b| a == b) {
        let end = start + chunk.len();
        match chunk[0] {
            Part::Str if script.is_some() => count += heredoc_mentions(&line[start..end]),
            Part::Code => {
                for b in line.as_bytes()[start..end].iter() {
                    match b {
                        b'{' => *depth += 1,
                        b'}' => {
                            *depth = depth.saturating_sub(1);
                            if script.is_some_and(|level| *depth < level) {
                                *script = None;
                            }
                        }
                        _ => {}
                    }
                }
            }
            _ => {}
        }
        start = end;
    }
    count
}

/// Emit one finding per raw occurrence, including multiple occurrences on a line.
pub fn scan_text(rel: &str, text: &str) -> Vec<Finding> {
    if let Some(owned) = owned_path(rel) {
        return vec![owned];
    }
    let Some(mut source) = source(rel, text) else {
        return Vec::new();
    };
    let mut findings = Vec::new();
    let mut offset = 0;
    for (index, raw_line) in text.split_inclusive('\n').enumerate() {
        let line = raw_line.trim_end_matches(['\r', '\n']);
        let extra = match &mut source {
            Source::Text => 0,
            Source::Shell => heredoc_mentions(line),
            Source::Workflow(scalar) => workflow_run(line, scalar).map_or(0, heredoc_mentions),
            Source::Nextflow {
                parts,
                depth,
                script,
            } => nextflow_heredocs(line, &parts[offset..offset + line.len()], depth, script),
        };
        let kind = if index == 0 && line.starts_with("#!") {
            "shebang"
        } else {
            "mention"
        };
        let count = MENTIONS.find_iter(line).count() + extra;
        findings.extend((0..count).map(|_| finding(rel, index + 1, kind, line)));
        offset += raw_line.len();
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
    for rel in repo_files(root)? {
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
            [finding("script.sh", 2, "mention", "python3\\")]
        );
        for path in ["source.rs", "source.js"] {
            assert_eq!(
                scan_text(path, "/*python3*/\n"),
                [finding(path, 1, "mention", "/*python3*/")]
            );
        }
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
    fn a_shift_is_allowed_but_a_shell_heredoc_label_counts() {
        let report = run(
            "rust-shift",
            "shift.rs",
            "pub fn shift(py: u32) -> u32 { 1 << py }\n",
            "",
        );
        assert!(report.failures.is_empty(), "{:?}", report.failures);
        let body = "cat <<'PY'\nPY\n";
        let report = run("heredoc", "script.sh", body, "");
        assert!(
            report
                .failures
                .iter()
                .any(|f| f.starts_with("script.sh:1: mention:"))
        );

        for path in [
            "script.sh",
            "tests/helper.bats",
            "Dockerfile",
            "build/test.Dockerfile",
            "Makefile",
            "rules.mk",
        ] {
            assert_eq!(scan_text(path, body).len(), 1, "{path}");
        }
        for path in ["source.rs", "source.js", "nextflow.config", "script.groovy"] {
            assert!(scan_text(path, body).is_empty(), "{path}");
        }
        let script = format!("#!/usr/bin/env -S bash -e\n{body}");
        assert_eq!(scan_text("bin/helper", &script)[0].line, 2);
        let other = format!("#!/usr/bin/env node\n{body}");
        assert!(scan_text("bin/helper", &other).is_empty());
    }

    #[test]
    fn workflow_heredoc_labels_only_count_in_run_values() {
        let source = "steps:\n  - name: cat <<'PY'\n    description: |\n      run: cat <<'PY'\n    run: |-\n      cat <<'PY'\n      PY\n  - run: cat <<'PY'\n  - name: cat <<'PY'\n";
        let lines: Vec<_> = scan_text(".github/workflows/example.yml", source)
            .iter()
            .map(|finding| finding.line)
            .collect();
        assert_eq!(lines, [6, 8]);
    }

    #[test]
    fn nextflow_heredoc_labels_only_count_in_shell_sections() {
        let source = r#"
    process TEST {
        def text = "cat <<'PY'"
        script:
        def shift = 1 << py
        """
        cat <<'PY'
        PY
        """
    }
    def text = "cat <<'PY'"
    "#;
        let lines: Vec<_> = scan_text("test.nf", source)
            .iter()
            .map(|finding| finding.line)
            .collect();
        assert_eq!(lines, [7]);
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
        assert!(matches!(git_path(b"bin/x\xff.sh"), Err(err) if err.contains("not UTF-8")));
    }
}
