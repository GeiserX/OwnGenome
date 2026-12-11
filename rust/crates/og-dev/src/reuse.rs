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
//! (`main` for top-level code, the process in Nextflow) and pattern, with a
//! count, never by line.
//!
//! `tests/reuse-baseline.tsv` lists the sites that existed when the check
//! landed; each rollout pull request removes its own. `tests/reuse-allow.tsv`
//! lists sites that only check a tool finished, a log or a lock, each with a
//! reason. A site in neither fails, and so does a row whose site is gone, so
//! the baseline can only shrink. With `--base REV` it also fails a baseline
//! that grew since REV, and a step whose code changed since REV without a
//! raised `CACHE_RECIPE` (a log line, a message or a comment needs none; a
//! commit trailer `Cache-Recipe: same <step> (<reason>)` lets a change that
//! cannot alter the output pass, and `Cache-Recipe: same all (<reason>)` a
//! change to every step at once). A step's code is its own lines, the
//! library functions it calls and the awk programs and `bin/` helpers
//! either names. `--self-test` plants each listed case of
//! the design note in a copy of its file and must catch it.
//!
//! `assets/cache_recipes.tsv` lists each step whose `CACHE_RECIPE` is above
//! 1, as the step scripts set it; a reader takes another step's output as
//! current only at that number. The check fails when the table differs from
//! the scripts, and `--write-baseline` writes it too.

use regex::{Regex, RegexSet};
use std::collections::{BTreeMap, BTreeSet};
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

/// (file, function, pattern) → how many lines.
pub type Counts = BTreeMap<(String, String, String), usize>;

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
        (
            "mtime-read",
            // A time anywhere in the format: `stat -c '%s %Y'`, `stat -f '%z %m'`.
            re(
                r#"\bstat\s+(?:-L\s+)?(?:-c|--format=?|-f)\s*(?:'[^']*%[YZmc]|"[^"]*%[YZmc]|%[YZmc])|\bdate\s+-r\b"#,
            ),
        ),
        ("run-file", re(r"\bRUN_FILE\b")),
        ("run-key", re(r"\bRUN_KEY\b")),
        ("input-stamp", re(r"\binput_stamp\b")),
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

static NF: LazyLock<Vec<(&str, Regex)>> = LazyLock::new(|| {
    vec![
        ("readlink-f", re(r"\breadlink\s+-f\b")),
        ("nt", re(r"\s-nt\s")),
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
static ASSIGN: LazyLock<Regex> =
    LazyLock::new(|| re(r"^\s*(?:local\s+|export\s+)?([A-Za-z_][A-Za-z0-9_]*)\+?="));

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
}

pub fn contract_paths(root: &Path) -> Contract {
    let paths = contract_rows(root);
    let set = RegexSet::new(paths.iter().map(|c| c.re.as_str())).expect("valid patterns");
    Contract { paths, set }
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
    let mut add = |f: &str, p: &str| {
        *counts
            .entry((rel.to_owned(), f.to_owned(), p.to_owned()))
            .or_default() += 1;
    };
    let pats: &[(&str, Regex)] = match lang {
        Lang::Bash => &BASH,
        Lang::Nf => &NF,
        Lang::Rust => &RUST,
    };
    let own_step = script_step(rel);
    // cache_require lines by function, and the variables they name.
    let mut requires: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
    if lang == Lang::Bash {
        for (i, l) in lines.iter().enumerate() {
            if l.contains("cache_require") && !is_comment(lang, l) {
                requires.entry(funcs[i].as_str()).or_default().push(l);
            }
        }
    }
    let all_requires: Vec<&str> = requires.values().flatten().copied().collect();
    // The contract paths a cache_require covers: spelled in it, or assigned
    // to a variable it names.
    let mut required: BTreeSet<usize> = BTreeSet::new();
    for l in &all_requires {
        required.extend(contract.set.matches(l).iter());
        for v in VAR_REF.captures_iter(l) {
            for m in lines.iter().filter(|m| !is_comment(lang, m)) {
                if ASSIGN.captures(m).is_some_and(|a| a[1] == v[1]) {
                    required.extend(contract.set.matches(m).iter());
                }
            }
        }
    }
    for (i, line) in lines.iter().enumerate() {
        if is_comment(lang, line) {
            continue;
        }
        let f = &funcs[i];
        for (name, r) in pats {
            if r.is_match(line) {
                add(f, name);
            }
        }
        if lang == Lang::Rust
            && rel.starts_with("rust/crates/og-setup/")
            && RUST_MARKER.is_match(line)
        {
            add(f, "marker");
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
            lines[i + 1..]
                .iter()
                .take(6)
                .take_while(|l| {
                    !matches!(l.trim(), "fi" | "else") && !l.trim().starts_with("elif ")
                })
                .copied()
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
                add(f, "have-output-gate");
            }
        } else if HAVE_OUTPUT_IF.is_match(line) {
            if exits0(&branch()) {
                add(f, "have-output-skip");
            }
        } else if (PRESENCE_IF.is_match(line) && exits0(&branch())) || PRESENCE_EXIT.is_match(line)
        {
            add(f, "presence-skip");
        }
        if line.contains("cache_require") {
            continue;
        }
        for k in contract.set.matches(line).iter() {
            let c = &contract.paths[k];
            if own_step.as_deref() == Some(c.step.as_str()) {
                continue;
            }
            // A read is covered only by a cache_require of its own path,
            // never by one of another path in the same function.
            let satisfied = required.contains(&k)
                || ASSIGN.captures(line).is_some_and(|m| {
                    let v = re(&format!(r#"\$\{{?{}\}}?\b"#, regex::escape(&m[1])));
                    all_requires.iter().any(|l| v.is_match(l))
                });
            if !satisfied {
                add(f, &format!("contract-read:{}", c.step));
            }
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

/// A baseline or allowlist: (file, function, pattern) → count.
pub fn read_table(text: &str) -> Result<Counts, String> {
    let mut out = Counts::new();
    for (n, line) in text.lines().enumerate() {
        if line.starts_with('#') || line.trim().is_empty() || line.starts_with("file\t") {
            continue;
        }
        let c: Vec<&str> = line.split('\t').collect();
        let count = c.get(3).and_then(|v| v.parse::<usize>().ok());
        match (c.len() >= 4, count) {
            (true, Some(k)) if k > 0 => {
                if c.len() >= 5 && c[4].trim().is_empty() {
                    return Err(format!("line {}: an allowlist row needs a reason", n + 1));
                }
                let key = (c[0].to_owned(), c[1].to_owned(), c[2].to_owned());
                if out.insert(key, k).is_some() {
                    return Err(format!("line {}: the row is listed twice", n + 1));
                }
            }
            _ => {
                return Err(format!(
                    "line {}: not file, function, pattern, count",
                    n + 1
                ));
            }
        }
    }
    Ok(out)
}

fn read_file_table(path: &Path) -> Result<Counts, String> {
    match fs::read_to_string(path) {
        Ok(t) => read_table(&t).map_err(|e| format!("{}: {e}", path.display())),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Counts::new()),
        Err(e) => Err(format!("{}: {e}", path.display())),
    }
}

/// Every difference between the sites found and the baseline plus allowlist,
/// for the files in `only` (all when None).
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
        if only.is_some_and(|o| !o.contains(&k.0)) {
            continue;
        }
        let (f, b, a) = (
            found.get(k).copied().unwrap_or(0),
            baseline.get(k).copied().unwrap_or(0),
            allow.get(k).copied().unwrap_or(0),
        );
        let (file, func, pat) = k;
        if f > b + a {
            out.push(format!(
                "{file}: {func}: {pat}: {f} site(s), {} known. Reuse through og cache (docs/design/cache-keys.md), or list a site that only checks a tool finished in {ALLOW} with a reason.",
                b + a
            ));
        } else if f < b + a {
            let table = if b > 0 { BASELINE } else { ALLOW };
            out.push(format!(
                "{file}: {func}: {pat}: {f} site(s) now, {} listed. Lower or remove the row in {table} (og dev reuse check --write-baseline).",
                b + a
            ));
        }
    }
    out
}

fn baseline_text(found: &Counts, allow: &Counts) -> String {
    let mut s = String::from(
        "# tests/reuse-baseline.tsv: the reuse sites that do not go through og cache yet\n\
         # (og dev reuse check, docs/design/cache-keys.md). Each rollout pull request removes\n\
         # its own rows; the list only shrinks. Rewrite it with og dev reuse check --write-baseline.\n\
         file\tfunction\tpattern\tcount\n",
    );
    for (k, f) in found {
        let n = f.saturating_sub(allow.get(k).copied().unwrap_or(0));
        if n > 0 {
            s.push_str(&format!("{}\t{}\t{}\t{n}\n", k.0, k.1, k.2));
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
        if let Some(n) = recipe_of(&text).filter(|n| *n > 1) {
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

/// A message to the terminal or log: an `echo` or `printf` with no
/// redirection into a file and no pipe outside quotes.
fn is_message(t: &str) -> bool {
    // `printf -v VAR` sets a variable; it prints nothing.
    if !(t == "echo" || t.starts_with("echo ") || t.starts_with("printf "))
        || t.starts_with("printf -v")
    {
        return false;
    }
    let t = ["1>&2", ">&2", "2>&1", "> /dev/stderr", ">/dev/stderr"]
        .iter()
        .fold(t.to_owned(), |s, r| s.replace(r, ""));
    let (mut sq, mut dq, mut esc) = (false, false, false);
    for c in t.chars() {
        if esc {
            esc = false;
            continue;
        }
        match c {
            '\\' if !sq => esc = true,
            '\'' if !dq => sq = !sq,
            '"' if !sq => dq = !dq,
            '>' | '|' if !sq && !dq => return false,
            _ => {}
        }
    }
    true
}

/// The lines of a step or library that can change its output: no blank
/// line, comment, message or `CACHE_RECIPE=` line.
pub fn significant(text: &str) -> Vec<String> {
    text.lines()
        .map(str::trim)
        .filter(|t| !t.is_empty() && !t.starts_with('#') && !is_message(t))
        .filter(|t| !t.starts_with("CACHE_RECIPE="))
        .map(str::to_owned)
        .collect()
}

fn recipe_of(text: &str) -> Option<u64> {
    text.lines()
        .find_map(|l| l.trim().strip_prefix("CACHE_RECIPE="))
        .and_then(|v| v.trim_matches(|c| c == '"' || c == '\'').parse().ok())
}

/// A library's functions (name → significant body lines) and its top-level lines.
fn lib_parts(text: &str) -> (BTreeMap<String, Vec<String>>, Vec<String>) {
    let lines: Vec<&str> = text.lines().collect();
    let funcs = functions(Lang::Bash, &lines);
    let mut by: BTreeMap<String, String> = BTreeMap::new();
    for (l, f) in lines.iter().zip(&funcs) {
        let e = by.entry(f.clone()).or_default();
        e.push_str(l);
        e.push('\n');
    }
    let top = by
        .remove("main")
        .map(|t| significant(&t))
        .unwrap_or_default();
    (
        by.into_iter().map(|(k, v)| (k, significant(&v))).collect(),
        top,
    )
}

static WORD: LazyLock<Regex> = LazyLock::new(|| re(r"[A-Za-z_][A-Za-z0-9_]*"));
static SOURCES: LazyLock<Regex> = LazyLock::new(|| re(r"lib/([A-Za-z0-9_-]+\.sh)"));
/// A helper a step or library function names: an awk program in
/// scripts/lib or a file in bin/ (not og, whose code its version covers).
static HELPERS: LazyLock<Regex> =
    LazyLock::new(|| re(r"\b(scripts/lib/[A-Za-z0-9_.-]+\.awk|bin/[A-Za-z0-9_.-]+)"));

/// Each step whose code changed since `base` without a raised CACHE_RECIPE
/// and without a `Cache-Recipe: same` trailer.
pub fn recipe_check(root: &Path, base: &str) -> Result<Vec<String>, String> {
    let log = git(root, &["log", "--format=%B", &format!("{base}..HEAD")])?;
    let trailer = re(r"(?m)^Cache-Recipe:\s*same\s+(\S+)\s+\((.*\S.*)\)\s*$");
    let same: BTreeSet<String> = trailer
        .captures_iter(&log)
        .map(|m| m[1].to_owned())
        .collect();
    if same.contains("all") {
        return Ok(Vec::new());
    }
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
                (Some(a), Some(b)) => significant(&a) != significant(&b),
                _ => true,
            }
        })
    };
    // Library functions and top-level lines, now and at base.
    let mut changed_fns = BTreeSet::new();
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
    for lib in &libs {
        let rel = format!("scripts/lib/{lib}");
        let now = lib_parts(&fs::read_to_string(root.join(&rel)).unwrap_or_default());
        let then = lib_parts(&at(root, base, &rel).unwrap_or_default());
        for (name, body) in &now.0 {
            if then.0.get(name) != Some(body) {
                changed_fns.insert(name.clone());
            }
            all_fns.insert(name.clone(), body.clone());
        }
        for name in then.0.keys() {
            if !now.0.contains_key(name) {
                changed_fns.insert(name.clone());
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
    let mut steps: Vec<String> = files(root)
        .into_iter()
        .filter(|f| script_step(f).is_some())
        .collect();
    steps.sort();
    for rel in steps {
        let now = fs::read_to_string(root.join(&rel)).unwrap_or_default();
        let (Some(n_now), Some(then)) = (recipe_of(&now), at(root, base, &rel)) else {
            continue;
        };
        let Some(n_then) = recipe_of(&then) else {
            continue; // the step takes up receipts in this change
        };
        if n_now > n_then {
            continue;
        }
        let step = script_step(&rel).unwrap_or_default();
        let name = rel.trim_start_matches("scripts/").to_owned();
        if same.contains(&step) || same.contains(&name) {
            continue;
        }
        let mut why = Vec::new();
        if significant(&now) != significant(&then) {
            why.push("its command lines changed".to_owned());
        }
        // The library functions it calls, directly or through each other.
        let mut called = BTreeSet::new();
        let mut todo: Vec<String> = significant(&now)
            .iter()
            .flat_map(|l| {
                WORD.find_iter(l)
                    .map(|m| m.as_str().to_owned())
                    .collect::<Vec<_>>()
            })
            .filter(|w| all_fns.contains_key(w))
            .collect();
        while let Some(f) = todo.pop() {
            if called.insert(f.clone()) {
                for l in all_fns.get(&f).into_iter().flatten() {
                    todo.extend(
                        WORD.find_iter(l)
                            .map(|m| m.as_str().to_owned())
                            .filter(|w| all_fns.contains_key(w)),
                    );
                }
            }
        }
        let hit: Vec<_> = called.intersection(&changed_fns).cloned().collect();
        if !hit.is_empty() {
            why.push(format!(
                "library function(s) it calls changed: {}",
                hit.join(", ")
            ));
        }
        // The helpers it names, itself or in a library function it calls.
        let mut text_of = significant(&now);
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
            why.push(format!("helper(s) it runs changed: {}", changed.join(", ")));
        }
        let tops: Vec<_> = sourced(&now).intersection(&changed_top).cloned().collect();
        if !tops.is_empty() {
            why.push(format!("top-level code of {} changed", tops.join(", ")));
        }
        if !why.is_empty() {
            problems.push(format!(
                "{rel}: {} since {base}, but CACHE_RECIPE stays {n_now}. Raise it when the output can change; when it cannot, add the commit trailer \"Cache-Recipe: same {step} (<why the output cannot change>)\".",
                why.join("; ")
            ));
        }
    }
    Ok(problems)
}

/// The listed cases of the design note, each as the code that had it: the
/// file it goes in, the text planted at its end, and the pattern that must
/// catch it.
pub const PLANTED: [(&str, &str, &str, &str); 5] = [
    (
        "1 (precheck links the user's index)",
        "modules/local/vcf_precheck/main.nf",
        "process PLANTED_CASE_1 {\n    script:\n    \"\"\"\n    if [ ! -e \"checked/${vcf.name}\" ]; then\n        ln -s \"\\$PWD/${vcf}\" \"checked/${vcf.name}\"\n        ln -s \"\\$PWD/${vcf_index}\" \"checked/${vcf.name}.${index_type}\"\n    fi\n    \"\"\"\n}\n",
        "index-link",
    ),
    (
        "2 (ClinVar screen reuses a newer normalised copy)",
        "modules/local/clinvar_screen/main.nf",
        "process PLANTED_CASE_2 {\n    script:\n    \"\"\"\n    SRC=\\$(readlink -f ${clinvar})\n    NORM_BESIDE=\"\\${SRC%.vcf.gz}.norm.vcf.gz\"\n    if [ -f \"\\${NORM_BESIDE}\" ] && [ \"\\${NORM_BESIDE}\" -nt \"\\${SRC}\" ]; then\n        CLINVAR_NORM=\"\\${NORM_BESIDE}\"\n    fi\n    \"\"\"\n}\n",
        "readlink-f",
    ),
    (
        "3 (step 07 passes step 36's outside calls when not empty)",
        "scripts/07-pharmacogenomics.sh",
        "planted_case_3() {\n  OUTSIDE=\"${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv\"\n  if [ -s \"$OUTSIDE\" ]; then\n    PO_ARGS+=(-po \"/genome/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv\")\n  fi\n}\n",
        "contract-read:36",
    ),
    (
        "4 (step 39 reads a partner's ClinVar hits when they exist)",
        "scripts/39-couple.sh",
        "planted_case_4() {\n  for kind in \"clinvar:clinvar/${s}_clinvar_hits.vcf:06\"; do\n    IFS=: read -r k rel step <<< \"$kind\"\n    if [ -f \"${GENOME_DIR}/${s}/${rel}\" ]; then ARGS+=(\"--${k}\" \"${s}=/genome/${s}/${rel}\"); fi\n  done\n}\n",
        "contract-read:06",
    ),
    (
        "5 (step 29 keys reuse on a panel's presence)",
        "scripts/29-mutect2-somatic.sh",
        "planted_case_5() {\n  RUN_KEY=\"INTERVALS=${INTERVALS} panel_of_normals=${HAVE_PON}\"\n  if have_output \"$FINAL_OUTPUT\" && [ -f \"$RUN_FILE\" ] && [ \"$(cat \"$RUN_FILE\")\" = \"$RUN_KEY\" ]; then\n    echo \"Output already exists: ${FINAL_OUTPUT}\"\n    exit 0\n  fi\n}\n",
        "have-output-skip",
    ),
];

/// The sites of `rel` (the file at `root`, with `extra` at its end) that
/// the baseline and allowlist at `root` do not cover.
pub fn check_file(root: &Path, rel: &str, extra: &str) -> Result<Vec<String>, String> {
    let mut text = fs::read_to_string(root.join(rel)).map_err(|e| format!("{rel}: {e}"))?;
    if !text.ends_with('\n') {
        text.push('\n');
    }
    text.push_str(extra);
    let mut found = Counts::new();
    scan_text(rel, &text, &contract_paths(root), &mut found);
    let only: BTreeSet<String> = [rel.to_owned()].into();
    Ok(compare(
        &found,
        &read_file_table(&root.join(BASELINE))?,
        &read_file_table(&root.join(ALLOW))?,
        Some(&only),
    ))
}

/// Plants each listed case in a copy of its file: the check must catch it,
/// by the case's pattern, and must pass the same file unplanted.
pub fn self_test(root: &Path) -> Vec<String> {
    let mut out = Vec::new();
    for (case, rel, extra, pat) in PLANTED {
        match (check_file(root, rel, ""), check_file(root, rel, extra)) {
            (Ok(clean), Ok(planted)) => {
                if !clean.is_empty() {
                    out.push(format!(
                        "case {case}: {rel} fails the check before the plant: {}",
                        clean.join(" | ")
                    ));
                } else if !planted.iter().any(|p| p.contains(&format!(": {pat}: "))) {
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
    let allow = match read_file_table(&root.join(ALLOW)) {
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
    let baseline = match read_file_table(&root.join(BASELINE)) {
        Ok(b) => b,
        Err(e) => {
            let _ = writeln!(out, "FAIL: {e}");
            return 1;
        }
    };
    let mut problems = compare(&found, &baseline, &allow, None);
    problems.extend(recipe_table_problems(&root));
    if let Some(base) = &base {
        if let Some(old) = at(&root, base, BASELINE) {
            match read_table(&old) {
                Ok(old) => {
                    for (k, n) in &baseline {
                        let was = old.get(k).copied().unwrap_or(0);
                        if *n > was {
                            problems.push(format!(
                                "{BASELINE}: {} {} {} grew from {was} to {n} since {base}; the baseline only shrinks. Reuse through og cache, or list a site that only checks a tool finished in {ALLOW} with a reason.",
                                k.0, k.1, k.2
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
        let good = format!("{bad}cache_require outside_calls \"$OUTSIDE\"\n");
        let mut n = Counts::new();
        scan_text("scripts/07-pharmacogenomics.sh", &good, &c, &mut n);
        assert!(n.is_empty(), "{n:?}");
        // The producing step itself writes the path.
        let mut n = Counts::new();
        scan_text("scripts/36-pgx-consensus.sh", bad, &c, &mut n);
        assert!(n.is_empty(), "{n:?}");
    }

    #[test]
    fn a_table_row_needs_a_count_and_an_allow_row_a_reason() {
        assert!(read_table("file\tfunction\tpattern\tcount\na\tb\tc\t2\n").is_ok());
        assert!(read_table("a\tb\tc\tx\n").is_err());
        assert!(read_table("a\tb\tc\t1\t \n").is_err());
        assert!(read_table("a\tb\tc\t1\na\tb\tc\t1\n").is_err());
    }

    #[test]
    fn the_baseline_only_matches_exact_counts() {
        let k = ("f".to_owned(), "main".to_owned(), "nt".to_owned());
        let found: Counts = [(k.clone(), 2)].into();
        let one: Counts = [(k.clone(), 1)].into();
        let three: Counts = [(k.clone(), 3)].into();
        assert!(compare(&found, &found, &Counts::new(), None).is_empty());
        assert!(compare(&found, &one, &Counts::new(), None)[0].contains("1 known"));
        assert!(compare(&found, &three, &Counts::new(), None)[0].contains("Lower or remove"));
        assert!(compare(&found, &one, &one, None).is_empty());
    }
}
