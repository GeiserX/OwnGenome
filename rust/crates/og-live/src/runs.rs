//! The runs the live site knows, and the files of a run folder a browser
//! may fetch.
//!
//! A run is a folder under the root that holds `logs/run_status.tsv`,
//! `nextflow/` or `run_manifest.tsv` (a person's run), a run known only
//! from its stored messages, or a family folder (`og live family`). A folder
//! that cannot be listed or entered is no run, also when its messages are
//! stored. Who is a child ([`child_of`]) is computed from the families' files
//! on each request, failing closed while a family cannot be read.
//!
//! A run folder serves only what its report links to by a relative href,
//! the files a plugin names ([`crate::plugins::RUN_GLOBS`]), and the one
//! HTML file of a folder the report links (CPSR's report in `cpsr/`).
//! Nothing that resolves out of the run folder or the root is served.

use crate::family::{Families, inside, realpath};
use crate::state::get;
use crate::static_files::{normpath, unescape};
use og_summary::publication::{Publication, SNAPSHOT};
use og_summary::secondary_findings::{ANNOTSV_SPANS_MARKER, REPORT_MARKER};
use pycompat::json::Value;
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::{self, ErrorKind};
use std::path::{Path, PathBuf};

/// A run name, as `validate_sample` in `scripts/lib/common.sh` takes it: a
/// letter or digit, then letters, digits, `.`, `_` and `-`.
pub fn valid_run(name: &str) -> bool {
    crate::family::valid_name(name)
}

/// One run the site knows.
#[derive(Debug, Clone, PartialEq)]
pub struct Run {
    pub name: String,
    /// Its folder under the root; `None` for a run known from its messages
    /// alone.
    pub dir: Option<PathBuf>,
    /// `sample` or `family`.
    pub kind: String,
    /// A family's members (`[{sample, father, mother, ...}]`), as
    /// `og live family families` lists them.
    pub members: Vec<Value>,
    /// A family whose page cannot be built from its folder.
    pub unreadable: bool,
}

impl Run {
    /// The folder the run's files are read from: its own, else the one it
    /// would have under the root.
    pub fn folder(&self, root: &Path) -> PathBuf {
        self.dir.clone().unwrap_or_else(|| root.join(&self.name))
    }

    pub fn is_family(&self) -> bool {
        self.kind == "family"
    }
}

fn truthy(v: Option<&Value>) -> bool {
    v.is_some_and(pycompat::value::truthy)
}

/// Whether run `name`'s pages treat it as a child: a run that any readable
/// family lists with a father or a mother is a child, whatever the other
/// families say. While a family cannot be read, a run it might list is
/// treated as a child too (fail closed): every run while its members cannot
/// be read (an empty member list), and the members it lists while another
/// of its files cannot be read (`unreadable`).
pub fn child_of<'a>(families: impl IntoIterator<Item = &'a Value>, name: &str) -> bool {
    let families: Vec<&Value> = families.into_iter().collect();
    let listed = |f: &Value| -> Vec<Value> {
        match get(f, "members") {
            Some(Value::Array(ms)) => ms
                .iter()
                .filter(|m| matches!(get(m, "sample"), Some(Value::Str(s)) if s == name))
                .cloned()
                .collect(),
            _ => Vec::new(),
        }
    };
    let members_empty = |f: &Value| !truthy(get(f, "members"));
    if families.iter().any(|f| {
        listed(f)
            .iter()
            .any(|m| truthy(get(m, "father")) || truthy(get(m, "mother")))
    }) {
        return true;
    }
    families
        .iter()
        .any(|f| members_empty(f) || (truthy(get(f, "unreadable")) && !listed(f).is_empty()))
}

/// Whether the folder `name` under `root` holds a person's run; an error when
/// this cannot be told now.
pub(crate) fn is_run(root: &Path, name: &str) -> io::Result<bool> {
    let d = root.join(name);
    let there = |p: &Path| match fs::metadata(p) {
        Ok(m) => Ok(Some(m)),
        Err(e) if matches!(e.kind(), ErrorKind::NotFound | ErrorKind::NotADirectory) => Ok(None),
        Err(e) => Err(e),
    };
    if !valid_run(name) || !there(&d)?.is_some_and(|m| m.is_dir()) || !inside(&d, root) {
        return Ok(false);
    }
    let mut untold = None;
    for marker in [
        SNAPSHOT,
        "logs/run_status.tsv",
        "nextflow",
        "run_manifest.tsv",
    ] {
        match there(&d.join(marker)) {
            Ok(Some(_)) => return Ok(true),
            Ok(None) => {}
            Err(e) => untold = Some(e),
        }
    }
    untold.map_or(Ok(false), Err)
}

/// The runs under `root`, by name: the person runs' folders, then the runs
/// known from `known` (their stored messages), then the family folders, all
/// from the one walk that found `families`. The
/// folders that cannot be listed or entered are left out, and while `root`
/// cannot be listed to its end, so is every name that was not seen in it.
pub fn list(root: &Path, known: &[String], families: &Families) -> BTreeMap<String, Run> {
    let mut out = BTreeMap::new();
    for (n, d) in &families.folders {
        if is_run(root, n).unwrap_or(false) {
            out.insert(
                n.clone(),
                Run {
                    name: n.clone(),
                    dir: Some(d.clone()),
                    kind: "sample".into(),
                    members: Vec::new(),
                    unreadable: false,
                },
            );
        }
    }
    for n in known {
        out.entry(n.clone()).or_insert_with(|| Run {
            name: n.clone(),
            dir: None,
            kind: "sample".into(),
            members: Vec::new(),
            unreadable: false,
        });
    }
    out.retain(|name, _| !families.hides(name));
    for f in &families.open {
        let Some(Value::Str(name)) = get(f, "name") else {
            continue;
        };
        // Messages alone do not say what a run is: the family's folder does.
        if out.get(name).is_some_and(|r| r.dir.is_some()) {
            continue;
        }
        let dir = match get(f, "dir") {
            Some(Value::Str(d)) => Some(PathBuf::from(d)),
            _ => None,
        };
        let members = match get(f, "members") {
            Some(Value::Array(m)) => m.clone(),
            _ => Vec::new(),
        };
        out.insert(
            name.clone(),
            Run {
                name: name.clone(),
                dir,
                kind: match get(f, "kind") {
                    Some(Value::Str(k)) => k.clone(),
                    _ => "other".into(),
                },
                members,
                unreadable: truthy(get(f, "unreadable")),
            },
        );
    }
    out
}

/// The relative links of `<run>_report.html`: every `href="..."` up to a
/// `#` or `?`, unescaped and unquoted, that names no scheme, is not
/// absolute and does not leave the run folder.
pub fn report_links(html: &str) -> BTreeSet<String> {
    let mut out = BTreeSet::new();
    let mut rest = html;
    while let Some(i) = rest.find("href=\"") {
        rest = &rest[i + 6..];
        let end = rest.find(['"', '#', '?']).unwrap_or(rest.len());
        if end == 0 {
            continue;
        }
        let h = unescape(&rest[..end]);
        rest = &rest[end..];
        if has_scheme(&h) || h.starts_with('/') {
            continue;
        }
        let rel = normpath(&crate::viewer::unquote(&h));
        if !rel.starts_with("..") && rel != "." {
            out.insert(rel);
        }
    }
    out
}

/// `^[a-z][a-z0-9+.-]*:`, any case.
fn has_scheme(h: &str) -> bool {
    let b = h.as_bytes();
    if !b.first().is_some_and(u8::is_ascii_alphabetic) {
        return false;
    }
    for &c in &b[1..] {
        if c == b':' {
            return true;
        }
        if !(c.is_ascii_alphanumeric() || matches!(c, b'+' | b'.' | b'-')) {
            return false;
        }
    }
    false
}

/// The committed report, or the disk export for a run without a publication.
pub(crate) fn report_page<'a>(
    name: &str,
    dir: &Path,
    publication: Option<&'a Publication>,
) -> Option<Cow<'a, str>> {
    if let Some(saved) = publication {
        return saved.text("html").map(Cow::Borrowed);
    }
    let file = dir.join(format!("{name}_report.html"));
    (file.is_file() && inside(&file, dir))
        .then(|| fs::read(file).ok())
        .flatten()
        .map(|page| Cow::Owned(String::from_utf8_lossy(&page).into_owned()))
}

/// The relative paths linked from a run's available report.
pub fn run_files(name: &str, d: Option<&Path>) -> BTreeSet<String> {
    let Some(d) = d.filter(|d| inside(&d.join(SNAPSHOT), d)) else {
        return BTreeSet::new();
    };
    match Publication::read(d) {
        Ok(publication) => publication_files(name, d, publication.as_ref()),
        Err(_) => BTreeSet::new(),
    }
}

pub(crate) fn is_cpic_recommendations_rel(rel: &str) -> bool {
    rel.to_ascii_lowercase()
        .ends_with("_cpic_recommendations.txt")
}

pub(crate) fn is_pharmcat_html_rel(rel: &str) -> bool {
    let lower = rel.to_ascii_lowercase();
    lower == "pharmcat"
        || (lower.starts_with("pharmcat/") && lower.ends_with(".html"))
        || lower.ends_with(".report.html")
        || lower.ends_with("_pharmcat.html")
}

pub(crate) fn summary_for_pgx_gate<'a>(
    dir: &Path,
    publication: Option<&'a Publication>,
) -> Option<Cow<'a, Value>> {
    if let Some(saved) = publication {
        return saved.value("summary").map(Cow::Borrowed);
    }
    let path = dir.join("summary.json");
    if !path.is_file() || !inside(&path, dir) {
        return None;
    }
    let raw = fs::read_to_string(path).ok()?;
    pycompat::json::loads(&raw).ok().map(Cow::Owned)
}

fn dir_has_pgx_files(dir: &Path) -> bool {
    let any_matching = |sub: &str, matches: &dyn Fn(&str) -> bool| -> bool {
        let folder = dir.join(sub);
        if !folder.is_dir() || !inside(&folder, dir) {
            return false;
        }
        let Ok(rd) = fs::read_dir(&folder) else {
            return false;
        };
        rd.flatten().any(|entry| {
            let Ok(fname) = entry.file_name().into_string() else {
                return false;
            };
            if fname.starts_with('.') || !matches(&fname) {
                return false;
            }
            let p = entry.path();
            p.is_file() && inside(&p, dir)
        })
    };
    any_matching("pharmcat", &|f| {
        f.ends_with(".json") || f.ends_with(".html")
    }) || any_matching("vcf", &|f| {
        f.ends_with(".report.json")
            || f.ends_with(".report.html")
            || ((f.ends_with(".json") || f.ends_with(".html"))
                && f.to_ascii_lowercase().contains("pharmcat"))
    }) || any_matching("cpic", &|f| {
        f.ends_with("_phenotypes.tsv") || f.ends_with("_cpic_recommendations.txt")
    }) || any_matching("pypgx", &|f| f.ends_with("_pharmcat_comparison.tsv"))
}

pub(crate) fn run_has_pgx_content(
    _name: &str,
    dir: &Path,
    page: Option<&str>,
    publication: Option<&Publication>,
) -> bool {
    if summary_for_pgx_gate(dir, publication)
        .as_deref()
        .is_some_and(og_summary::pgx_holds::summary_mentions_pgx)
    {
        return true;
    }
    if dir_has_pgx_files(dir) {
        return true;
    }
    page.is_some_and(|html| {
        og_summary::pgx_holds::html_page_has_pgx_output(html)
            || report_links(html)
                .iter()
                .any(|rel| is_cpic_recommendations_rel(rel) || is_pharmcat_html_rel(rel))
    })
}

pub(crate) fn pgx_page_allowed(
    name: &str,
    dir: &Path,
    page: &str,
    publication: Option<&Publication>,
) -> bool {
    if !run_has_pgx_content(name, dir, Some(page), publication) {
        return true;
    }
    if !og_summary::pgx_holds::has_pgx_report_marker(page.as_bytes()) {
        return false;
    }
    let links = report_links(page);
    let has_pharmcat_link = links.iter().any(|rel| is_pharmcat_html_rel(rel));
    let has_cpic_link = links.iter().any(|rel| is_cpic_recommendations_rel(rel));
    if let Some(saved) = publication {
        let Some(summary) = saved.value("summary") else {
            return false;
        };
        if og_summary::pgx_holds::summary_has_unheld_unverified_pgx(summary) {
            return false;
        }
        if has_pharmcat_link && !og_summary::pgx_holds::pharmcat_html_allowed(summary) {
            return false;
        }
        if has_cpic_link && !og_summary::pgx_holds::cpic_undocumented_checked(summary) {
            return false;
        }
        return true;
    }
    if has_pharmcat_link || has_cpic_link {
        let summary = summary_for_pgx_gate(dir, None);
        if has_pharmcat_link
            && !summary
                .as_deref()
                .is_some_and(og_summary::pgx_holds::pharmcat_html_allowed)
        {
            return false;
        }
        if has_cpic_link
            && !summary
                .as_deref()
                .is_some_and(og_summary::pgx_holds::cpic_undocumented_checked)
        {
            return false;
        }
    }
    true
}

pub(crate) fn report_pending_reason(
    name: &str,
    dir: &Path,
    publication: Option<&Publication>,
) -> Option<&'static str> {
    let hide = !crate::state::secondary_findings_enabled(dir);
    if hide && !filtered_report_exists(name, dir, publication) {
        return Some(og_summary::secondary_findings::REPORT_PENDING);
    }
    if let Some(page) = report_page(name, dir, publication)
        && !pgx_page_allowed(name, dir, &page, publication)
    {
        return Some(og_summary::pgx_holds::PGX_REPORT_PENDING);
    }
    None
}

pub(crate) fn publication_files(
    name: &str,
    dir: &Path,
    publication: Option<&Publication>,
) -> BTreeSet<String> {
    let hide = !crate::state::secondary_findings_enabled(dir);
    let Some(page) = report_page(name, dir, publication).filter(|page| {
        (!hide || opted_out_report_allowed(page.as_bytes(), publication))
            && pgx_page_allowed(name, dir, page, publication)
    }) else {
        return BTreeSet::new();
    };
    let mut links = report_links(&page);
    if hide {
        links.retain(|rel| !og_summary::secondary_findings::raw_result(rel));
    }
    let summary = summary_for_pgx_gate(dir, publication);
    if !summary
        .as_deref()
        .is_some_and(og_summary::pgx_holds::cpic_undocumented_checked)
    {
        links.retain(|rel| !is_cpic_recommendations_rel(rel));
    }
    if !summary
        .as_deref()
        .is_some_and(og_summary::pgx_holds::pharmcat_html_allowed)
    {
        links.retain(|rel| !is_pharmcat_html_rel(rel));
    }
    links
}

/// Whether the browser may fetch `rel`: a report link, a file a plugin
/// names, or the one HTML file of a folder the report links.
pub(crate) fn file_allowed(run: &Run, root: &Path, rel: &str, files: &BTreeSet<String>) -> bool {
    if files.contains(rel)
        || crate::plugins::RUN_GLOBS
            .iter()
            .any(|g| pycompat::mtime::fnmatch(rel, g))
    {
        return true;
    }
    let (folder, base) = match rel.rsplit_once('/') {
        Some((f, b)) => (f, b),
        None => ("", rel),
    };
    !folder.is_empty() && sole_html(run, root, folder, files).as_deref() == Some(base)
}

/// The name of the only HTML file directly in a run folder the report
/// links, inside the run and the root; `None` when the folder is not
/// linked or holds none or several.
pub fn sole_html(run: &Run, root: &Path, folder: &str, files: &BTreeSet<String>) -> Option<String> {
    let d = run.dir.as_deref()?;
    if !files.contains(folder) {
        return None;
    }
    let p = d.join(folder);
    if !p.is_dir() {
        return None;
    }
    let top = realpath(d);
    let pages: Vec<String> = fs::read_dir(&p)
        .ok()?
        .filter_map(|e| e.ok()?.file_name().into_string().ok())
        .filter(|f| {
            let fp = p.join(f);
            f.to_lowercase().ends_with(".html")
                && fp.is_file()
                && inside(&fp, &top)
                && inside(&fp, root)
        })
        .collect();
    match pages.as_slice() {
        [one] => Some(one.clone()),
        _ => None,
    }
}

pub(crate) fn opted_out_report_allowed(page: &[u8], publication: Option<&Publication>) -> bool {
    let mut header = page.split(|&byte| byte == b'\n').take(12);
    header.clone().any(|line| line == REPORT_MARKER.as_bytes())
        && match publication {
            Some(saved) => !crate::state::published_annotsv_artifacts_stale(saved),
            None => header.any(|line| line == ANNOTSV_SPANS_MARKER.as_bytes()),
        }
}

pub(crate) fn filtered_report_exists(
    name: &str,
    dir: &Path,
    publication: Option<&Publication>,
) -> bool {
    use std::io::Read;

    if let Some(saved) = publication {
        return saved
            .text("html")
            .is_some_and(|page| opted_out_report_allowed(page.as_bytes(), publication));
    }

    let path = dir.join(format!("{name}_report.html"));
    let mut header = Vec::new();
    inside(&path, dir)
        && fs::File::open(path)
            .and_then(|file| file.take(1024).read_to_end(&mut header))
            .is_ok()
        && opted_out_report_allowed(&header, None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use indexmap::IndexMap;

    fn fam(members: &[(&str, &str, &str)], unreadable: bool) -> Value {
        let ms = members
            .iter()
            .map(|(s, f, m)| {
                let mut o = IndexMap::new();
                o.insert("sample".into(), Value::Str((*s).into()));
                o.insert("father".into(), Value::Str((*f).into()));
                o.insert("mother".into(), Value::Str((*m).into()));
                Value::Object(o)
            })
            .collect();
        let mut o = IndexMap::new();
        o.insert("members".into(), Value::Array(ms));
        o.insert("unreadable".into(), Value::Bool(unreadable));
        Value::Object(o)
    }

    #[test]
    fn who_is_a_child() {
        let a = fam(&[("kid", "dad", "mum"), ("dad", "", "")], false);
        let b = fam(&[("kid", "", "")], false);
        assert!(child_of(&[a.clone(), b.clone()], "kid"));
        assert!(child_of(&[b.clone(), a.clone()], "kid"));
        assert!(!child_of(std::slice::from_ref(&a), "dad"));
        assert!(!child_of(std::slice::from_ref(&a), "loner"));
        // A family whose members cannot be read closes everyone.
        assert!(child_of(&[a.clone(), fam(&[], false)], "loner"));
        // One that lists the run but cannot be read closes it alone.
        let c = fam(&[("dad", "", "")], true);
        assert!(child_of(std::slice::from_ref(&c), "dad") && !child_of(&[c], "loner"));
    }

    #[test]
    fn report_links_relative_only() {
        let html = r##"<a href="clinvar/hits.tsv">x</a><a href="#top">t</a><a href="https://x.org/a">o</a>
<a href="/abs">a</a><a href="cpsr/">c</a><a href="a%20b.txt?x=1">q</a><a href="../out">u</a>
<a href="x&amp;y.tsv">e</a><a href="mailto:a@b">m</a><a href=".">d</a>"##;
        let got: Vec<String> = report_links(html).into_iter().collect();
        assert_eq!(got, ["a b.txt", "clinvar/hits.tsv", "cpsr", "x&y.tsv"]);
    }

    #[test]
    fn dir_has_pgx_files_matches_expected_artifact_families_and_ignores_unrelated() {
        let base = std::env::temp_dir().join(format!("og-live-pgx-disk-{}", std::process::id()));
        let _ = fs::remove_dir_all(&base);
        let check = |tag: &str, rel: &str| {
            let d = base.join(tag);
            let p = d.join(rel);
            fs::create_dir_all(p.parent().unwrap()).unwrap();
            fs::write(&p, b"x").unwrap();
            dir_has_pgx_files(&d)
        };
        for (tag, rel) in [
            ("pc-json", "pharmcat/S.report.json"),
            ("pc-html", "pharmcat/alt.report.html"),
            ("vcf-alt-json", "vcf/alternate.report.json"),
            ("vcf-alt-html", "vcf/alternate.report.html"),
            ("vcf-pc-json", "vcf/sample_pharmcat.json"),
            ("vcf-pc-html", "vcf/sample_pharmcat.html"),
            ("cpic-phen", "cpic/S_phenotypes.tsv"),
            ("cpic-rec", "cpic/S_cpic_recommendations.txt"),
            ("pypgx-comp", "pypgx/S_pharmcat_comparison.tsv"),
        ] {
            assert!(check(tag, rel), "{tag} ({rel}) must be detected as PGx");
        }
        for (tag, rel) in [
            ("cpic-ds", "cpic/.DS_Store"),
            ("pc-ds", "pharmcat/.DS_Store"),
            ("vcf-plain", "vcf/S.vcf.gz"),
            ("pypgx-summary", "pypgx/S_pypgx_summary.tsv"),
            ("cpic-other", "cpic/notes.txt"),
        ] {
            assert!(!check(tag, rel), "{tag} ({rel}) must NOT trigger PGx gate");
        }
        let _ = fs::remove_dir_all(&base);
    }
}
