//! `og dev site-check SITE [ZENSICAL_TOML]`: the post-build check of the
//! Zensical docs site, for the rules `zensical build --strict` does not
//! enforce. It replaces `.github/scripts/site-check.py` with the same checks
//! and the same ERROR lines.
//!
//! Run it from the repository root (the Docs workflow does): the config is
//! read from `./zensical.toml` unless its path is given. No config file is
//! an error, never a skipped pass.
//!
//! Exit 1 on any of these, each printed as one `ERROR` line:
//! - a link or image whose target is not in the built site: a nav entry
//!   whose page does not exist, a missing image, any other dangling href or
//!   src, in any quoting and with HTML entities decoded. A full URL into the
//!   site itself (`https://geiserx.github.io/<repo>/...`) is checked the same
//!   way. A redirect stub's own links (canonical and body) are checked too;
//! - a link whose `#fragment` is not an id on the target page, including
//!   links that come in through a snippet include;
//! - an href ending in `.md` in a page body: a correct page link is
//!   rewritten to a directory URL, so a `.md` left in the HTML is a raw-HTML
//!   or unprocessed link;
//! - a root-absolute link (`/getting-started/`) outside the site's own path
//!   prefix. The prefix comes from `site_url`, else the home page's canonical
//!   link; with neither, that is an error rather than a check that cannot
//!   fire;
//! - a page that no navigation entry links to (a stray page);
//! - a `.py`, `.pyc` or `__pycache__` entry in the site;
//! - an awesome list's count token left in a page (`<!-- n:proyectos -->`,
//!   `n:categorias`, `n:retirados`);
//! - a raw `<title>`, or an unclosed `<textarea>`, `<xmp>`, `<noembed>`,
//!   `<noframes>` (a self-closed `<textarea/>` counts as unclosed: HTML
//!   ignores that slash), or any `<plaintext>`, in a page's article outside
//!   inline SVG and MathML: a browser shows nothing after it;
//! - a "Copy as Markdown" button (`data-md-copy-url`) whose Markdown copy
//!   does not exist in the site;
//! - a link that cannot be resolved to a file (a `%00` in its path);
//! - an `index.html` that is not a content page (no `md-content` block, or
//!   a redirect stub);
//! - a `site_url`, or the canonical link standing in for it, that is not an
//!   absolute http(s) URL.
//!
//! And, from `zensical.toml` (Zensical drops what it does not know without
//! a word):
//! - a plugin name Zensical 0.1.0 does not know;
//! - a theme feature name the Zensical UI 0.0.41 does not know;
//! - `theme.variant` other than `modern` or `classic`, and a modern config
//!   whose `index.html` does not load the modern stylesheet;
//! - a `redirect_maps` entry whose stub was not written, a `redirect_maps`
//!   that is not a table, and `theme.features` that is not a list of
//!   strings;
//! - an enabled llmstxt plugin with no `site/llms.txt`, or
//!   `content.action.copy` in the features with a page that carries no copy
//!   button.
//!
//! Plugins are read in every form Zensical accepts (a table, or a list of
//! names and one-entry tables; `material/redirects` is `redirects`), and a
//! plugin with `enabled = false` is off. With directory URLs off (the offline
//! plugin turns them off) every `.html` file is a page.
//!
//! The HTML is read the way Python's `html.parser` (3.14) reads it: any
//! quoting, entities decoded in attribute values, nothing taken from
//! `<script>`/`<style>` text or comments. Numeric character references are
//! all decoded; of the named ones, only `&amp;`, `&lt;`, `&gt;`, `&quot;`,
//! `&apos;` and `&nbsp;` are, the ones a Markdown build writes. Any other
//! named reference stays as written, so a link or id that holds one is
//! reported, never passed in silence.

use indexmap::IndexMap;
use pycompat::json::Value;
use pycompat::text::{lower, strip};
use regex::Regex;
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::path::{Component, Path, PathBuf};
use std::rc::Rc;
use std::sync::LazyLock;

mod html;
mod toml;
mod url;

use html::Page;
pub(crate) use url::url_authority_end;
use url::{unquote, url_path, urlparse};

const USAGE: &str = "usage: og dev site-check [--skip-dir DIR]... SITE_DIR [ZENSICAL_TOML]";

/// Tags whose raw use in an article hides the rest of the page.
const SWALLOW: [&str; 6] = [
    "title",
    "textarea",
    "xmp",
    "plaintext",
    "noembed",
    "noframes",
];
/// HTML ignores the slash in `<x/>` except on these and in SVG/MathML:
/// `<textarea/>` opens a textarea.
const VOID: [&str; 14] = [
    "area", "base", "br", "col", "embed", "hr", "img", "input", "link", "meta", "param", "source",
    "track", "wbr",
];
/// The names of an awesome list's count tokens.
const TOKENS: [&str; 3] = ["n:proyectos", "n:categorias", "n:retirados"];
/// The `<title>` of a Zensical redirect stub.
const STUB: &str = "Redirecting...";

/// Keys of `_PLUGIN_UNSUPPORTED_OPTIONS` in zensical/config.py (0.1.0): every
/// other name is dropped by Zensical without a message.
const KNOWN_PLUGINS: [&str; 31] = [
    "api-autonav",
    "autorefs",
    "awesome-nav",
    "blog",
    "callouts",
    "exclude",
    "gh-admonitions",
    "glightbox",
    "include-markdown",
    "literate-nav",
    "llmstxt",
    "macros",
    "markdown-exec",
    "markdownextradata",
    "meta",
    "mike",
    "minify",
    "mkdocs-audio",
    "mkdocs-autoapi",
    "mkdocs-nav-weight",
    "mkdocs-video",
    "mkdocstrings",
    "offline",
    "optimize",
    "privacy",
    "redirects",
    "rss",
    "search",
    "social",
    "table-reader",
    "tags",
];

/// Feature names the shipped UI tests for (zensical_ui 0.0.41, read from its
/// templates and `bundle.*.min.js`). Regenerate after a bump with:
///   grep -rhoE '"[a-z]+(\.[a-z]+)+" in features' <site-packages>/zensical_ui/templates | sort -u
///   grep -oE '"(navigation|content|search|toc|header|announce)\.[a-z.]+"' .../bundle.*.min.js | sort -u
const KNOWN_FEATURES: [&str; 29] = [
    "announce.dismiss",
    "content.action.copy",
    "content.action.edit",
    "content.action.view",
    "content.code.annotate",
    "content.code.copy",
    "content.code.select",
    "content.footnote.tooltips",
    "content.lazy",
    "content.tabs.link",
    "content.tooltips",
    "header.autohide",
    "navigation.expand",
    "navigation.footer",
    "navigation.indexes",
    "navigation.instant",
    "navigation.instant.prefetch",
    "navigation.instant.preview",
    "navigation.instant.progress",
    "navigation.path",
    "navigation.prune",
    "navigation.sections",
    "navigation.tabs",
    "navigation.tabs.sticky",
    "navigation.top",
    "navigation.tracking",
    "search.highlight",
    "toc.follow",
    "toc.integrate",
];

/// `og dev site-check SITE [ZENSICAL_TOML]`: 0 when the site passes, 1 on
/// any ERROR line, 2 on a usage error.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if args.first().is_some_and(|a| a == "-h" || a == "--help") {
        let _ = writeln!(out, "{USAGE}");
        return 0;
    }
    let mut skip_dirs: Vec<PathBuf> = Vec::new();
    let mut pos: Vec<&str> = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        if a == "--skip-dir" {
            let Some(dir) = args.get(i + 1) else {
                let _ = writeln!(err, "{USAGE}");
                return 2;
            };
            let trimmed = dir.trim_matches('/');
            if trimmed.is_empty() || Path::new(trimmed).is_absolute() {
                let _ = writeln!(err, "{USAGE}");
                return 2;
            }
            skip_dirs.push(PathBuf::from(trimmed));
            i += 2;
            continue;
        }
        if a.starts_with('-') {
            let _ = writeln!(err, "{USAGE}");
            return 2;
        }
        pos.push(a);
        i += 1;
    }
    if pos.is_empty() || pos.len() > 2 {
        let _ = writeln!(err, "{USAGE}");
        return 2;
    }
    let config = pos.get(1).copied().unwrap_or("zensical.toml");
    check_with_skips(pos[0], config, &skip_dirs, out)
}

/// Runs every check over the built site and config, prints one ERROR line
/// each and the summary line; returns 1 if any check failed.
pub fn check(site_dir: &str, config_path: &str, out: &mut dyn Write) -> u8 {
    check_with_skips(site_dir, config_path, &[], out)
}

fn check_with_skips(
    site_dir: &str,
    config_path: &str,
    skip_dirs: &[PathBuf],
    out: &mut dyn Write,
) -> u8 {
    let site = resolve_path(Path::new(site_dir));
    let index = site.join("index.html");
    if !index.is_file() {
        let _ = writeln!(out, "ERROR {site_dir}: no index.html (did the build run?)");
        return 1;
    }
    let mut errors: HashSet<String> = HashSet::new();
    let cfg = read_config(Path::new(config_path), &mut errors);
    let plugins = plugin_table(cfg.get("plugins"), &mut errors);
    let theme = match cfg.get("theme") {
        Some(Value::Str(name)) => {
            let mut t = IndexMap::new();
            t.insert("name".to_owned(), Value::Str(name.clone()));
            t
        }
        Some(Value::Object(t)) => t.clone(),
        _ => IndexMap::new(),
    };
    // The offline plugin turns directory URLs off (zensical/config.py,
    // _apply_offline_plugin).
    let directory_urls = !matches!(cfg.get("use_directory_urls"), Some(Value::Bool(false)))
        && !plugin_on(&plugins, "offline");

    let mut pages_cache = Pages::default();
    let configured = cfg.get("site_url").filter(|v| truthy(v));
    let from_canonical = configured.is_none();
    let mut site_url = match configured {
        Some(v) => py_str(v),
        None => pages_cache
            .get(&index)
            .canonical
            .clone()
            .unwrap_or_default(),
    };
    let origin = match urlparse(&site_url).and_then(|u| u.port().map(|p| (u, p))) {
        Ok(found) => Some(found),
        Err(()) => {
            errors.insert(format!(
                "site_url {} is not a valid URL",
                repr_str(&site_url)
            ));
            site_url.clear();
            None
        }
    };
    let (origin, origin_port) = origin.unwrap_or_default();
    if !site_url.is_empty()
        && (!matches!(origin.scheme.as_str(), "http" | "https") || origin.hostname().is_none())
    {
        errors.insert(format!(
            "site_url {} is not an absolute http(s) URL",
            repr_str(&site_url)
        ));
    }
    let host = lower(&origin.hostname().unwrap_or_default());
    let mut prefix = unquote(&origin.path);
    if from_canonical && prefix.ends_with(".html") {
        // A canonical .../index.html: its directory.
        prefix = prefix
            .rsplit_once('/')
            .map_or(prefix.clone(), |(d, _)| d.to_owned());
    }
    if site_url.is_empty() {
        errors.insert(
            "no site_url in zensical.toml and no canonical link in index.html: the \
             root-absolute link check has no prefix to check against"
                .to_owned(),
        );
        prefix = "/".to_owned();
    }
    if !prefix.ends_with('/') {
        prefix.push('/');
    }
    let ctx = Ctx {
        site: site.clone(),
        host,
        origin_port,
        prefix: prefix.clone(),
    };

    for p in walk(&site) {
        let rel = p.strip_prefix(&site).unwrap_or(&p).to_path_buf();
        let suffix = py_suffix(&p);
        let cache_dir = rel.components().any(|c| c.as_os_str() == "__pycache__");
        if suffix == ".py" || suffix == ".pyc" || cache_dir {
            errors.insert(format!(
                "{}: source file published (add its directory to exclude_docs)",
                rel.display()
            ));
        }
    }

    let mut nav_targets: HashSet<PathBuf> = HashSet::new();
    let mut pages: Vec<PathBuf> = Vec::new();
    let features: Vec<String> = match theme.get("features").filter(|v| truthy(v)) {
        None => Vec::new(),
        Some(Value::Array(items)) if items.iter().all(|f| matches!(f, Value::Str(_))) => items
            .iter()
            .filter_map(|f| match f {
                Value::Str(s) => Some(s.clone()),
                _ => None,
            })
            .collect(),
        Some(other) => {
            errors.insert(format!(
                "zensical.toml: theme.features must be a list of strings, got {}",
                repr(other)
            ));
            Vec::new()
        }
    };
    let copy_on = features.iter().any(|f| f == "content.action.copy");
    let mut html_files: Vec<PathBuf> = walk(&site)
        .into_iter()
        .filter(|p| {
            !p.is_dir()
                && p.file_name()
                    .is_some_and(|n| n.to_string_lossy().ends_with(".html"))
        })
        .collect();
    html_files.sort();
    for page in html_files {
        let rel = page.strip_prefix(&site).unwrap_or(&page).to_path_buf();
        if skip_dirs.iter().any(|d| rel.starts_with(d)) {
            continue;
        }
        let rel_s = rel.display().to_string();
        let doc = pages_cache.get(&page);
        let named = if directory_urls {
            rel.file_name().is_some_and(|n| n == "index.html")
        } else {
            rel_s != "404.html"
        };
        let is_page = named && doc.content && !doc.stub;
        if is_page {
            pages.push(page.clone());
        }
        for tag in &doc.swallowed {
            errors.insert(format!(
                "{rel_s}: raw <{tag}> in the page body hides everything after it in a browser"
            ));
        }
        for tok in &doc.tokens {
            errors.insert(format!(
                "{rel_s}: build token {tok} was not filled in (extension not loaded?)"
            ));
        }
        for (tag, url, in_head) in &doc.urls {
            match ctx.resolve(&page, url) {
                Target::Outside => {}
                Target::Bad => {
                    errors.insert(format!("{rel_s}: {} is not a valid URL", repr_str(url)));
                }
                Target::Abs => {
                    errors.insert(format!("{rel_s}: absolute link {url} (outside {prefix})"));
                }
                Target::File(t) if !t.starts_with(&site) => {
                    // ../LICENSE from the top page: the file exists in the
                    // checkout, not on Pages.
                    errors.insert(format!(
                        "{rel_s}: {url} leaves the built site (resolves to {})",
                        t.display()
                    ));
                }
                Target::File(t) if !t.exists() => {
                    errors.insert(format!(
                        "{rel_s}: {url} -> missing {}",
                        t.strip_prefix(&site).unwrap_or(&t).display()
                    ));
                }
                Target::File(t) => {
                    // <head> holds <link rel="alternate" type="text/markdown"
                    // href="./index.md"> from the llmstxt plugin, a
                    // legitimate .md href; this rule reads the body only.
                    if !in_head && unquote(&url_path(url)).ends_with(".md") {
                        errors.insert(format!(
                            "{rel_s}: {url} links a Markdown source, not a page URL (raw HTML link?)"
                        ));
                    }
                    // A text directive (#id:~:text=...) is not part of the
                    // id; #top needs no id. A redirect stub's ids are not
                    // checked: the browser lands on the stub's target.
                    let fragment = urlparse(strip(url, None))
                        .map(|u| u.fragment)
                        .unwrap_or_default();
                    let fragment = unquote(&fragment);
                    let frag = fragment.split(":~:").next().unwrap_or_default();
                    if matches!(tag.as_str(), "a" | "area")
                        && !frag.is_empty()
                        && lower(frag) != "top"
                        && py_suffix(&t) == ".html"
                    {
                        let target = pages_cache.get(&t);
                        if !target.stub && !target.ids.contains(frag) {
                            errors.insert(format!(
                                "{rel_s}: {url} -> no id {} on {}",
                                repr_str(frag),
                                t.strip_prefix(&site).unwrap_or(&t).display()
                            ));
                        }
                    }
                }
            }
        }
        for url in &doc.copies {
            let fine = match ctx.resolve(&page, url) {
                Target::File(t) => t.starts_with(&site) && py_suffix(&t) == ".md" && t.is_file(),
                _ => false,
            };
            if !fine {
                errors.insert(format!(
                    "{rel_s}: Copy as Markdown points at {}, which is not a Markdown copy in the site (llmstxt sections?)",
                    repr_str(url)
                ));
            }
        }
        if is_page && copy_on && doc.copies.is_empty() {
            errors.insert(format!(
                "{rel_s}: content.action.copy is on but the page has no Copy as Markdown button"
            ));
        }
        for url in &doc.nav {
            if let Target::File(t) = ctx.resolve(&page, url) {
                nav_targets.insert(t);
            }
        }
    }

    if !pages.contains(&index) {
        errors.insert(
            "index.html is not a content page (no md-content block, or a redirect stub)".to_owned(),
        );
    }
    for page in &pages {
        if !nav_targets.contains(&resolve_path(page)) {
            errors.insert(format!(
                "{}: page is in no navigation entry (stray page)",
                page.strip_prefix(&site).unwrap_or(page).display()
            ));
        }
    }

    if !cfg.is_empty() {
        for name in plugins.keys() {
            if !KNOWN_PLUGINS.contains(&canonical_plugin(name)) {
                errors.insert(format!(
                    "zensical.toml: plugin {} is unknown to Zensical and silently ignored",
                    repr_str(name)
                ));
            }
        }
        for f in &features {
            if !KNOWN_FEATURES.contains(&f.as_str()) {
                errors.insert(format!(
                    "zensical.toml: feature {} is unknown to the Zensical UI and silently ignored",
                    repr_str(f)
                ));
            }
        }
        // Zensical's default (config.py, set_default).
        let modern = Value::Str("modern".to_owned());
        let variant = theme.get("variant").unwrap_or(&modern);
        let variant_name = match variant {
            Value::Str(s) if s == "modern" || s == "classic" => Some(s.as_str()),
            _ => None,
        };
        match variant_name {
            None => {
                errors.insert(format!(
                    "zensical.toml: theme.variant {} is not modern or classic (Zensical falls back to classic silently)",
                    repr(variant)
                ));
            }
            Some("modern")
                if !pages_cache
                    .get(&index)
                    .styles
                    .iter()
                    .any(|h| h.contains("assets/stylesheets/modern/")) =>
            {
                errors.insert(
                    "index.html does not load the modern stylesheet although theme.variant is modern"
                        .to_owned(),
                );
            }
            Some(_) => {}
        }
        let empty = Value::Object(IndexMap::new());
        let redirects = if plugin_on(&plugins, "redirects") {
            plugin_opts(&plugins, "redirects")
        } else {
            None
        };
        let maps = redirects
            .and_then(|r| r.get("redirect_maps"))
            .filter(|v| truthy(v))
            .unwrap_or(&empty);
        let maps = match maps {
            Value::Object(m) => m.clone(),
            other => {
                errors.insert(format!(
                    "zensical.toml: redirects redirect_maps must be a table, got {}",
                    repr(other)
                ));
                IndexMap::new()
            }
        };
        for src in maps.keys() {
            let trimmed = src.trim_start_matches('/');
            let mut s = trimmed.strip_suffix(".md").unwrap_or(trimmed).to_owned();
            // A README page is its folder's index: sub/README.md ->
            // sub/index.html in every mode.
            if s == "README" || s.ends_with("/README") {
                s.truncate(s.len() - "README".len());
                s.push_str("index");
            }
            let stub = if !directory_urls || s == "index" || s.ends_with("/index") {
                resolve_path(&site.join(format!("{s}.html")))
            } else {
                resolve_path(&site.join(&s).join("index.html"))
            };
            let shown = stub.strip_prefix(&site).unwrap_or(&stub).to_path_buf();
            if !stub.is_file() || !pages_cache.get(&stub).stub {
                errors.insert(format!(
                    "redirect_maps {}: no redirect stub at {}",
                    repr_str(src),
                    shown.display()
                ));
            }
        }
        if plugin_on(&plugins, "llmstxt") && !site.join("llms.txt").is_file() {
            errors.insert(
                "llmstxt plugin is configured but site/llms.txt was not written".to_owned(),
            );
        }
    }

    let mut sorted: Vec<String> = errors.into_iter().collect();
    sorted.sort();
    for e in &sorted {
        let _ = writeln!(out, "ERROR {e}");
    }
    let _ = writeln!(
        out,
        "site-check: {} pages, {} errors, prefix {prefix}",
        pages.len(),
        sorted.len()
    );
    u8::from(!sorted.is_empty())
}

/// Each file is parsed once: fragment checks read target pages again.
#[derive(Default)]
struct Pages(HashMap<PathBuf, Rc<Page>>);

impl Pages {
    fn get(&mut self, path: &Path) -> Rc<Page> {
        self.0
            .entry(path.to_path_buf())
            .or_insert_with(|| {
                // read_text(errors="replace") in text mode: newlines translated.
                let text = std::fs::read(path)
                    .map(|b| {
                        String::from_utf8_lossy(&b)
                            .replace("\r\n", "\n")
                            .replace('\r', "\n")
                    })
                    .unwrap_or_default();
                Rc::new(Page::parse(&text))
            })
            .clone()
    }
}

/// Where a URL lands.
enum Target {
    /// Outside this site (another host, mailto:, data:, another repo's site).
    Outside,
    /// A rooted path outside the site's prefix.
    Abs,
    /// A URL that cannot be parsed or resolved.
    Bad,
    /// The file the URL lands on, resolved.
    File(PathBuf),
}

struct Ctx {
    site: PathBuf,
    host: String,
    origin_port: Option<u16>,
    prefix: String,
}

impl Ctx {
    fn resolve(&self, page: &Path, url: &str) -> Target {
        let url = strip(url, None);
        let Ok(u) = urlparse(url) else {
            return Target::Bad;
        };
        let Ok(port) = u.port() else {
            return Target::Bad;
        };
        if !matches!(u.scheme.as_str(), "" | "http" | "https") {
            return Target::Outside; // mailto:, data:, javascript:
        }
        let path;
        if !u.netloc.is_empty() {
            // https://host/... or //host/...: in this site only on its own
            // host and prefix.
            let same_port =
                port.is_none() || port == self.origin_port || matches!(port, Some(80 | 443));
            if lower(&u.hostname().unwrap_or_default()) != self.host || !same_port {
                return Target::Outside;
            }
            let p = unquote(&u.path);
            path = if p.is_empty() { "/".to_owned() } else { p };
            if !path.starts_with(&self.prefix) && format!("{path}/") != self.prefix {
                // Another site on the same host (geiserx.github.io/<other repo>).
                return Target::Outside;
            }
        } else if !u.scheme.is_empty() {
            return Target::Outside;
        } else {
            path = unquote(&u.path);
            if path.is_empty() {
                return Target::File(page.to_path_buf()); // "", "#x", "?q#x": the page itself
            }
        }
        if path.contains('\0') {
            return Target::Bad;
        }
        let mut target = if path.starts_with('/') {
            if !path.starts_with(&self.prefix) && format!("{path}/") != self.prefix {
                return Target::Abs;
            }
            let rest = path.strip_prefix(&self.prefix).unwrap_or("");
            self.site.join(rest)
        } else {
            page.parent().unwrap_or(Path::new("/")).join(&path)
        };
        if path.ends_with('/') || target.is_dir() {
            target = target.join("index.html");
        }
        Target::File(resolve_path(&target))
    }
}

/// Python's `Path.resolve()` (strict=False): an absolute path with every
/// symlink followed and `.` and `..` removed; parts that do not exist are
/// kept as written.
fn resolve_path(p: &Path) -> PathBuf {
    let abs = if p.is_absolute() {
        p.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("/"))
            .join(p)
    };
    let mut queue: std::collections::VecDeque<std::ffi::OsString> =
        std::collections::VecDeque::new();
    let push_all = |queue: &mut std::collections::VecDeque<std::ffi::OsString>, p: &Path| {
        let parts: Vec<std::ffi::OsString> = p
            .components()
            .map(|c| match c {
                Component::RootDir => std::ffi::OsString::from("/"),
                other => other.as_os_str().to_owned(),
            })
            .collect();
        for part in parts.into_iter().rev() {
            queue.push_front(part);
        }
    };
    push_all(&mut queue, &abs);
    let mut out = PathBuf::from("/");
    let mut links = 0;
    while let Some(part) = queue.pop_front() {
        if part == "/" {
            out = PathBuf::from("/");
        } else if part == "." {
        } else if part == ".." {
            out.pop();
        } else {
            let candidate = out.join(&part);
            let is_link =
                std::fs::symlink_metadata(&candidate).is_ok_and(|m| m.file_type().is_symlink());
            if is_link && links < 40 {
                links += 1;
                match std::fs::read_link(&candidate) {
                    Ok(target) => push_all(&mut queue, &target),
                    Err(_) => out = candidate,
                }
            } else {
                out = candidate;
            }
        }
    }
    out
}

/// Every entry under `root`, recursively, without entering symlinked
/// directories (Python's `rglob("*")`).
fn walk(root: &Path) -> Vec<PathBuf> {
    let mut out = Vec::new();
    let mut stack = vec![root.to_path_buf()];
    while let Some(dir) = stack.pop() {
        let Ok(entries) = std::fs::read_dir(&dir) else {
            continue;
        };
        for entry in entries.flatten() {
            let path = entry.path();
            if entry.file_type().is_ok_and(|t| t.is_dir()) {
                stack.push(path.clone());
            }
            out.push(path);
        }
    }
    out
}

/// Python's `PurePath.suffix`: the name's last dotted part, `""` for none
/// or for a leading dot only.
fn py_suffix(p: &Path) -> String {
    let name = p
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    match name.rfind('.') {
        Some(i) if i > 0 && i < name.len() - 1 => name[i..].to_owned(),
        _ => String::new(),
    }
}

// ---------------------------------------------------------------- config

/// The `[project]` table of zensical.toml; an unreadable or empty config is
/// an error.
fn read_config(path: &Path, errors: &mut HashSet<String>) -> IndexMap<String, Value> {
    let shown = path.display();
    if !path.is_file() {
        errors.insert(format!(
            "{shown}: config file not found (run from the repository root, or pass its path)"
        ));
        return IndexMap::new();
    }
    let parsed = std::fs::read(path)
        .map_err(|e| e.to_string())
        .and_then(|b| String::from_utf8(b).map_err(|e| e.to_string()))
        .and_then(|text| toml::parse(&text));
    let doc = match parsed {
        Ok(doc) => doc,
        Err(e) => {
            errors.insert(format!("{shown}: not valid TOML: {e}"));
            return IndexMap::new();
        }
    };
    // Every config check reads [project]: without it they would all pass by
    // skipping.
    match doc.get("project") {
        Some(Value::Object(p)) if !p.is_empty() => p.clone(),
        _ => {
            errors.insert(format!(
                "{shown}: no [project] table, so no config check can run"
            ));
            IndexMap::new()
        }
    }
}

/// `plugins` in any form Zensical accepts (a table, or a list of names and
/// one-entry tables) as one table keyed by the names as written.
fn plugin_table(raw: Option<&Value>, errors: &mut HashSet<String>) -> IndexMap<String, Value> {
    match raw {
        None => IndexMap::new(),
        Some(Value::Object(t)) => t.clone(),
        Some(Value::Array(items)) => {
            let mut table = IndexMap::new();
            for item in items {
                match item {
                    Value::Str(name) => {
                        table.insert(name.clone(), Value::Object(IndexMap::new()));
                    }
                    Value::Object(one) if one.len() == 1 => {
                        for (k, v) in one {
                            table.insert(k.clone(), v.clone());
                        }
                    }
                    other => {
                        errors.insert(format!(
                            "zensical.toml: plugins entry {} is neither a name nor a one-entry table",
                            repr(other)
                        ));
                    }
                }
            }
            table
        }
        Some(other) => {
            errors.insert(format!(
                "zensical.toml: plugins is a {}, not a table or a list",
                type_name(other)
            ));
            IndexMap::new()
        }
    }
}

/// The plugin name Zensical resolves a config key to (`material/search` is
/// `search`).
fn canonical_plugin(name: &str) -> &str {
    let name = name.strip_prefix("material/").unwrap_or(name);
    if ["social/", "privacy/", "optimize/"]
        .iter()
        .any(|p| name.starts_with(p))
    {
        name.split('/').next().unwrap_or(name)
    } else {
        name
    }
}

/// True when the plugin is configured under any of its key spellings and
/// not `enabled = false`.
fn plugin_on(plugins: &IndexMap<String, Value>, name: &str) -> bool {
    for (key, opts) in plugins {
        if canonical_plugin(key) == name {
            return !matches!(opts, Value::Object(o) if matches!(o.get("enabled"), Some(Value::Bool(false))));
        }
    }
    false
}

/// The plugin's option table, under whichever key spelling the config uses.
fn plugin_opts<'a>(
    plugins: &'a IndexMap<String, Value>,
    name: &str,
) -> Option<&'a IndexMap<String, Value>> {
    plugins.iter().find_map(|(key, opts)| match opts {
        Value::Object(o) if canonical_plugin(key) == name => Some(o),
        _ => None,
    })
}

/// Python's truth value of a TOML value.
fn truthy(v: &Value) -> bool {
    match v {
        Value::Null => false,
        Value::Bool(b) => *b,
        Value::Int(i) => *i != 0,
        Value::Float(f) => *f != 0.0,
        Value::Str(s) => !s.is_empty(),
        Value::Array(a) => !a.is_empty(),
        Value::Object(o) => !o.is_empty(),
    }
}

/// Python's `type(v).__name__`.
fn type_name(v: &Value) -> &'static str {
    match v {
        Value::Null => "NoneType",
        Value::Bool(_) => "bool",
        Value::Int(_) => "int",
        Value::Float(_) => "float",
        Value::Str(_) => "str",
        Value::Array(_) => "list",
        Value::Object(_) => "dict",
    }
}

/// `repr(v)`, recursing into lists and tables so every string inside goes
/// through [`write_str_repr`]. Scalars other than strings never fail in
/// `py_repr`.
fn repr(v: &Value) -> String {
    let mut out = String::new();
    write_repr(&mut out, v);
    out
}

fn write_repr(out: &mut String, v: &Value) {
    match v {
        Value::Str(s) => write_str_repr(out, s),
        Value::Array(a) => {
            out.push('[');
            for (i, x) in a.iter().enumerate() {
                if i > 0 {
                    out.push_str(", ");
                }
                write_repr(out, x);
            }
            out.push(']');
        }
        Value::Object(o) => {
            out.push('{');
            for (i, (k, x)) in o.iter().enumerate() {
                if i > 0 {
                    out.push_str(", ");
                }
                write_str_repr(out, k);
                out.push_str(": ");
                write_repr(out, x);
            }
            out.push('}');
        }
        scalar => out.push_str(&pycompat::value::py_repr(scalar).unwrap_or_default()),
    }
}

/// The characters Python's `str.isprintable()` rejects above U+00FF: the
/// general categories Cc, Cf, Co, Cn, Zl, Zp and Zs (Cs cannot occur in a
/// Rust `char`).
static UNPRINTABLE: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"^[\p{Cc}\p{Cf}\p{Co}\p{Cn}\p{Zl}\p{Zp}\p{Zs}]$").expect("static regex")
});

/// Python's `repr(s)` of a string: single quotes unless the text has a `'`
/// and no `"`; `\\`, the quote, `\t`, `\n`, `\r` escaped; other
/// unprintable characters as `\xNN` below U+0100, `\uNNNN` below U+10000
/// and `\UNNNNNNNN` above; printable characters as written.
fn write_str_repr(out: &mut String, s: &str) {
    let quote = if s.contains('\'') && !s.contains('"') {
        '"'
    } else {
        '\''
    };
    out.push(quote);
    let mut buf = [0u8; 4];
    for c in s.chars() {
        let code = u32::from(c);
        match c {
            '\\' => out.push_str("\\\\"),
            '\t' => out.push_str("\\t"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            c if c == quote => {
                out.push('\\');
                out.push(c);
            }
            '\0'..='\x1f' | '\x7f'..='\u{a0}' | '\u{ad}' => {
                out.push_str(&format!("\\x{code:02x}"));
            }
            '\u{100}'.. if UNPRINTABLE.is_match(c.encode_utf8(&mut buf)) => {
                if code < 0x1_0000 {
                    out.push_str(&format!("\\u{code:04x}"));
                } else {
                    out.push_str(&format!("\\U{code:08x}"));
                }
            }
            c => out.push(c),
        }
    }
    out.push(quote);
}

/// `repr(s)` of a string.
fn repr_str(s: &str) -> String {
    repr(&Value::Str(s.to_owned()))
}

/// `str(v)`.
fn py_str(v: &Value) -> String {
    match v {
        Value::Str(s) => s.clone(),
        other => repr(other),
    }
}

fn find_bytes(b: &[u8], needle: &[u8], from: usize) -> Option<usize> {
    b.get(from..)?
        .windows(needle.len())
        .position(|w| w == needle)
        .map(|p| p + from)
}

#[cfg(test)]
mod tests {
    use super::html::{unescape, unescape_attr};
    use super::*;

    fn attrs_of(html: &str) -> Page {
        Page::parse(html)
    }

    #[test]
    fn attribute_values_in_every_quoting_with_entities() {
        let p = attrs_of(
            "<body><a href=a.html>x</a><a href='b.html'>x</a><a href=\"c&amp;d.html\">x</a>\
             <a HREF = \"e&#47;f.html\" >x</a><a href=\"g&ampx=1\">x</a><img src=i.png/>",
        );
        let urls: Vec<&str> = p.urls.iter().map(|u| u.1.as_str()).collect();
        assert_eq!(
            urls,
            [
                "a.html", "b.html", "c&d.html", "e/f.html", "g&ampx=1", "i.png/"
            ]
        );
    }

    #[test]
    fn script_style_and_comments_hold_no_links() {
        let p = attrs_of(
            "<body><script>var s = '<a href=\"x.html\">';</script><style>a{}</style>\
             <!-- <a href=\"y.html\"> --><a href=\"z.html\">z</a>",
        );
        let urls: Vec<&str> = p.urls.iter().map(|u| u.1.as_str()).collect();
        assert_eq!(urls, ["z.html"]);
    }

    #[test]
    fn swallowing_tags_only_in_html_context_of_an_article() {
        let svg = attrs_of("<body><article><svg><title>Drawing</title></svg><p>x</p></article>");
        assert!(svg.swallowed.is_empty());
        let raw = attrs_of("<body><article><p>a <title> b</p></article>");
        assert_eq!(raw.swallowed, ["title"]);
        let closed = attrs_of("<body><article><textarea>t</textarea></article>");
        assert!(closed.swallowed.is_empty());
        let self_closed = attrs_of("<body><article><textarea/></article>");
        assert_eq!(self_closed.swallowed, ["textarea"]);
        let outside = attrs_of("<body><textarea>never closed");
        assert!(outside.swallowed.is_empty());
    }

    #[test]
    fn head_title_marks_a_redirect_stub() {
        assert!(attrs_of("<head><title>Redirecting...</title></head>").stub);
        assert!(!attrs_of("<head><title>Home</title></head>").stub);
    }

    #[test]
    fn template_ids_and_count_tokens() {
        let p = attrs_of(
            "<body><template><p id=\"hidden\"></p></template><p id=\"shown\"></p><a name=\"anchor\"></a>\
             <article><!-- n:proyectos --><!-- n:other --></article>",
        );
        assert!(p.ids.contains("shown") && p.ids.contains("anchor") && !p.ids.contains("hidden"));
        assert_eq!(p.tokens, ["<!-- n:proyectos -->"]);
    }

    #[test]
    fn urlparse_as_python() {
        let u = urlparse("https://Geiserx.github.io:443/OwnGenome/a;p?q#f").unwrap();
        assert_eq!(u.scheme, "https");
        assert_eq!(u.hostname().as_deref(), Some("geiserx.github.io"));
        assert_eq!(u.port(), Ok(Some(443)));
        assert_eq!(u.path, "/OwnGenome/a");
        assert_eq!(u.fragment, "f");
        assert!(urlparse("http://[::1/").is_err());
        assert!(urlparse("http://[zz]/").is_err());
        assert!(urlparse("http://h:99999/").unwrap().port().is_err());
        assert!(urlparse("http://h:x/").unwrap().port().is_err());
        assert_eq!(unquote("a%20b%2Fc%zz"), "a b/c%zz");
        assert_eq!(unquote("%00"), "\0");
    }

    #[test]
    fn unescape_as_python() {
        assert_eq!(unescape("a &amp; b &lt;&#62;&#x3C; &amp"), "a & b <>< &");
        assert_eq!(unescape("&#128; &#0; &bogus;"), "\u{20ac} \u{fffd} &bogus;");
        assert_eq!(unescape_attr("x&amp=1&amp;y&#38;"), "x&amp=1&y&");
    }
}
