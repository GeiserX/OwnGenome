//! A reader of built HTML pages that matches Python's `html.parser`.

use super::find_bytes;
use super::url::url_path;
use super::{STUB, SWALLOW, TOKENS, VOID};
use pycompat::text::{lower, split, strip};
use std::collections::{HashMap, HashSet};

/// The parts of one built HTML file the checks read.
#[derive(Default)]
pub(super) struct Page {
    /// `(tag, url, in <head>)` of every href and src.
    pub(super) urls: Vec<(String, String, bool)>,
    pub(super) ids: HashSet<String>,
    pub(super) copies: Vec<String>,
    pub(super) nav: Vec<String>,
    pub(super) styles: Vec<String>,
    pub(super) canonical: Option<String>,
    /// The `<head>` title text, once one opens.
    title: Option<String>,
    in_title: bool,
    /// Carries the theme's md-content block: a page, not a copied asset.
    pub(super) content: bool,
    /// Raw tags that hide the rest of the page.
    pub(super) swallowed: Vec<String>,
    pub(super) tokens: Vec<String>,
    in_head: bool,
    article: usize,
    template: usize,
    /// `true` inside `<svg>`/`<math>`, `false` again in `<foreignObject>`.
    foreign: Vec<bool>,
    /// Swallowing tags waiting for their end tag.
    open: Vec<String>,
    /// A redirect stub: its links are checked, it is not a page.
    pub(super) stub: bool,
}

impl Page {
    pub(super) fn parse(text: &str) -> Page {
        let mut page = Page {
            in_head: true,
            foreign: vec![false],
            ..Page::default()
        };
        tokenize(text, &mut page);
        let open = std::mem::take(&mut page.open);
        page.swallowed.extend(open);
        page.stub = strip(page.title.as_deref().unwrap_or(""), None) == STUB;
        page
    }

    fn in_foreign(&self) -> bool {
        self.foreign.last().copied().unwrap_or(false)
    }

    fn start(&mut self, tag: &str, attrs: Vec<(String, Option<String>)>) {
        self.tag(tag, attrs, false);
    }

    /// A self-closed tag: empty only for a void element or in SVG/MathML;
    /// HTML ignores the slash elsewhere, so `<textarea/>` opens a textarea.
    fn start_end(&mut self, tag: &str, attrs: Vec<(String, Option<String>)>) {
        let foreign = self.in_foreign() || tag == "svg" || tag == "math";
        let empty = VOID.contains(&tag) || foreign;
        self.tag(tag, attrs, empty);
    }

    fn tag(&mut self, tag: &str, attrs: Vec<(String, Option<String>)>, empty: bool) {
        // A later duplicate attribute wins, as in a dict built from the list.
        let mut a: HashMap<String, String> = HashMap::new();
        for (k, v) in attrs {
            a.insert(k, strip(v.as_deref().unwrap_or(""), None).to_owned());
        }
        if tag == "body" {
            self.in_head = false;
        }
        if tag == "title" && self.in_head && self.title.is_none() && !empty {
            self.title = Some(String::new());
            self.in_title = true;
        }
        if !empty {
            if tag == "article" {
                self.article += 1;
            } else if tag == "template" {
                self.template += 1;
            } else if tag == "svg" || tag == "math" {
                self.foreign.push(true);
            } else if tag == "foreignobject" && self.in_foreign() {
                self.foreign.push(false);
            }
        }
        if self.template == 0 {
            // ids inside <template> are not in the document.
            let keys: &[&str] = if tag == "a" { &["id", "name"] } else { &["id"] };
            for key in keys {
                if let Some(v) = a.get(*key).filter(|v| !v.is_empty()) {
                    self.ids.insert(v.clone());
                }
            }
        }
        for key in ["href", "src"] {
            if let Some(v) = a.get(key) {
                self.urls.push((tag.to_owned(), v.clone(), self.in_head));
            }
        }
        if let Some(v) = a.get("data-md-copy-url") {
            self.copies.push(v.clone());
        }
        let rel_attr = a.get("rel").map_or("", String::as_str);
        let rel = split(rel_attr, None, None);
        if tag == "link" && rel.contains(&"canonical") {
            self.canonical = a.get("href").cloned();
        }
        if tag == "link" && rel.contains(&"stylesheet") {
            self.styles.push(a.get("href").cloned().unwrap_or_default());
        }
        let class_attr = a.get("class").map_or("", String::as_str);
        let classes = split(class_attr, None, None);
        if classes.contains(&"md-content") {
            self.content = true;
        }
        // The toc's #heading entries carry md-nav__link too: they point at
        // the page itself, so only links with a path count toward
        // reachability.
        if tag == "a"
            && (classes.contains(&"md-nav__link") || classes.contains(&"md-tabs__link"))
            && let Some(href) = a.get("href")
            && !url_path(href).is_empty()
        {
            self.nav.push(href.clone());
        }
        // In an article and in HTML context (an SVG <title> is the drawing's
        // name), a raw <title> or <plaintext> always hides text; the others
        // only when never closed.
        if self.article > 0 && !self.in_foreign() && SWALLOW.contains(&tag) {
            if tag == "title" || tag == "plaintext" {
                self.swallowed.push(tag.to_owned());
            } else if !empty {
                self.open.push(tag.to_owned());
            }
        }
    }

    fn end(&mut self, tag: &str) {
        if tag == "title" {
            self.in_title = false;
        }
        if tag == "article" && self.article > 0 {
            self.article -= 1;
        } else if tag == "template" && self.template > 0 {
            self.template -= 1;
        } else if self.foreign.len() > 1 {
            let closes = match tag {
                "svg" | "math" => Some(true),
                "foreignobject" => Some(false),
                _ => None,
            };
            if closes == Some(self.in_foreign()) {
                self.foreign.pop();
            }
        }
        if let Some(i) = self.open.iter().position(|t| t == tag) {
            self.open.remove(i);
        }
    }

    fn data(&mut self, data: &str) {
        if self.in_title
            && let Some(title) = self.title.as_mut()
        {
            title.push_str(data);
        }
    }

    /// An awesome list's count token is a comment: report one left in an
    /// article.
    fn comment(&mut self, data: &str) {
        if self.article > 0 && TOKENS.contains(&strip(data, None)) {
            self.tokens.push(format!("<!--{data}-->"));
        }
    }
}

/// Raw text elements: only their own end tag ends them.
const RAWTEXT: [&str; 6] = ["script", "style", "xmp", "iframe", "noembed", "noframes"];
/// Escapable raw text elements: as RAWTEXT, with character references.
const RCDATA: [&str; 2] = ["textarea", "title"];

fn is_ws(b: u8) -> bool {
    matches!(b, b'\t' | b'\n' | b'\r' | 0x0c | b' ')
}

/// Python 3.14 `html.parser.HTMLParser` (convert_charrefs=True) over a
/// whole document, calling the page's handlers in the same order.
fn tokenize(text: &str, page: &mut Page) {
    let b = text.as_bytes();
    let n = b.len();
    let mut i = 0;
    // (element, escapable) while inside a raw text element.
    let mut cdata: Option<(String, bool)> = None;
    let unescape_if = |s: &str, escapable: bool| {
        if escapable { unescape(s) } else { s.to_owned() }
    };
    while i < n {
        let escapable = cdata.as_ref().is_none_or(|c| c.1);
        let j = match &cdata {
            None => find_byte(b, b'<', i).unwrap_or(n),
            Some((elem, _)) => match find_cdata_end(b, i, elem) {
                Some(j) => j,
                None => break,
            },
        };
        if i < j {
            page.data(&unescape_if(&text[i..j], escapable));
        }
        i = j;
        if i == n {
            break;
        }
        let rest = &b[i..];
        let k = if rest.len() > 1 && rest[1].is_ascii_alphabetic() {
            parse_starttag(text, i, page, &mut cdata)
        } else if rest.starts_with(b"</") {
            let k = parse_endtag(text, i, page);
            if k.is_some() && cdata.is_some() {
                cdata = None;
            }
            k
        } else if rest.starts_with(b"<!--") {
            parse_comment(text, i, page)
        } else if rest.starts_with(b"<?") {
            find_byte(b, b'>', i + 2).map(|p| p + 1)
        } else if rest.starts_with(b"<!") {
            parse_declaration(text, i, page)
        } else {
            page.data("<");
            Some(i + 1)
        };
        i = match k {
            Some(k) => k,
            None => {
                // The end of the document inside an unfinished construct.
                if rest.len() > 1 && rest[1].is_ascii_alphabetic() {
                } else if rest.starts_with(b"</") {
                    if i + 2 == n {
                        page.data("</");
                    } else if !rest[2].is_ascii_alphabetic() {
                        page.comment(&text[i + 2..]);
                    }
                } else if rest.starts_with(b"<!--") {
                    let body = &text[i + 4..];
                    let body = ["--!", "--", "-"]
                        .iter()
                        .find_map(|s| body.strip_suffix(s))
                        .unwrap_or(body);
                    page.comment(body);
                } else if rest.starts_with(b"<![CDATA[")
                    || (rest.len() >= 9 && rest[..9].eq_ignore_ascii_case(b"<!doctype"))
                {
                } else if rest.starts_with(b"<!") {
                    page.comment(&text[i + 2..]);
                }
                n
            }
        };
    }
    if i < n {
        let escapable = cdata.as_ref().is_none_or(|c| c.1);
        page.data(&unescape_if(&text[i..n], escapable));
    }
}

fn find_byte(b: &[u8], needle: u8, from: usize) -> Option<usize> {
    b.get(from..)?
        .iter()
        .position(|&c| c == needle)
        .map(|p| p + from)
}

/// The next `</elem` followed by whitespace, `/` or `>` (ASCII case
/// insensitive); never for `plaintext`, which runs to the end.
fn find_cdata_end(b: &[u8], from: usize, elem: &str) -> Option<usize> {
    if elem == "plaintext" {
        return None;
    }
    let e = elem.as_bytes();
    let mut i = from;
    while let Some(p) = find_bytes(b, b"</", i) {
        let name = p + 2;
        if b.len() > name + e.len()
            && b[name..name + e.len()].eq_ignore_ascii_case(e)
            && (is_ws(b[name + e.len()]) || matches!(b[name + e.len()], b'/' | b'>'))
        {
            return Some(p);
        }
        i = p + 1;
    }
    None
}

/// `locatetagend` from `i` (the tag name's first letter): the end of the
/// tag, past its `>` when it has one.
fn locate_tag_end(b: &[u8], mut i: usize) -> usize {
    let n = b.len();
    i += 1;
    while i < n && !(is_ws(b[i]) || b[i] == b'/' || b[i] == b'>') {
        i += 1;
    }
    while i < n && (is_ws(b[i]) || b[i] == b'/') {
        i += 1;
    }
    while i < n && attr_may_start(b, i) {
        i = attr_name_end(b, i);
        i = attr_value_end(b, i).unwrap_or(i);
        while i < n && (is_ws(b[i]) || b[i] == b'/') {
            i += 1;
        }
    }
    if i < n && b[i] == b'>' {
        i += 1;
    }
    i
}

/// An attribute name may start at `i`: the byte before is a quote,
/// whitespace or `/`, and the byte itself is not whitespace, `/` or `>`.
fn attr_may_start(b: &[u8], i: usize) -> bool {
    i > 0
        && i < b.len()
        && (is_ws(b[i - 1]) || matches!(b[i - 1], b'\'' | b'"' | b'/'))
        && !(is_ws(b[i]) || b[i] == b'/' || b[i] == b'>')
}

fn attr_name_end(b: &[u8], mut i: usize) -> usize {
    i += 1;
    while i < b.len() && !(is_ws(b[i]) || matches!(b[i], b'/' | b'=' | b'>')) {
        i += 1;
    }
    i
}

/// The end of `[ws]*=[ws]*value` after an attribute name, as the regex
/// with its backtracking matches it; `None` when there is no value.
fn attr_value_end(b: &[u8], name_end: usize) -> Option<usize> {
    let n = b.len();
    let mut j = name_end;
    while j < n && is_ws(b[j]) {
        j += 1;
    }
    if j >= n || b[j] != b'=' {
        return None;
    }
    let after_eq = j + 1;
    let mut m = after_eq;
    while m < n && is_ws(b[m]) {
        m += 1;
    }
    match b.get(m) {
        Some(&q @ (b'\'' | b'"')) => match find_byte(b, q, m + 1) {
            Some(close) => Some(close + 1),
            // An unclosed quote: the regex backs off to an empty bare
            // value right after `=`, which needs a whitespace there.
            None if m > after_eq => Some(after_eq),
            None => None,
        },
        _ => {
            let mut k = m;
            while k < n && !(is_ws(b[k]) || b[k] == b'>') {
                k += 1;
            }
            Some(k)
        }
    }
}

/// `(?:[\t\n\r\f ]|/(?!>))*` from `i`.
fn skip_ws_slash(b: &[u8], mut i: usize) -> usize {
    while i < b.len() && (is_ws(b[i]) || (b[i] == b'/' && b.get(i + 1) != Some(&b'>'))) {
        i += 1;
    }
    i
}

fn parse_starttag(
    text: &str,
    i: usize,
    page: &mut Page,
    cdata: &mut Option<(String, bool)>,
) -> Option<usize> {
    let b = text.as_bytes();
    let endpos = locate_tag_end(b, i + 1);
    if b[endpos - 1] != b'>' {
        return None;
    }
    let mut name_end = i + 2;
    while name_end < b.len() && !(is_ws(b[name_end]) || b[name_end] == b'/' || b[name_end] == b'>')
    {
        name_end += 1;
    }
    let tag = lower(&text[i + 1..name_end]);
    let mut k = skip_ws_slash(b, name_end);
    let mut attrs = Vec::new();
    while k < endpos && attr_may_start(b, k) {
        let name_stop = attr_name_end(b, k);
        let name = lower(&text[k..name_stop]);
        let value = match attr_value_end(b, name_stop) {
            None => {
                k = name_stop;
                None
            }
            Some(end) => {
                let eq = name_stop + text[name_stop..end].find('=').unwrap_or(0);
                let raw = strip_ws(&text[eq + 1..end]);
                let raw = match raw.as_bytes().first() {
                    Some(&q @ (b'\'' | b'"'))
                        if raw.len() >= 2 && raw.as_bytes()[raw.len() - 1] == q =>
                    {
                        &raw[1..raw.len() - 1]
                    }
                    _ => raw,
                };
                k = end;
                Some(if raw.is_empty() {
                    String::new()
                } else {
                    unescape_attr(raw)
                })
            }
        };
        attrs.push((name, value));
        k = skip_ws_slash(b, k);
    }
    let end = strip(&text[k..endpos], None);
    if end != ">" && end != "/>" {
        page.data(&text[i..endpos]);
        return Some(endpos);
    }
    if end == "/>" {
        page.start_end(&tag, attrs);
    } else {
        page.start(&tag, attrs);
        if RAWTEXT.contains(&tag.as_str()) || tag == "plaintext" {
            *cdata = Some((tag, false));
        } else if RCDATA.contains(&tag.as_str()) {
            *cdata = Some((tag, true));
        }
    }
    Some(endpos)
}

/// The value part of `[ws]*=[ws]*value` without the whitespace around `=`
/// (the leading whitespace before the value).
fn strip_ws(s: &str) -> &str {
    s.trim_start_matches(['\t', '\n', '\r', '\x0c', ' '])
}

fn parse_endtag(text: &str, i: usize, page: &mut Page) -> Option<usize> {
    let b = text.as_bytes();
    find_byte(b, b'>', i + 2)?;
    if !b.get(i + 2).is_some_and(u8::is_ascii_alphabetic) {
        if b.get(i + 2) == Some(&b'>') {
            return Some(i + 3); // </> is ignored
        }
        let pos = find_byte(b, b'>', i + 2)?;
        page.comment(&text[i + 2..pos]);
        return Some(pos + 1);
    }
    let j = locate_tag_end(b, i + 2);
    if b[j - 1] != b'>' {
        return None;
    }
    let mut name_end = i + 3;
    while name_end < b.len() && !(is_ws(b[name_end]) || b[name_end] == b'/' || b[name_end] == b'>')
    {
        name_end += 1;
    }
    page.end(&lower(&text[i + 2..name_end]));
    Some(j)
}

fn parse_comment(text: &str, i: usize, page: &mut Page) -> Option<usize> {
    let b = text.as_bytes();
    let body = i + 4;
    // An empty comment is abruptly closed by the first ">" or "->".
    if b.get(body) == Some(&b'>') {
        page.comment("");
        return Some(body + 1);
    }
    if b.get(body) == Some(&b'-') && b.get(body + 1) == Some(&b'>') {
        page.comment("");
        return Some(body + 2);
    }
    let mut p = body;
    while let Some(q) = find_bytes(b, b"--", p) {
        if b.get(q + 2) == Some(&b'>') {
            page.comment(&text[body..q]);
            return Some(q + 3);
        }
        if b.get(q + 2) == Some(&b'!') && b.get(q + 3) == Some(&b'>') {
            page.comment(&text[body..q]);
            return Some(q + 4);
        }
        p = q + 1;
    }
    None
}

fn parse_declaration(text: &str, i: usize, page: &mut Page) -> Option<usize> {
    let b = text.as_bytes();
    if b[i..].starts_with(b"<![CDATA[") {
        return find_bytes(b, b"]]>", i + 9).map(|j| j + 3);
    }
    if b.len() >= i + 9 && b[i..i + 9].eq_ignore_ascii_case(b"<!doctype") {
        return find_byte(b, b'>', i + 9).map(|p| p + 1);
    }
    let pos = find_byte(b, b'>', i + 2)?;
    page.comment(&text[i + 2..pos]);
    Some(pos + 1)
}

/// The named character references decoded: the ones a Markdown build
/// writes. `legacy` ones are also decoded without their `;`.
const ENTITIES: [(&str, &str, bool); 6] = [
    ("amp", "&", true),
    ("lt", "<", true),
    ("gt", ">", true),
    ("quot", "\"", true),
    ("apos", "'", false),
    ("nbsp", "\u{a0}", true),
];

fn entity(name: &str) -> Option<&'static str> {
    let (bare, semi) = match name.strip_suffix(';') {
        Some(b) => (b, true),
        None => (name, false),
    };
    ENTITIES
        .iter()
        .find(|(n, _, legacy)| *n == bare && (semi || *legacy))
        .map(|(_, v, _)| *v)
}

/// A numeric reference's text (`#38`, `#x26`, with or without `;`) as
/// `html.unescape` decodes it.
fn numeric_ref(s: &str) -> String {
    let body = s.trim_end_matches(';');
    let (digits, radix) = match body.strip_prefix(['x', 'X']) {
        Some(h) => (h, 16),
        None => (body, 10),
    };
    let num = u64::from_str_radix(digits, radix).unwrap_or(u64::MAX);
    const CP1252: [u32; 32] = [
        0x20ac, 0x81, 0x201a, 0x0192, 0x201e, 0x2026, 0x2020, 0x2021, 0x02c6, 0x2030, 0x0160,
        0x2039, 0x0152, 0x8d, 0x017d, 0x8f, 0x90, 0x2018, 0x2019, 0x201c, 0x201d, 0x2022, 0x2013,
        0x2014, 0x02dc, 0x2122, 0x0161, 0x203a, 0x0153, 0x9d, 0x017e, 0x0178,
    ];
    let pick = |c: u32| char::from_u32(c).map(String::from).unwrap_or_default();
    match num {
        0 => "\u{fffd}".to_owned(),
        0x0d => "\r".to_owned(),
        0x80..=0x9f => pick(CP1252[usize::try_from(num - 0x80).unwrap_or(0)]),
        0xd800..=0xdfff => "\u{fffd}".to_owned(),
        n if n > 0x10ffff => "\u{fffd}".to_owned(),
        0x1..=0x8 | 0xb | 0xe..=0x1f | 0x7f | 0xfdd0..=0xfdef => String::new(),
        n if n & 0xfffe == 0xfffe => String::new(),
        n => pick(u32::try_from(n).unwrap_or(0xfffd)),
    }
}

/// `html.unescape(s)` for data: `&` followed by a reference.
pub(super) fn unescape(s: &str) -> String {
    if !s.contains('&') {
        return s.to_owned();
    }
    let mut out = String::with_capacity(s.len());
    let mut rest = s;
    while let Some(amp) = rest.find('&') {
        out.push_str(&rest[..amp]);
        let after = &rest[amp + 1..];
        let ab = after.as_bytes();
        if ab.first() == Some(&b'#') {
            let hex = matches!(ab.get(1), Some(b'x' | b'X'));
            let start = if hex { 2 } else { 1 };
            let mut end = start;
            while end < ab.len()
                && (if hex {
                    ab[end].is_ascii_hexdigit()
                } else {
                    ab[end].is_ascii_digit()
                })
            {
                end += 1;
            }
            if end > start {
                let end = if ab.get(end) == Some(&b';') {
                    end + 1
                } else {
                    end
                };
                out.push_str(&numeric_ref(&after[1..end]));
                rest = &after[end..];
                continue;
            }
            out.push('&');
            rest = after;
            continue;
        }
        // [^\t\n\f <&#;]{1,32};?
        let mut end = 0;
        for (count, (pos, c)) in after.char_indices().enumerate() {
            if count == 32 || matches!(c, '\t' | '\n' | '\x0c' | ' ' | '<' | '&' | '#' | ';') {
                break;
            }
            end = pos + c.len_utf8();
        }
        if end == 0 {
            out.push('&');
            rest = after;
            continue;
        }
        let with_semi = if after[end..].starts_with(';') {
            end + 1
        } else {
            end
        };
        let name = &after[..with_semi];
        if let Some(v) = entity(name) {
            out.push_str(v);
        } else if let Some((x, v)) = (2..name.len())
            .rev()
            .filter(|&x| name.is_char_boundary(x))
            .find_map(|x| entity(&name[..x]).map(|v| (x, v)))
        {
            out.push_str(v);
            out.push_str(&name[x..]);
        } else {
            out.push('&');
            out.push_str(name);
        }
        rest = &after[with_semi..];
    }
    out.push_str(rest);
    out
}

/// Character references in an attribute value: numeric ones always; a
/// named one only when it is exact and not followed by `=`.
pub(super) fn unescape_attr(s: &str) -> String {
    if !s.contains('&') {
        return s.to_owned();
    }
    let mut out = String::with_capacity(s.len());
    let mut rest = s;
    while let Some(amp) = rest.find('&') {
        out.push_str(&rest[..amp]);
        let after = &rest[amp + 1..];
        let ab = after.as_bytes();
        let body_end = if ab.first() == Some(&b'#') {
            let hex = matches!(ab.get(1), Some(b'x' | b'X'));
            let start = if hex { 2 } else { 1 };
            let mut end = start;
            while end < ab.len()
                && (if hex {
                    ab[end].is_ascii_hexdigit()
                } else {
                    ab[end].is_ascii_digit()
                })
            {
                end += 1;
            }
            (end > start).then_some(end)
        } else if ab.first().is_some_and(u8::is_ascii_alphabetic) {
            let mut end = 1;
            while end < ab.len() && ab[end].is_ascii_alphanumeric() {
                end += 1;
            }
            Some(end)
        } else {
            None
        };
        let Some(end) = body_end else {
            out.push('&');
            rest = after;
            continue;
        };
        let term = matches!(ab.get(end), Some(b';' | b'='));
        let full = if term { end + 1 } else { end };
        let reference = &after[..full];
        if reference.starts_with('#') || (!reference.ends_with('=') && entity(reference).is_some())
        {
            out.push_str(&unescape(&format!("&{reference}")));
        } else {
            out.push('&');
            out.push_str(reference);
        }
        rest = &after[full..];
    }
    out.push_str(rest);
    out
}
