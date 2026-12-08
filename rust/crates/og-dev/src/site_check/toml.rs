//! A TOML 1.0 reader for the config: tables, arrays of tables, dotted
//! keys, inline tables, the four string forms, integers, floats and
//! booleans. Dates and times are kept as their text.

use indexmap::IndexMap;
use pycompat::json::Value;
use std::collections::HashSet;

type Table = IndexMap<String, Value>;

pub fn parse(src: &str) -> Result<Table, String> {
    let mut p = Parser {
        s: src.as_bytes(),
        src,
        i: 0,
    };
    let mut root = Table::new();
    let mut current: Vec<String> = Vec::new();
    let mut defined: HashSet<Vec<String>> = HashSet::new();
    // Keys given a value by `key = value`: an inline table or array is
    // complete, so no header or dotted key may extend it.
    let mut fixed: HashSet<Vec<String>> = HashSet::new();
    loop {
        p.skip_blank_lines();
        if p.i >= p.s.len() {
            return Ok(root);
        }
        if p.peek() == Some(b'[') {
            let array = p.s.get(p.i + 1) == Some(&b'[');
            p.i += if array { 2 } else { 1 };
            p.skip_ws();
            let path = p.key()?;
            p.skip_ws();
            let close: &[u8] = if array { b"]]" } else { b"]" };
            if !p.s[p.i..].starts_with(close) {
                return Err(p.err("expected the end of a table header"));
            }
            p.i += close.len();
            p.end_of_line()?;
            if (1..=path.len()).any(|n| fixed.contains(&path[..n])) {
                return Err(p.err(&format!("cannot extend {}, defined inline", path.join("."))));
            }
            if array {
                let (last, parent) = path.split_last().ok_or_else(|| p.err("empty header"))?;
                let table = table_at(&mut root, parent).map_err(|e| p.err(&e))?;
                match table
                    .entry(last.clone())
                    .or_insert_with(|| Value::Array(Vec::new()))
                {
                    Value::Array(items) => items.push(Value::Object(Table::new())),
                    _ => return Err(p.err(&format!("{last} is not an array of tables"))),
                }
                // A new table of the array: its keys and sub-tables start over.
                fixed.retain(|k| !k.starts_with(&path));
                defined.retain(|k| !(k.len() > path.len() && k.starts_with(&path)));
            } else {
                if !defined.insert(path.clone()) {
                    return Err(p.err(&format!("table [{}] defined twice", path.join("."))));
                }
                table_at(&mut root, &path).map_err(|e| p.err(&e))?;
            }
            current = path;
            continue;
        }
        let keys = p.key()?;
        p.skip_ws();
        if p.peek() != Some(b'=') {
            return Err(p.err("expected '=' after a key"));
        }
        p.i += 1;
        p.skip_ws();
        let value = p.value()?;
        p.end_of_line()?;
        let full: Vec<String> = current.iter().chain(&keys).cloned().collect();
        if (1..full.len()).any(|n| fixed.contains(&full[..n])) {
            return Err(p.err(&format!("cannot extend {}, defined inline", full.join("."))));
        }
        let table = table_at(&mut root, &current).map_err(|e| p.err(&e))?;
        insert_dotted(table, &keys, value).map_err(|e| p.err(&e))?;
        fixed.insert(full);
    }
}

/// The table at `path`, made where missing; through an array of
/// tables, its last table.
fn table_at<'r>(root: &'r mut Table, path: &[String]) -> Result<&'r mut Table, String> {
    let mut t = root;
    for key in path {
        let v = t
            .entry(key.clone())
            .or_insert_with(|| Value::Object(Table::new()));
        t = match v {
            Value::Object(o) => o,
            Value::Array(items) => match items.last_mut() {
                Some(Value::Object(o)) => o,
                _ => return Err(format!("{key} is not a table")),
            },
            _ => return Err(format!("{key} is not a table")),
        };
    }
    Ok(t)
}

fn insert_dotted(table: &mut Table, keys: &[String], value: Value) -> Result<(), String> {
    let (last, parents) = keys.split_last().ok_or("empty key")?;
    let mut t = table;
    for key in parents {
        let v = t
            .entry(key.clone())
            .or_insert_with(|| Value::Object(Table::new()));
        t = match v {
            Value::Object(o) => o,
            _ => return Err(format!("{key} is not a table")),
        };
    }
    if t.contains_key(last) {
        return Err(format!("key {last} defined twice"));
    }
    t.insert(last.clone(), value);
    Ok(())
}

struct Parser<'a> {
    s: &'a [u8],
    src: &'a str,
    i: usize,
}

impl Parser<'_> {
    fn err(&self, msg: &str) -> String {
        let line = self.s[..self.i.min(self.s.len())]
            .iter()
            .filter(|&&b| b == b'\n')
            .count()
            + 1;
        format!("{msg} (at line {line})")
    }

    fn peek(&self) -> Option<u8> {
        self.s.get(self.i).copied()
    }

    fn skip_ws(&mut self) {
        while matches!(self.peek(), Some(b' ' | b'\t')) {
            self.i += 1;
        }
    }

    fn skip_comment(&mut self) {
        if self.peek() == Some(b'#') {
            while !matches!(self.peek(), None | Some(b'\n')) {
                self.i += 1;
            }
        }
    }

    /// Whitespace, comments and newlines.
    fn skip_blank_lines(&mut self) {
        loop {
            self.skip_ws();
            self.skip_comment();
            match self.peek() {
                Some(b'\n') => self.i += 1,
                Some(b'\r') if self.s.get(self.i + 1) == Some(&b'\n') => self.i += 2,
                _ => return,
            }
        }
    }

    fn end_of_line(&mut self) -> Result<(), String> {
        self.skip_ws();
        self.skip_comment();
        match self.peek() {
            None => Ok(()),
            Some(b'\n') => {
                self.i += 1;
                Ok(())
            }
            Some(b'\r') if self.s.get(self.i + 1) == Some(&b'\n') => {
                self.i += 2;
                Ok(())
            }
            _ => Err(self.err("expected the end of the line")),
        }
    }

    /// A dotted key: bare, basic or literal parts joined by `.`.
    fn key(&mut self) -> Result<Vec<String>, String> {
        let mut parts = Vec::new();
        loop {
            self.skip_ws();
            let part = match self.peek() {
                Some(b'"') => {
                    if self.s[self.i..].starts_with(b"\"\"\"") {
                        return Err(self.err("a key cannot be a multi-line string"));
                    }
                    self.basic_string()?
                }
                Some(b'\'') => {
                    if self.s[self.i..].starts_with(b"'''") {
                        return Err(self.err("a key cannot be a multi-line string"));
                    }
                    self.literal_string()?
                }
                _ => {
                    let start = self.i;
                    while self
                        .peek()
                        .is_some_and(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-')
                    {
                        self.i += 1;
                    }
                    if start == self.i {
                        return Err(self.err("expected a key"));
                    }
                    self.src[start..self.i].to_owned()
                }
            };
            parts.push(part);
            self.skip_ws();
            if self.peek() == Some(b'.') {
                self.i += 1;
            } else {
                return Ok(parts);
            }
        }
    }

    fn value(&mut self) -> Result<Value, String> {
        let rest = &self.s[self.i..];
        match self.peek() {
            Some(b'"') if rest.starts_with(b"\"\"\"") => self.ml_basic_string().map(Value::Str),
            Some(b'"') => self.basic_string().map(Value::Str),
            Some(b'\'') if rest.starts_with(b"'''") => self.ml_literal_string().map(Value::Str),
            Some(b'\'') => self.literal_string().map(Value::Str),
            Some(b'[') => self.array(),
            Some(b'{') => self.inline_table(),
            Some(_) if rest.starts_with(b"true") && !word_continues(rest, 4) => {
                self.i += 4;
                Ok(Value::Bool(true))
            }
            Some(_) if rest.starts_with(b"false") && !word_continues(rest, 5) => {
                self.i += 5;
                Ok(Value::Bool(false))
            }
            Some(_) => self.scalar(),
            None => Err(self.err("expected a value")),
        }
    }

    fn array(&mut self) -> Result<Value, String> {
        self.i += 1;
        let mut items = Vec::new();
        loop {
            self.skip_blank_lines();
            if self.peek() == Some(b']') {
                self.i += 1;
                return Ok(Value::Array(items));
            }
            items.push(self.value()?);
            self.skip_blank_lines();
            match self.peek() {
                Some(b',') => self.i += 1,
                Some(b']') => {
                    self.i += 1;
                    return Ok(Value::Array(items));
                }
                _ => return Err(self.err("expected ',' or ']' in an array")),
            }
        }
    }

    fn inline_table(&mut self) -> Result<Value, String> {
        self.i += 1;
        let mut table = Table::new();
        self.skip_ws();
        if self.peek() == Some(b'}') {
            self.i += 1;
            return Ok(Value::Object(table));
        }
        loop {
            self.skip_blank_lines();
            let keys = self.key()?;
            self.skip_ws();
            if self.peek() != Some(b'=') {
                return Err(self.err("expected '=' in an inline table"));
            }
            self.i += 1;
            self.skip_ws();
            let v = self.value()?;
            insert_dotted(&mut table, &keys, v).map_err(|e| self.err(&e))?;
            self.skip_blank_lines();
            match self.peek() {
                Some(b',') => self.i += 1,
                Some(b'}') => {
                    self.i += 1;
                    return Ok(Value::Object(table));
                }
                _ => return Err(self.err("expected ',' or '}' in an inline table")),
            }
        }
    }

    fn literal_string(&mut self) -> Result<String, String> {
        self.i += 1;
        let start = self.i;
        while let Some(b) = self.peek() {
            if b == b'\'' {
                let s = self.src[start..self.i].to_owned();
                self.i += 1;
                return Ok(s);
            }
            if b == b'\n' {
                break;
            }
            self.i += 1;
        }
        Err(self.err("unterminated string"))
    }

    fn ml_literal_string(&mut self) -> Result<String, String> {
        self.i += 3;
        self.skip_first_newline();
        let start = self.i;
        let close = super::find_bytes(self.s, b"'''", start)
            .ok_or_else(|| self.err("unterminated string"))?;
        let mut end = close;
        // Up to two quotes right before the delimiter belong to the string.
        while end + 3 < self.s.len() && self.s[end + 3] == b'\'' && end + 3 - close < 2 {
            end += 1;
        }
        let s = self.src[start..end].to_owned();
        self.i = end + 3;
        Ok(s)
    }

    fn skip_first_newline(&mut self) {
        if self.peek() == Some(b'\n') {
            self.i += 1;
        } else if self.s[self.i..].starts_with(b"\r\n") {
            self.i += 2;
        }
    }

    fn basic_string(&mut self) -> Result<String, String> {
        self.i += 1;
        let mut out = String::new();
        loop {
            match self.peek() {
                None | Some(b'\n') => return Err(self.err("unterminated string")),
                Some(b'"') => {
                    self.i += 1;
                    return Ok(out);
                }
                Some(b'\\') => self.escape(&mut out, false)?,
                Some(_) => self.push_char(&mut out),
            }
        }
    }

    fn ml_basic_string(&mut self) -> Result<String, String> {
        self.i += 3;
        self.skip_first_newline();
        let mut out = String::new();
        loop {
            if self.s[self.i..].starts_with(b"\"\"\"") {
                let mut extra = 0;
                while extra < 2 && self.s.get(self.i + 3 + extra) == Some(&b'"') {
                    extra += 1;
                }
                out.push_str(&"\"".repeat(extra));
                self.i += 3 + extra;
                return Ok(out);
            }
            match self.peek() {
                None => return Err(self.err("unterminated string")),
                Some(b'\\') => self.escape(&mut out, true)?,
                Some(_) => self.push_char(&mut out),
            }
        }
    }

    fn push_char(&mut self, out: &mut String) {
        let c = self.src[self.i..].chars().next().unwrap_or('\u{fffd}');
        out.push(c);
        self.i += c.len_utf8();
    }

    fn escape(&mut self, out: &mut String, multiline: bool) -> Result<(), String> {
        self.i += 1;
        let c = self.peek().ok_or_else(|| self.err("unterminated string"))?;
        self.i += 1;
        match c {
            b'b' => out.push('\u{8}'),
            b't' => out.push('\t'),
            b'n' => out.push('\n'),
            b'f' => out.push('\u{c}'),
            b'r' => out.push('\r'),
            b'e' => out.push('\u{1b}'),
            b'"' => out.push('"'),
            b'\\' => out.push('\\'),
            b'u' | b'U' => {
                let len = if c == b'u' { 4 } else { 8 };
                let hex = self
                    .src
                    .get(self.i..self.i + len)
                    .ok_or_else(|| self.err("short unicode escape"))?;
                let code = u32::from_str_radix(hex, 16)
                    .ok()
                    .and_then(char::from_u32)
                    .ok_or_else(|| self.err("invalid unicode escape"))?;
                out.push(code);
                self.i += len;
            }
            b' ' | b'\t' | b'\r' | b'\n' if multiline => {
                // A line-ending backslash trims the whitespace and
                // newlines that follow.
                self.i -= 1;
                let mut j = self.i;
                while matches!(self.s.get(j), Some(b' ' | b'\t')) {
                    j += 1;
                }
                if !matches!(self.s.get(j), Some(b'\n' | b'\r')) {
                    return Err(self.err("invalid escape"));
                }
                while matches!(self.s.get(j), Some(b' ' | b'\t' | b'\n' | b'\r')) {
                    j += 1;
                }
                self.i = j;
            }
            _ => return Err(self.err("invalid escape")),
        }
        Ok(())
    }

    /// A number, a date or a time.
    fn scalar(&mut self) -> Result<Value, String> {
        let start = self.i;
        while let Some(b) = self.peek() {
            let date_space = b == b' '
                && self.i - start == 10
                && self.s.get(self.i + 1).is_some_and(u8::is_ascii_digit)
                && self.s[start..self.i].iter().filter(|&&c| c == b'-').count() == 2;
            if b.is_ascii_alphanumeric()
                || matches!(b, b'_' | b'+' | b'-' | b'.' | b':')
                || date_space
            {
                self.i += 1;
            } else {
                break;
            }
        }
        let tok = &self.src[start..self.i];
        if tok.is_empty() {
            return Err(self.err("expected a value"));
        }
        let tb = tok.as_bytes();
        let is_date = tb.len() >= 10 && tb[..4].iter().all(u8::is_ascii_digit) && tb[4] == b'-';
        let is_time = tb.len() >= 8 && tb[..2].iter().all(u8::is_ascii_digit) && tb[2] == b':';
        if is_date || is_time {
            return Ok(Value::Str(tok.to_owned()));
        }
        number(tok).ok_or_else(|| self.err(&format!("invalid value {tok}")))
    }
}

fn word_continues(rest: &[u8], at: usize) -> bool {
    rest.get(at)
        .is_some_and(|b| b.is_ascii_alphanumeric() || matches!(b, b'_' | b'-'))
}

fn number(tok: &str) -> Option<Value> {
    let (sign, body) = match tok.as_bytes().first() {
        Some(b'+') => (1.0, &tok[1..]),
        Some(b'-') => (-1.0, &tok[1..]),
        _ => (1.0, tok),
    };
    match body {
        "inf" => return Some(Value::Float(sign * f64::INFINITY)),
        "nan" => return Some(Value::Float(f64::NAN)),
        _ => {}
    }
    let underscores_ok = |s: &str| !s.starts_with('_') && !s.ends_with('_') && !s.contains("__");
    for (prefix, radix) in [("0x", 16), ("0o", 8), ("0b", 2)] {
        if let Some(digits) = tok.strip_prefix(prefix) {
            if !underscores_ok(digits) {
                return None;
            }
            return i128::from_str_radix(&digits.replace('_', ""), radix)
                .ok()
                .filter(|_| !digits.is_empty())
                .map(Value::Int);
        }
    }
    if !body.bytes().next().is_some_and(|b| b.is_ascii_digit()) {
        return None;
    }
    let parts_ok = body.split(['.', 'e', 'E']).all(|p| {
        let p = p.trim_start_matches(['+', '-']);
        !p.is_empty() && underscores_ok(p) && p.bytes().all(|b| b.is_ascii_digit() || b == b'_')
    });
    if !parts_ok {
        return None;
    }
    let clean = body.replace('_', "");
    let int_part = clean.split(['.', 'e', 'E']).next().unwrap_or("");
    if int_part.len() > 1 && int_part.starts_with('0') {
        return None;
    }
    if clean.contains(['.', 'e', 'E']) {
        clean.parse::<f64>().ok().map(|f| Value::Float(sign * f))
    } else {
        clean
            .parse::<i128>()
            .ok()
            .map(|n| Value::Int(if sign < 0.0 { -n } else { n }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_every_form_the_config_uses() {
        let doc = parse(
            "# c\n[project]\nsite_url = \"https://x.io/R/\" # tail\nstrict = true\n\
             exclude = \"\"\"\nA*.md\nb/\n\"\"\"\nnav = [\n  { Home = \"index.md\" },\n  { \"Get\" = [ { a = 'a.md' }, ] },\n]\n\
             [project.theme]\nfeatures = [\"x.y\", 'z']\nicon.repo = \"gh\"\n\
             [[project.theme.palette]]\nscheme = \"slate\"\ntoggle.icon = \"sun\"\n\
             [[project.theme.palette]]\nscheme = \"default\"\n\
             [project.plugins.search]\n[project.plugins.llmstxt.sections]\nDocs = [\"*.md\"]\n\
             [project.markdown_extensions]\n\"pymdownx.snippets\".base_path = [\".\", \"docs\"]\nn = 1_000\nf = -0.5e2\nd = 1979-05-27 07:32:00Z\n",
        )
        .unwrap();
        let Value::Object(p) = &doc["project"] else {
            panic!()
        };
        assert_eq!(p["site_url"], Value::Str("https://x.io/R/".into()));
        assert_eq!(p["strict"], Value::Bool(true));
        assert_eq!(p["exclude"], Value::Str("A*.md\nb/\n".into()));
        let Value::Object(theme) = &p["theme"] else {
            panic!()
        };
        let Value::Array(palette) = &theme["palette"] else {
            panic!()
        };
        assert_eq!(palette.len(), 2);
        let Value::Object(plugins) = &p["plugins"] else {
            panic!()
        };
        assert_eq!(plugins.keys().collect::<Vec<_>>(), ["search", "llmstxt"]);
        let Value::Object(ext) = &p["markdown_extensions"] else {
            panic!()
        };
        assert_eq!(ext["n"], Value::Int(1000));
        assert_eq!(ext["f"], Value::Float(-50.0));
        assert_eq!(ext["d"], Value::Str("1979-05-27 07:32:00Z".into()));
    }

    #[test]
    fn refuses_broken_toml() {
        for bad in [
            "[project\nx = 1\n",
            "x = \n",
            "x = 1\nx = 2\n",
            "[a]\n[a]\n",
            "x = \"open\n",
            "x = [1, 2\n",
            "x = 1 y\n",
            "x = 01\n",
            "x = 1__0\n",
            // An inline value is complete: no header or dotted key extends it.
            "x = [{a = 1}]\n[x.b]\n",
            "x = [1]\n[[x]]\n",
            "x = {a = 1}\n[x.b]\n",
            "x = {a = 1}\nx.b = 2\n",
        ] {
            assert!(parse(bad).is_err(), "{bad:?} parsed");
        }
    }

    #[test]
    fn each_table_of_an_array_starts_over() {
        let doc = parse("[[a]]\nx = {p = 1}\n[a.b]\n[[a]]\nx = {p = 2}\n[a.b]\ny = 1\n").unwrap();
        let Value::Array(items) = &doc["a"] else {
            panic!()
        };
        assert_eq!(items.len(), 2);
    }
}
