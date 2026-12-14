//! Python's `os.path` on POSIX path strings, where `Path` differs.
//!
//! - [`basename`]: `os.path.basename(p)`, the last part.
//! - [`join_rel`]: `os.path.join(a, b)` for a relative `b`.
//! - [`normpath`]: `os.path.normpath(p)`, with no file system.

/// `os.path.basename(p)`: the text after the last `/`.
pub fn basename(p: &str) -> &str {
    p.rsplit('/').next().unwrap_or(p)
}

/// `os.path.join(a, b)` for a relative `b`: one `/` between them unless
/// `a` is empty or already ends with one. A rooted `b` does not replace
/// `a` as it does in Python: `join_rel("a", "/b")` is `a//b`.
pub fn join_rel(a: &str, b: &str) -> String {
    if a.is_empty() || a.ends_with('/') {
        format!("{a}{b}")
    } else {
        format!("{a}/{b}")
    }
}

/// `os.path.normpath(p)`: `.` and empty parts dropped, `..` taken against
/// the part before it (kept at the start of a relative path, dropped at the
/// root), a leading `//` kept, `.` for nothing left.
pub fn normpath(path: &str) -> String {
    if path.is_empty() {
        return ".".into();
    }
    let lead = if path.starts_with("//") && !path.starts_with("///") {
        "//"
    } else if path.starts_with('/') {
        "/"
    } else {
        ""
    };
    let mut parts: Vec<&str> = Vec::new();
    for p in path.split('/') {
        match p {
            "" | "." => {}
            ".." => {
                if !lead.is_empty() && parts.is_empty() {
                    continue;
                }
                if parts.last().is_some_and(|l| *l != "..") {
                    parts.pop();
                } else {
                    parts.push("..");
                }
            }
            _ => parts.push(p),
        }
    }
    let joined = format!("{lead}{}", parts.join("/"));
    if joined.is_empty() {
        ".".into()
    } else {
        joined
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn basename_is_the_last_part() {
        assert_eq!(basename("a/b/report.json"), "report.json");
        assert_eq!(basename("./a/S_x.zip"), "S_x.zip");
        assert_eq!(basename("report.json"), "report.json");
        assert_eq!(basename("dir/"), "");
        assert_eq!(basename(""), "");
    }

    #[test]
    fn join_rel_as_python() {
        assert_eq!(join_rel("a", "b"), "a/b");
        assert_eq!(join_rel("a/", "b"), "a/b");
        assert_eq!(join_rel("", "b"), "b");
        assert_eq!(join_rel("a", ""), "a/");
        assert_eq!(join_rel("a", "/b"), "a//b");
    }

    #[test]
    fn normpath_as_python() {
        for (a, b) in [
            ("a/./b", "a/b"),
            ("a/../b", "b"),
            ("../a", "../a"),
            ("a/../../b", "../b"),
            ("/../a", "/a"),
            ("", "."),
            ("a/..", "."),
            ("cpsr/", "cpsr"),
            ("//a", "//a"),
            ("///a", "/a"),
            ("../a//b/", "../a/b"),
            ("p/./x/../model", "p/model"),
            ("/a/b/model/", "/a/b/model"),
        ] {
            assert_eq!(normpath(a), b, "{a}");
        }
    }
}
