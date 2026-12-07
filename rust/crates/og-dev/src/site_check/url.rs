//! The parts of Python's `urllib.parse` the site checks use: `urlparse`
//! and `unquote`.

use pycompat::text::{lower, strip};

/// The parts of Python's `urlparse` the checks read.
#[derive(Default)]
pub(super) struct Url {
    pub(super) scheme: String,
    pub(super) netloc: String,
    pub(super) path: String,
    pub(super) fragment: String,
}

impl Url {
    /// `(hostname, port text)` as Python's `_hostinfo` splits the netloc.
    fn hostinfo(&self) -> (&str, Option<&str>) {
        let hostinfo = self
            .netloc
            .rsplit_once('@')
            .map_or(self.netloc.as_str(), |(_, h)| h);
        let (hostname, port) = match hostinfo.split_once('[') {
            Some((_, bracketed)) => {
                let (h, after) = bracketed.split_once(']').unwrap_or((bracketed, ""));
                (h, after.split_once(':').map_or("", |(_, p)| p))
            }
            None => hostinfo.split_once(':').unwrap_or((hostinfo, "")),
        };
        (hostname, (!port.is_empty()).then_some(port))
    }

    /// `.hostname`: lowercased, `None` when empty (an IPv6 zone keeps its case).
    pub(super) fn hostname(&self) -> Option<String> {
        let (h, _) = self.hostinfo();
        if h.is_empty() {
            return None;
        }
        Some(match h.split_once('%') {
            Some((addr, zone)) => format!("{}%{zone}", lower(addr)),
            None => lower(h),
        })
    }

    /// `.port`: an error where Python raises ValueError.
    pub(super) fn port(&self) -> Result<Option<u16>, ()> {
        match self.hostinfo().1 {
            None => Ok(None),
            Some(p) if !p.is_empty() && p.bytes().all(|b| b.is_ascii_digit()) => {
                let digits = p.trim_start_matches('0');
                if digits.len() > 5 {
                    return Err(());
                }
                digits
                    .parse::<u32>()
                    .map_or(Ok(Some(0)), |n| u16::try_from(n).map(Some).map_err(|_| ()))
            }
            Some(_) => Err(()),
        }
    }
}

/// Finds the end of the authority in the portion after `//`. Keep
/// separators and escaped path bytes intact for callers that report URLs.
pub(crate) fn url_authority_end(rest: &str) -> usize {
    rest.find(['/', '?', '#']).unwrap_or(rest.len())
}

/// Python's `urllib.parse.urlparse(url)`: an error where it raises
/// ValueError (a bad bracketed host).
pub(super) fn urlparse(url: &str) -> Result<Url, ()> {
    let mut url: String = url
        .trim_start_matches(|c: char| c <= ' ')
        .chars()
        .filter(|c| !matches!(c, '\t' | '\r' | '\n'))
        .collect();
    let mut scheme = String::new();
    if let Some(i) = url.find(':') {
        let head = &url[..i];
        if i > 0
            && head.as_bytes()[0].is_ascii_alphabetic()
            && head
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'+' | b'-' | b'.'))
        {
            scheme = head.to_ascii_lowercase();
            url = url[i + 1..].to_owned();
        }
    }
    let mut netloc = String::new();
    if url.starts_with("//") {
        let end = 2 + url_authority_end(&url[2..]);
        netloc = url[2..end].to_owned();
        url = url[end..].to_owned();
        let open = netloc.contains('[');
        let close = netloc.contains(']');
        if open != close {
            return Err(());
        }
        if open {
            check_bracketed_netloc(&netloc)?;
        }
    }
    let mut fragment = String::new();
    if let Some((u, f)) = url.split_once('#') {
        fragment = f.to_owned();
        url = u.to_owned();
    }
    if let Some((u, _query)) = url.split_once('?') {
        url = u.to_owned();
    }
    // urlparse also splits ;params off the last path segment.
    const USES_PARAMS: [&str; 16] = [
        "", "ftp", "hdl", "prospero", "http", "imap", "https", "shttp", "rtsp", "rtsps", "rtspu",
        "sip", "sips", "mms", "sftp", "tel",
    ];
    if USES_PARAMS.contains(&scheme.as_str()) && url.contains(';') {
        let cut = match url.rfind('/') {
            Some(slash) => url[slash..].find(';').map(|i| i + slash),
            None => url.find(';'),
        };
        if let Some(i) = cut {
            url.truncate(i);
        }
    }
    Ok(Url {
        scheme,
        netloc,
        path: url,
        fragment,
    })
}

/// Python's `_check_bracketed_netloc`: the host inside `[...]` must be an
/// IPv6 address or an IPvFuture literal.
fn check_bracketed_netloc(netloc: &str) -> Result<(), ()> {
    let host_port = netloc.rsplit_once('@').map_or(netloc, |(_, h)| h);
    let host = match host_port.split_once('[') {
        Some((before, bracketed)) => {
            if !before.is_empty() {
                return Err(());
            }
            let (h, port) = bracketed.split_once(']').unwrap_or((bracketed, ""));
            if !port.is_empty() && !port.starts_with(':') {
                return Err(());
            }
            h
        }
        None => host_port.split_once(':').map_or(host_port, |(h, _)| h),
    };
    if host.starts_with(['v', 'V']) {
        let rest = &host[1..];
        let (hex, tail) = rest.split_once('.').ok_or(())?;
        if hex.is_empty() || !hex.bytes().all(|b| b.is_ascii_hexdigit()) || tail.is_empty() {
            return Err(());
        }
        return Ok(());
    }
    let addr = match host.split_once('%') {
        Some((a, zone)) if !zone.is_empty() && !zone.contains('/') => a,
        Some(_) => return Err(()),
        None => host,
    };
    addr.parse::<std::net::Ipv6Addr>()
        .map(|_| ())
        .map_err(|_| ())
}

/// The path of a URL, or `""` when there is none or the URL cannot be
/// parsed.
pub(super) fn url_path(url: &str) -> String {
    urlparse(strip(url, None))
        .map(|u| u.path)
        .unwrap_or_default()
}

/// Python's `urllib.parse.unquote`: `%XX` escapes decoded as UTF-8, invalid
/// bytes replaced.
pub(super) fn unquote(s: &str) -> String {
    if !s.contains('%') {
        return s.to_owned();
    }
    let b = s.as_bytes();
    let mut bytes = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%'
            && i + 2 < b.len()
            && b[i + 1].is_ascii_hexdigit()
            && b[i + 2].is_ascii_hexdigit()
        {
            let hex = std::str::from_utf8(&b[i + 1..i + 3]).unwrap_or("00");
            bytes.push(u8::from_str_radix(hex, 16).unwrap_or(0));
            i += 3;
        } else {
            bytes.push(b[i]);
            i += 1;
        }
    }
    String::from_utf8_lossy(&bytes).into_owned()
}
