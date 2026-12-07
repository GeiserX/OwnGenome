//! `og dev install-manifest logs`: the compare of two setup logs once
//! their volatile parts are masked.

use og_setup::install::keep::sha256_of;
use regex::Regex;
use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs;
use std::io::Write;
use std::sync::LazyLock;

static CURL_ROW: LazyLock<Regex> = LazyLock::new(|| {
    // A progress row of curl: a percentage, then sizes, speeds and times
    // only. curl 8 leaves a time it does not know blank, so the number of
    // fields varies.
    Regex::new(r"^\s*\d{1,3}(\s+(\d+(\.\d+)?[kMGTP]?|[\d-]*:[\d:-]*)){7,11}\s*$")
        .expect("a valid pattern")
});
static RETRY: LazyLock<Regex> = LazyLock::new(|| {
    // A download that failed and is tried again: fetch's notice for a file
    // or a checksum list. A rerun meets another server state, so these
    // lines come and go between two good runs. A check failure (`failed its
    // check`), the last `ERROR: could not download` and a pull retry stay
    // compared.
    Regex::new(r"^  (Checksum d|D)ownload attempt \d+/\d+ failed: \S").expect("a valid pattern")
});
/// curl's own message, `curl: (N) ...`. It is a retry's only when fetch's
/// retry notice comes next ([`masked_log`]): a curl failure with no notice
/// after it (an optional command's, a fallback's) stays compared.
/// Curl can omit the URL, so adjacency alone cannot tell a separate curl
/// command's diagnostic from the retry's diagnostic.
static CURL_ERROR: LazyLock<Regex> =
    LazyLock::new(|| Regex::new(r"^curl: \(\d+\) ").expect("a valid pattern"));

static PULL: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(
        r"^(Unable to find image '[^']+' locally$|[0-9a-f]{12}: (Pulling fs layer|Waiting|Downloading|Verifying Checksum|Download complete|Extracting|Pull complete|Already exists)|Digest: sha256:|Status: (Downloaded newer image|Image is up to date) for |\S+: Pulling from )",
    )
    .expect("a valid pattern")
});
static GIT_PROGRESS: LazyLock<Regex> = LazyLock::new(|| {
    // A progress row of git clone and checkout (`Receiving objects:  40%
    // (3/7)`, `Updating files:  96% (357/369)`, `remote: Total 391 ...`):
    // how far it got when the terminal was drawn, which two runs of the
    // same clone print at other points. Enumeration starts with no total,
    // so its rows are a bare count (`remote: Enumerating objects: 3`).
    Regex::new(
        r"^(remote: )?((Enumerating|Counting|Compressing|Receiving|Unpacking) objects|Resolving deltas|Updating files):\s+\d{1,3}% |^remote: Total \d+ |^(remote: )?Enumerating objects: \d+(, done\.)?$",
    )
    .expect("a valid pattern")
});
static STAGE: LazyLock<Regex> = LazyLock::new(|| {
    // The folder `mktemp -d <dir>/.<name>.XXXXXX` made: setup stages a
    // download or a clone there, under a new random name each run.
    Regex::new(r"/\.([A-Za-z0-9_-]+)\.[A-Za-z0-9]{6}/").expect("a valid pattern")
});
/// Mask the timing fields of Locityper's logger and its target/augment summaries.
/// Keep log levels, command paths, line order and every other message byte.
pub(super) fn locityper_log_digest(log: &str) -> String {
    static PREFIX: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"(?m)^\[[0-9]{2}:[0-9]{2}:[0-9]{2}( *(?:\x1b\[[0-9;]+m)? *(?:DEBUG|INFO|WARN|ERROR|TRACE)(?:\x1b\[[0-9;]+m)?\] )")
            .expect("a valid Locityper logger prefix")
    });
    static MESSAGE_TIME: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"(?m)^(\[<time>[^\n]*?\] (?:locityper v[^ \n]+ @ |Total time: |    Found ILP solution in ))(?:[0-9]{4}-[0-9]{2}-[0-9]{2} [0-9]{2}:[0-9]{2}:[0-9]{2}|[0-9]+:[0-9]{2}:[0-9]{2}\.[0-9]{3})$")
            .expect("a valid Locityper startup or duration line")
    });
    let log = PREFIX.replace_all(log, "[<time>$1");
    sha256_of(MESSAGE_TIME.replace_all(&log, "${1}<time>").as_bytes())
}

static DATE: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"\d{4}-\d{2}-\d{2}([T ]\d{2}:\d{2}(:\d{2}(\.\d+)?)?(Z|[+-]\d{2}:?\d{2})?)?")
        .expect("a valid pattern")
});

/// A line with each date or timestamp masked, but not a date inside a
/// name or a path, such as `release-2026-11-26.tar.gz` or
/// `releases/2026-11-26/x`: a letter, digit, `_`, `.`, `-` or `/` right
/// before it, or a letter, digit, `_` or `/` right after it, or a `.` or `-`
/// then a letter or digit, makes it part of the name. A `.` that ends a
/// sentence does not.
fn mask_dates(line: &str) -> String {
    let word = |c: char| c.is_alphanumeric() || c == '_';
    let mut out = String::with_capacity(line.len());
    let mut last = 0;
    for m in DATE.find_iter(line) {
        let before = line[..m.start()]
            .chars()
            .next_back()
            .is_some_and(|c| word(c) || matches!(c, '.' | '-' | '/'));
        let mut rest = line[m.end()..].chars();
        let after = match rest.next() {
            Some('.' | '-') => rest.next().is_some_and(word),
            c => c.is_some_and(|c| word(c) || c == '/'),
        };
        if before || after {
            continue;
        }
        out.push_str(&line[last..m.start()]);
        out.push_str("<time>");
        last = m.end();
    }
    out.push_str(&line[last..]);
    out
}

static MASKS: LazyLock<Vec<(Regex, &'static str)>> = LazyLock::new(|| {
    [
        // Side A's install occupies disk before side B runs. Keep the
        // status, any warning, and the measured path in the log comparison.
        (
            r"^(\[OK\] |WARNING: Only )\d+( GB free in )",
            "${1}<space>${2}",
        ),
        (r"\b\d{1,2}:\d{2}:\d{2}(?:\.\d{3,})?\b", "<time>"),
        // GATK uses a fresh hostname and reports the JVM's current heap.
        // Keep the diagnostics, masking only those per-container values.
        (
            r"^(.*\bjava\.net\.UnknownHostException: )[0-9a-f]{12}(?:: [0-9a-f]{12})?(: )",
            "${1}<container-id>${2}",
        ),
        (r"^(Runtime\.totalMemory\(\)=)\d+$", "${1}<bytes>"),
        // du reports allocated space, which can differ for identical files.
        (
            r"^(\[OK\] AnnotSV annotation data: .*/ \()\d+(?:[.,]\d+)?[KMGTPEZY]?(\))$",
            "${1}<space>${2}",
        ),
        (r"\b\d+(\.\d+)?\s?[kMGT]i?B/s\b", "<speed>"),
        (
            r"\b\d+(\.\d+)?\s?(ms|s|sec|secs|seconds|min|mins|minutes|h|hours)\b",
            "<duration>",
        ),
    ]
    .into_iter()
    .map(|(r, t)| (Regex::new(r).expect("a valid pattern"), t))
    .collect()
});

/// A setup log's lines with progress dropped and times masked, and the
/// download retries left out: fetch's retry notices, and each curl message
/// that a notice follows (other curl messages between them included).
fn masked_log(text: &str) -> Vec<String> {
    let lines: Vec<&str> = text
        .split(['\n', '\r'])
        .map(str::trim_end)
        .filter(|l| {
            !l.is_empty()
                && !CURL_ROW.is_match(l)
                && !l.trim_start().starts_with("% Total")
                && !l.trim_start().starts_with("Dload")
                && !PULL.is_match(l)
                && !GIT_PROGRESS.is_match(l.trim_start())
        })
        .collect();
    // From the end: whether the next line that is no curl message is a
    // retry notice.
    let mut notice_next = false;
    let mut keep = vec![true; lines.len()];
    for (i, l) in lines.iter().enumerate().rev() {
        if RETRY.is_match(l) {
            keep[i] = false;
            notice_next = true;
        } else if CURL_ERROR.is_match(l) {
            keep[i] = !notice_next;
        } else {
            notice_next = false;
        }
    }
    lines
        .iter()
        .zip(keep)
        .filter(|(_, k)| *k)
        .map(|(l, _)| {
            let l = STAGE.replace_all(l, "/.$1.XXXXXX/");
            MASKS.iter().fold(mask_dates(&l), |s, (re, to)| {
                re.replace_all(&s, *to).into_owned()
            })
        })
        .collect()
}

/// The missing list of a setup run: its summary and each item with its
/// retry command, in order.
fn missing_list(lines: &[String]) -> Vec<&str> {
    lines
        .iter()
        .map(String::as_str)
        .filter(|l| {
            l.starts_with("Missing (")
                || l.starts_with("  - ")
                || l.trim_start().starts_with("retry: ")
                || l.contains("Setup complete!")
                || l.contains("Setup finished:")
                || l.contains("exits with status")
        })
        .collect()
}

pub(super) fn logs_cli(args: &[String], out: &mut dyn Write) -> Result<u8, String> {
    let [a, b] = args else {
        return Err(String::new());
    };
    let read = |p: &str| {
        fs::read(p)
            .map(|v| String::from_utf8_lossy(&v).into_owned())
            .map_err(|e| format!("{p}: {e}"))
    };
    let (ta, tb) = (read(a)?, read(b)?);
    let (la, lb) = (masked_log(&ta), masked_log(&tb));
    let mut text = String::new();
    let mut bad = 0usize;
    // The missing list as it is: a mask would hide a date in a retry path.
    let lines = |t: &str| -> Vec<String> {
        t.split(['\n', '\r'])
            .map(str::trim_end)
            .filter(|l| !l.is_empty())
            .map(str::to_owned)
            .collect()
    };
    let (ua, ub) = (lines(&ta), lines(&tb));
    let (ma, mb) = (missing_list(&ua), missing_list(&ub));
    if ma != mb {
        bad += 1;
        let _ = writeln!(
            text,
            "DIFF\tmissing\tA: {}\tB: {}",
            ma.join(" | "),
            mb.join(" | ")
        );
    }
    // Lines in one log and not the other, counted, in the order they come.
    let mut count: HashMap<&str, i64> = HashMap::new();
    for l in &la {
        *count.entry(l).or_default() += 1;
    }
    for l in &lb {
        *count.entry(l).or_default() -= 1;
    }
    for (side, lines, sign) in [("A", &la, 1), ("B", &lb, -1)] {
        for l in lines.iter() {
            let c = count.get_mut(l.as_str()).expect("counted");
            if *c * sign > 0 {
                *c -= sign;
                bad += 1;
                let _ = writeln!(text, "DIFF\tlog\t{side} only\t{l}");
            }
        }
    }
    let _ = writeln!(
        text,
        "# {} lines in A, {} in B after masking: {bad} differences",
        la.len(),
        lb.len()
    );
    out.write_all(text.as_bytes())
        .map_err(|e| format!("stdout: {e}"))?;
    Ok(u8::from(bad > 0))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gatk_log_masks_container_hostname_clock_and_heap() {
        let first = "01:23:45.111 main ERROR Could not determine local host name java.net.UnknownHostException: 0123456789ab: 0123456789ab: Temporary failure in name resolution\n\
Caused by: java.net.UnknownHostException: 0123456789ab: Temporary failure in name resolution\n\
01:23:45.222 INFO  NativeLibraryLoader - Loading libgkl_compression.so\n\
Runtime.totalMemory()=100\n";
        let second = first
            .replace("0123456789ab", "ba9876543210")
            .replace(".111", ".333")
            .replace(".222", ".444")
            .replace("=100", "=200");
        assert_eq!(masked_log(first), masked_log(&second));
        let changed = second.replace(
            "Temporary failure in name resolution",
            "Name or service not known",
        );
        assert_ne!(masked_log(first), masked_log(&changed));
    }

    #[test]
    fn annotsv_log_masks_allocated_space_and_keeps_the_path() {
        let first = "[OK] AnnotSV annotation data: /data/annotsv_annotations/ (18G)";
        let second = first.replace("18G", "20G");
        assert_eq!(masked_log(first), masked_log(&second));
        assert_ne!(
            masked_log(first),
            masked_log(&second.replace("/data/", "/elsewhere/"))
        );
    }

    #[test]
    fn log_masks() {
        let l = masked_log(
            "2026-11-26T10:00:01Z start\r  % Total    % Received % Xferd  Average Speed   Time    Time     Time  Current\n                                 Dload  Upload   Total   Spent    Left  Speed\n100  1234  100  1234    0     0   5000      0 --:--:-- --:--:-- --:--:--  5012\ndone in 12 s at 3.4 MB/s\n",
        );
        assert_eq!(l, ["<time> start", "done in <duration> at <speed>"]);
        // curl 8 leaves a time it does not know blank; docker run says when
        // it pulls an image first, which only the first of two runs does.
        let l = masked_log(
            "100 192.3M 100 192.3M   0      0  9.51M      0   00:20   00:20          6.83M\n100 597.6k 100 597.6k   0      0 689.5k      0                              0\nUnable to find image 'staphb/bcftools:1.24' locally\nkept\n",
        );
        assert_eq!(l, ["kept"]);
        assert_eq!(
            masked_log(
                "[OK] 159 GB free in /data.\nWARNING: Only 32 GB free in /data. Need at least 50 GB for references.\n"
            ),
            [
                "[OK] <space> GB free in /data.",
                "WARNING: Only <space> GB free in /data. Need at least 50 GB for references.",
            ]
        );
        let l = masked_log("100 apples\n");
        assert_eq!(l, ["100 apples"]);
        // git clone's progress rows come at other points in two runs, and
        // the stage mktemp made has a new name each run.
        let l = masked_log(
            "Cloning into '/g/reference/.pypgx.oR0S9n/bundle'...\nremote: Enumerating objects: 3\rremote: Enumerating objects: 391, done.\nremote: Total 391 (delta 18), reused 5 (delta 0)\nReceiving objects:  40% (3/7)\rUpdating files:  96% (357/369)\rUpdating files: 100% (369/369), done.\nNote: switching to 'abc'.\n",
        );
        assert_eq!(
            l,
            [
                "Cloning into '/g/reference/.pypgx.XXXXXX/bundle'...",
                "Note: switching to 'abc'."
            ]
        );
        // A stage name is six characters after a hidden folder's name; a
        // longer one, or one under a visible name, is kept.
        // Only a bare count is progress: other enumeration text is compared.
        let l = masked_log("remote: Enumerating objects: 3 of 9 failed\n");
        assert_eq!(l, ["remote: Enumerating objects: 3 of 9 failed"]);
        let l = masked_log("kept /g/.cache.abcdefg/x and /g/pypgx.oR0S9n/x\n");
        assert_eq!(l, ["kept /g/.cache.abcdefg/x and /g/pypgx.oR0S9n/x"]);
    }
}
