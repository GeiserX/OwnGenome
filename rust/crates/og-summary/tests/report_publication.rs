//! Step 24 publishes the HTML report with its summary; the text report
//! (generate-report.sh) collects the summary again and publishes it without
//! HTML. The published set stays coherent:
//!
//! 1. A text report whose summary says what step 24's said (only
//!    `generated_utc` moved) keeps step 24's summary and HTML published,
//!    and writes its text report.
//! 2. A text report whose summary says something else replaces the summary
//!    and drops the HTML, which was rendered from the summary before.

use og_summary::publication::{Publication, report, start};
use pycompat::json::Value;
use std::fs;
use std::path::{Path, PathBuf};

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!(
        "og-report-publication-{}-{tag}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(d.join("sample1")).unwrap();
    d
}

fn summary(at: &str, verdict: &str) -> String {
    format!(
        "{{\"run_id\": \"r1\", \"generated_utc\": \"{at}\", \"sections\": {{\"clinvar\": {{\"verdict\": \"{verdict}\"}}}}}}\n"
    )
}

/// A stage as a renderer leaves it: the summary, the search index, the
/// charts, the text report and, from step 24, the HTML.
fn stage(root: &Path, name: &str, summary: &str, html: Option<&str>) -> PathBuf {
    let s = root.join(name);
    fs::create_dir_all(&s).unwrap();
    fs::write(s.join("summary.json"), summary).unwrap();
    fs::write(s.join("sample1_search_index.json"), "{\"genes\": []}\n").unwrap();
    fs::write(s.join("sample1_charts.json"), "{}\n").unwrap();
    fs::write(s.join("sample1_report.txt"), format!("text from {name}\n")).unwrap();
    if let Some(h) = html {
        fs::write(s.join("sample1_report.html"), h).unwrap();
    }
    s
}

fn published(dir: &Path, key: &str) -> Option<Value> {
    Publication::read(dir).unwrap().unwrap().value(key).cloned()
}

#[test]
fn a_text_report_of_unchanged_data_keeps_the_html_and_one_of_new_data_drops_it() {
    let root = scratch("coherent");
    let dir = root.join("sample1");
    start(&dir, "r1").unwrap();
    let s24 = stage(
        &root,
        "s24",
        &summary("2026-01-01 10:00 UTC", "none"),
        Some("<html>none</html>"),
    );
    assert!(report(&dir, "r1", &s24).unwrap());
    let html = published(&dir, "html");
    assert_eq!(html, Some(Value::Str("<html>none</html>".into())));
    let first = published(&dir, "summary");

    let disk_html = dir.join("sample1_report.html");
    let disk_summary = dir.join("summary.json");
    let original = fs::read(&disk_summary).unwrap();

    // 1. The same data, collected a minute later.
    let same = stage(
        &root,
        "same",
        &summary("2026-01-01 10:01 UTC", "none"),
        None,
    );
    assert!(report(&dir, "r1", &same).unwrap());
    assert_eq!(
        published(&dir, "html"),
        html,
        "the HTML of unchanged data was dropped"
    );
    assert_eq!(
        published(&dir, "summary"),
        first,
        "the summary beside the HTML changed"
    );
    assert_eq!(
        fs::read_to_string(dir.join("sample1_report.txt")).unwrap(),
        "text from same\n"
    );

    assert_eq!(fs::read(&disk_summary).unwrap(), original);
    assert_eq!(fs::read_to_string(&disk_html).unwrap(), "<html>none</html>");

    // 2. Other data: the HTML no longer matches the summary.
    let other = stage(
        &root,
        "other",
        &summary("2026-01-01 10:02 UTC", "hit"),
        None,
    );
    assert!(report(&dir, "r1", &other).unwrap());
    assert_eq!(
        published(&dir, "html"),
        None,
        "an HTML of other data stayed published"
    );
    assert!(!disk_html.exists(), "stale HTML is still on disk");
    assert_eq!(
        fs::read(&disk_summary).unwrap(),
        fs::read(other.join("summary.json")).unwrap()
    );
    let now = published(&dir, "summary").unwrap();
    assert!(
        matches!(&now, Value::Object(o) if o.get("generated_utc") == Some(&Value::Str("2026-01-01 10:02 UTC".into()))),
        "the new summary was not published: {now:?}"
    );
    let _ = fs::remove_dir_all(&root);
}

fn standalone(dir: &Path, stage: &Path) -> u8 {
    let args = [
        "standalone".to_string(),
        dir.to_str().unwrap().to_string(),
        stage.to_str().unwrap().to_string(),
    ];
    og_summary::publication::cli(&args, &mut Vec::new(), &mut Vec::new())
}

#[test]
fn a_legacy_summary_and_index_do_not_prove_which_html_was_rendered() {
    let root = scratch("legacy");
    let dir = root.join("sample1");
    let html = dir.join("sample1_report.html");
    let old = stage(&root, "old", &summary("before", "none"), Some("old page"));
    assert_eq!(standalone(&dir, &old), 0);
    let current = summary("after", "changed");
    // The old text renderer overwrote only the summary. The index did not change.
    fs::write(dir.join("summary.json"), &current).unwrap();
    let text = stage(&root, "text", &current, None);
    assert_ne!(standalone(&dir, &text), 0);
    assert!(!html.exists());
    let both = stage(&root, "both", &current, Some("new page"));
    assert_eq!(standalone(&dir, &both), 0);
    assert_eq!(fs::read_to_string(&html).unwrap(), "new page");
    start(&dir, "later").unwrap();
    assert_ne!(standalone(&dir, &both), 0);
    fs::remove_dir_all(root).unwrap();
}
