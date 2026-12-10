//! Step 12 prints haplocheck's verdict, so a NO comes with the report's note:
//! it does not rule out contamination. The test runs the step's own awk
//! program on synthetic haplocheck reports.

use std::path::Path;
use std::process::Command;

use og_render::notes::HAPLOCHECK_NOTE;

/// The awk program step 12 runs on haplocheck's report.
fn program() -> String {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../scripts/12-mito-haplogroup.sh");
    let s = std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()));
    let from = s
        .find("if [ -s \"$CHECK\" ]; then")
        .expect("step 12 reads haplocheck's report");
    let open = "awk -F'\\t' '";
    let start = from + s[from..].find(open).expect("an awk program") + open.len();
    let end = start + s[start..].find("' \"$CHECK\"").expect("run on the report");
    s[start..end].to_owned()
}

fn verdict(status: &str) -> String {
    let dir = std::env::temp_dir().join(format!(
        "og-render-haplocheck-{}-{status}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let report = dir.join("S_haplocheck.txt");
    std::fs::write(
        &report,
        format!(
            "\"Sample\"\t\"Contamination Status\"\t\"Contamination Level\"\n\"S\"\t\"{status}\"\t\"0.00\"\n"
        ),
    )
    .unwrap();
    let out = Command::new("awk")
        .arg("-F\t")
        .arg(program())
        .arg(&report)
        .output()
        .expect("awk runs");
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    std::fs::remove_dir_all(&dir).ok();
    String::from_utf8(out.stdout).unwrap()
}

#[test]
fn a_negative_haplocheck_prints_what_it_does_not_rule_out() {
    let out = verdict("NO");
    assert!(
        out.contains("Contamination (haplocheck): NO (level 0.00)"),
        "{out}"
    );
    assert!(
        out.lines().any(|l| l == HAPLOCHECK_NOTE),
        "step 12 prints a NO without the note: {out}"
    );
}

#[test]
fn a_positive_haplocheck_keeps_its_own_warning_and_no_negative_note() {
    let out = verdict("YES");
    assert!(
        out.contains("Haplocheck found evidence of mixed mitochondrial lineages."),
        "{out}"
    );
    assert!(!out.contains(HAPLOCHECK_NOTE), "{out}");
}
