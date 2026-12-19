//! Step 06's log prints each locus of `og cdna scan` as "SPLICED READS
//! ...". The report's caveat (og-render's `CDNA_SCAN_NOTE`) says such a
//! locus only suggests spliced DNA, because the scan does not tie the
//! junctions to one transcript, so a deletion or an alignment artifact can
//! look the same. The log line must say so too, word for word, and not read
//! as plain contamination.

use std::path::{Path, PathBuf};

/// The limit the report's caveat states, as the log line must state it.
const LIMIT: &str = "the scan does not tie the junctions to one transcript, \
    so a deletion or an alignment artifact can look the same";

fn crate_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

/// The scan's log on the synthetic spliced fixture (one locus).
fn scan_log(name: &str) -> String {
    let data = crate_dir().join("tests/data/reads/in");
    let dir =
        std::env::temp_dir().join(format!("og-bam-scan-caveat-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let arg = |p: &Path| p.to_string_lossy().into_owned();
    let argv = vec![
        "--bam".to_owned(),
        arg(&data.join("scan_spliced.bam")),
        "--exons".to_owned(),
        arg(&data.join("scan_exons.bed")),
        "--out".to_owned(),
        arg(&dir.join("scan.tsv")),
    ];
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let rc = og_bam::cdna::scan_cli(&argv, &mut out, &mut err);
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(rc, 0, "{}", String::from_utf8_lossy(&err));
    String::from_utf8(out).unwrap()
}

/// og-render's `CDNA_SCAN_NOTE`, read from its source (og-bam cannot depend
/// on og-render), with the string's line continuations joined.
fn report_note() -> String {
    let src = std::fs::read_to_string(crate_dir().join("../og-render/src/notes.rs")).unwrap();
    let start = src
        .find("pub const CDNA_SCAN_NOTE: &str = \"")
        .expect("CDNA_SCAN_NOTE in og-render");
    let rest = &src[start..];
    let body = &rest[rest.find('"').unwrap() + 1..];
    let body = &body[..body.find("\";").unwrap()];
    body.split("\\\n")
        .map(str::trim_start)
        .collect::<Vec<_>>()
        .join("")
}

#[test]
fn each_scan_locus_in_the_log_carries_the_report_caveat() {
    let log = scan_log("loci");
    let loci: Vec<&str> = log
        .lines()
        .filter(|l| l.contains("SPLICED READS"))
        .collect();
    assert!(!loci.is_empty(), "the fixture lists a locus: {log}");
    for line in loci {
        assert!(line.contains(LIMIT), "{line}");
        assert!(
            line.contains("suggests cDNA or plasmid contamination"),
            "{line}"
        );
        assert!(line.contains("check the reads"), "{line}");
    }
}

#[test]
fn the_log_limit_is_the_report_caveat_word_for_word() {
    let note = report_note();
    assert!(
        note.to_lowercase().contains(LIMIT),
        "og-render's CDNA_SCAN_NOTE no longer states the limit the scan log prints: {note}"
    );
    let log = scan_log("tie");
    assert!(log.contains(LIMIT), "{log}");
}
