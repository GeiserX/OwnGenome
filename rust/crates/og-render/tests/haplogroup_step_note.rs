//! Steps 12 and 37 print the haplogroup in their own output, so they print
//! the report's one-line note with it: a haplogroup follows one line of
//! ancestry only and does not give ethnicity or overall ancestry. The note
//! goes with a haplogroup that was called, once, and never with a no-call.
//!
//! - Step 12 and the Nextflow mitochondrial task print through
//!   `bin/haplogrep3-call`: the called haplogroup and the note, or "not
//!   called" and no note for an empty or header-only table, and never the
//!   table's other columns. The tests run each one's own line, cut from the
//!   script, as its bash runs it.
//! - Step 37 prints the note under a Yleaf call unless `og y tree-place`
//!   printed it already under a placement. The test runs the step's own
//!   lines on `og y tree-place` output from the y-tree-place goldens.

use std::path::{Path, PathBuf};
use std::process::Command;

use og_render::notes::{MT_HAPLOGROUP_NOTE, Y_HAPLOGROUP_NOTE};

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

fn repo_file(rel: &str) -> String {
    let p = repo().join(rel);
    std::fs::read_to_string(&p).unwrap_or_else(|e| panic!("{}: {e}", p.display()))
}

/// The one line of `text` that contains `marker`.
fn line_with(text: &str, marker: &str, what: &str) -> String {
    let lines: Vec<&str> = text.lines().filter(|l| l.contains(marker)).collect();
    assert_eq!(lines.len(), 1, "{what}: no single line with {marker}");
    lines[0].trim().to_owned()
}

/// Runs `script` with bash in `dir`, the repository's bin/ first on PATH;
/// gives its stdout.
fn bash(dir: &Path, script: &str, env: &[(&str, &str)]) -> String {
    let path = format!(
        "{}:{}",
        repo().join("bin").display(),
        std::env::var("PATH").unwrap_or_default()
    );
    let out = Command::new("bash")
        .arg("-c")
        .arg(script)
        .current_dir(dir)
        .env("PATH", path)
        .envs(env.iter().copied())
        .output()
        .expect("bash");
    assert!(out.status.success(), "{script}: {out:?}");
    String::from_utf8(out.stdout).unwrap()
}

fn scratch(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-hg-note-{}-{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

const HEAD: &str = "\"SampleID\"\t\"Haplogroup\"\t\"Rank\"\t\"Quality\"\t\"Range\"\t\"Not_Found_Polys\"\t\"Found_Polys\"\n";

/// haplogrep3's table with --extend-report: a call, the header alone, an
/// empty file, and a row whose haplogroup is empty, "." or "NA"; and what the
/// step prints for each. `crlf` has Windows line ends and Quality last.
fn mito_cases() -> [(&'static str, String, String); 7] {
    let call = format!(
        "{HEAD}\"PRIVATE-ID-7\"\t\"H1a\"\t\"1\"\t\"0.9512\"\t\"1-16569\"\t\"16519C\"\t\"73G 263G 750G\"\n"
    );
    let no_call = |hg: &str| {
        format!("{HEAD}\"PRIVATE-ID-7\"\t\"{hg}\"\t\"1\"\t\"0.0\"\t\"1-16569\"\t\"\"\t\"73G\"\n")
    };
    let not_called =
        "Haplogroup: not called (haplogrep3 wrote no haplogroup in S_haplogroup.txt)\n".to_owned();
    [
        ("blank", no_call(""), not_called.clone()),
        ("dot", no_call("."), not_called.clone()),
        ("na", no_call("NA"), not_called.clone()),
        (
            "call",
            call,
            format!("Haplogroup: H1a (quality 0.9512)\n{MT_HAPLOGROUP_NOTE}\n"),
        ),
        (
            "crlf",
            "\"SampleID\"\t\"Haplogroup\"\t\"Quality\"\r\n\"PRIVATE-ID-7\"\t\"H1a\"\t\"0.9512\"\r\n"
                .to_owned(),
            format!("Haplogroup: H1a (quality 0.9512)\n{MT_HAPLOGROUP_NOTE}\n"),
        ),
        ("header", HEAD.to_owned(), not_called.clone()),
        ("empty", String::new(), not_called),
    ]
}

#[test]
fn step_12_prints_a_called_haplogroup_with_its_note_and_a_no_call_without() {
    let s = repo_file("scripts/12-mito-haplogroup.sh");
    let line = line_with(&s, "haplogrep3-call\" ", "scripts/12-mito-haplogroup.sh");
    for (tag, table, want) in mito_cases() {
        let d = scratch(&format!("12-{tag}"));
        std::fs::write(d.join("S_haplogroup.txt"), table).unwrap();
        let root = repo().display().to_string();
        let got = bash(
            &d,
            &line,
            &[("PGP_ROOT", &root), ("OUTPUT_DIR", "."), ("SAMPLE", "S")],
        );
        // step 12 names the file by its path
        assert_eq!(got.replace("./S_haplogroup", "S_haplogroup"), want, "{tag}");
        assert!(
            !got.contains("PRIVATE-ID-7") && !got.contains("73G"),
            "{tag}: {got}"
        );
        let _ = std::fs::remove_dir_all(&d);
    }
}

#[test]
fn the_nextflow_mito_task_prints_only_the_haplogroup_and_its_note() {
    // The task's own line, as its bash runs it: Groovy's \$ is the shell's $.
    let s = repo_file("modules/local/mito_haplogroup/main.nf");
    let line = line_with(
        &s,
        "command -v haplogrep3-call)",
        "modules/local/mito_haplogroup/main.nf",
    )
    .replace("\\$", "$")
    .replace("${meta.id}", "S");
    for (tag, table, want) in mito_cases() {
        let d = scratch(&format!("nf-{tag}"));
        std::fs::write(d.join("S_haplogroup.txt"), table).unwrap();
        let got = bash(&d, &line, &[]);
        assert_eq!(got, want, "{tag}");
        let _ = std::fs::remove_dir_all(&d);
    }
}

/// Step 37's lines from the tree line to the note, as its bash runs them.
fn step_37_tail() -> String {
    let s = repo_file("scripts/37-y-haplogroup.sh");
    let start = s
        .find("echo \"$TREE_LINE\"")
        .expect("step 37 prints the tree line");
    let end = start
        + s[start..]
            .find("echo \"Results: ${OUT}\"")
            .expect("step 37 prints its results after the note");
    s[start..end].to_owned()
}

#[test]
fn step_37_prints_the_y_note_once_with_a_haplogroup_and_never_with_a_double_no_call() {
    assert!(
        repo_file("scripts/37-y-haplogroup.sh")
            .contains(&format!("Y_NOTE=\"{Y_HAPLOGROUP_NOTE}\"")),
        "scripts/37-y-haplogroup.sh: the note is not the report's, word for word"
    );
    let golden = |case: &str| repo_file(&format!("tests/parity/golden/y-tree-place/{case}/stdout"));
    let placed = golden("big-0");
    let none = golden("none");
    assert!(placed.contains(Y_HAPLOGROUP_NOTE) && !none.contains(Y_HAPLOGROUP_NOTE));
    // The no-tree line names the tree folder: a GENOME_DIR with " (level 2)"
    // in its path is no placement.
    let no_tree = "Current tree: not installed (/data/run (level 2)/reference/yleaf-x/data/ytree); \
                   run scripts/setup.sh --yleaf-data /data/run (level 2) to add it";
    let d = scratch("37");
    for (what, hg, tree_line, notes) in [
        ("a Yleaf call, no current tree", "R-M269", no_tree, 1),
        (
            "a Yleaf call and a placement",
            "R-M269",
            placed.trim_end(),
            1,
        ),
        ("no Yleaf call, a placement", "NA", placed.trim_end(), 1),
        ("no Yleaf call, no derived branch", "NA", none.trim_end(), 0),
    ] {
        let got = bash(&d, &step_37_tail(), &[("HG", hg), ("TREE_LINE", tree_line)]);
        assert_eq!(
            got.matches(Y_HAPLOGROUP_NOTE).count(),
            notes,
            "{what}: {got}"
        );
    }
    let _ = std::fs::remove_dir_all(&d);
}

/// Step 37 reads an empty or "." haplogroup of Yleaf's table as NA, so it
/// prints no haplogroup and no note, and the marker count stays in its place.
#[test]
fn step_37_reads_a_missing_haplogroup_as_a_no_call() {
    let s = repo_file("scripts/37-y-haplogroup.sh");
    let start = s
        .find("read -r HG MARKERS QC")
        .expect("step 37 reads the table");
    let end = start + s[start..].find("\"$OUT\")\n").expect("the table's name") + 8;
    let read = format!("{}\necho \"$HG|$MARKERS|$QC\"", &s[start..end]);
    let d = scratch("37-read");
    for (hg, want) in [
        ("R-M269", "R-M269|12|0.95\n"),
        ("NA", "NA|12|0.95\n"),
        ("", "NA|12|0.95\n"),
        (".", "NA|12|0.95\n"),
    ] {
        std::fs::write(
            d.join("t.tsv"),
            format!("Sample_name\tHg\tValid_markers\tQC-score\nS\t{hg}\t12\t0.95\n"),
        )
        .unwrap();
        assert_eq!(bash(&d, &read, &[("OUT", "t.tsv")]), want, "{hg:?}");
    }
    let _ = std::fs::remove_dir_all(&d);
}
