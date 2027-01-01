//! `og dev reuse check` (docs/design/cache-keys.md, "Enforcement"):
//!
//! 1. This checkout passes against its baseline and allowlist.
//! 2. Each case the design note lists, planted in a copy of its file, is
//!    caught by its pattern (the Guard self-test).
//! 3. Against a base commit, in a planted git repository: a step whose log
//!    text changed needs no raised CACHE_RECIPE; a command change without
//!    one fails; a raise, or a `Cache-Recipe: same` trailer, passes; a
//!    change to a library function the step calls fails, to one it does not
//!    call passes; a change to an awk program or a `bin/` helper the step
//!    runs fails; `Cache-Recipe: same all` passes a change to every step;
//!    and a baseline that grew fails.
//! 4. An mtime read with `stat` or `date -r`, and a skip by `return 0`,
//!    are sites.
//! 5. A time anywhere in a `stat` format and a negated skip
//!    (`[ ! -s "$OUT" ] || exit 0`) are sites, and a `cache_require`
//!    covers the read of its own path, not another path in its function.
//! 6. A message line that also runs a command needs a raise; a dropped
//!    CACHE_RECIPE fails; a require after the read, in another function, in
//!    a message, in a here-document or a quote, or one that does not stop
//!    covers nothing; a new bypass in an old site's place is a new site.
//! 7. A keyed step that reads a known input its rows in the inputs table do
//!    not declare fails, and so does an inline declaration; a declared read,
//!    a presence test and a message pass.
//! 8. A command after `else`, `elif`, `fi` or `done` on the same line is in
//!    the branch it runs in; the text of a here-document or of a string over
//!    several lines counts as it stands; a removed library function counts;
//!    and a folder with nothing to check fails.
//! 9. Guard compares a pull request with the first parent of the merge it
//!    tests.

use og_dev::reuse;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

fn check(args: &[&str]) -> (u8, String) {
    let args: Vec<String> = args.iter().map(|s| (*s).to_owned()).collect();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let rc = reuse::cli(&args, &mut out, &mut err);
    (
        rc,
        format!(
            "{}{}",
            String::from_utf8_lossy(&out),
            String::from_utf8_lossy(&err)
        ),
    )
}

#[test]
fn this_checkout_passes() {
    let root = repo();
    let (rc, out) = check(&["check", "--root", root.to_str().unwrap()]);
    assert_eq!(rc, 0, "{out}");
}

#[test]
fn every_listed_case_is_caught() {
    let root = repo();
    let (rc, out) = check(&["check", "--self-test", "--root", root.to_str().unwrap()]);
    assert_eq!(rc, 0, "{out}");
    assert!(
        out.contains("each of the 7 planted cases was caught"),
        "{out}"
    );
}

#[test]
fn a_plant_with_cache_require_is_not_a_site() {
    let root = repo();
    let fixed = "planted_fixed() {\n  OUTSIDE=\"${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv\"\n  cache_require outside_calls \"$OUTSIDE\" \"scripts/36-pgx-consensus.sh ${SAMPLE}\"\n}\n";
    let got = reuse::check_file(&root, "scripts/07-pharmacogenomics.sh", fixed, "").unwrap();
    // No new site; the require also covers the file's own OUTSIDE= line.
    assert!(!got.iter().any(|p| p.contains(": a new site: ")), "{got:?}");
    // Control: without the require the same plant is one.
    let bare: String = fixed
        .split_inclusive('\n')
        .filter(|l| !l.contains("cache_require"))
        .collect();
    let got = reuse::check_file(&root, "scripts/07-pharmacogenomics.sh", &bare, "").unwrap();
    assert!(got.iter().any(|p| p.contains(": a new site: ")), "{got:?}");
}

struct Git(PathBuf);

impl Git {
    fn new(tag: &str) -> Git {
        let d = std::env::temp_dir().join(format!("og-reuse-{}-{tag}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(d.join("scripts/lib")).unwrap();
        fs::create_dir_all(d.join("tests")).unwrap();
        let g = Git(d);
        g.run(&["init", "-q"]);
        g.write(
            "scripts/lib/common.sh",
            "# common\n. \"${PGP_ROOT}/scripts/lib/cache.sh\"\nhelper() {\n  sort -u \"$1\"\n}\nother() {\n  wc -l \"$1\"\n}\n",
        );
        g.write("scripts/lib/cache.sh", "cache_hit() { :; }\n");
        g.write("scripts/lib/pick.awk", "{ print $1 }\n");
        fs::create_dir_all(g.0.join("bin")).unwrap();
        g.write("bin/tidy", "#!/bin/sh\nsort -u \"$1\"\n");
        g.write(
            "scripts/30-step.sh",
            "#!/usr/bin/env bash\n. lib/common.sh\nCACHE_RECIPE=1\nawk -f \"${PGP_ROOT}/scripts/lib/pick.awk\" in.txt | \"${PGP_ROOT}/bin/tidy\" > out.txt\n",
        );
        g.write(
            "scripts/29-step.sh",
            "#!/usr/bin/env bash\n. lib/common.sh\nCACHE_RECIPE=1\necho \"Calling ${SAMPLE}\"\nhelper in.txt > out.txt\n",
        );
        g.write(
            "tests/reuse-baseline.tsv",
            "file\tfunction\tpattern\tsite\nscripts/x.sh\tmain\tnt\tif [ a -nt b ]; then :; fi\n",
        );
        g.write("scripts/x.sh", "if [ a -nt b ]; then :; fi\n");
        g.commit("base");
        g
    }
    fn run(&self, args: &[&str]) -> String {
        let out = Command::new("git")
            .arg("-C")
            .arg(&self.0)
            .args([
                "-c",
                "user.name=t",
                "-c",
                "user.email=t@example.invalid",
                "-c",
                "commit.gpgsign=false",
            ])
            .args(args)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        String::from_utf8_lossy(&out.stdout).trim().to_owned()
    }
    fn write(&self, rel: &str, body: &str) {
        fs::write(self.0.join(rel), body).unwrap();
    }
    fn edit(&self, rel: &str, old: &str, new: &str) {
        let t = fs::read_to_string(self.0.join(rel)).unwrap();
        assert!(t.contains(old), "{rel} lacks {old:?}");
        self.write(rel, &t.replacen(old, new, 1));
    }
    fn commit(&self, msg: &str) {
        self.run(&["add", "-A"]);
        self.run(&["commit", "-q", "-m", msg]);
    }
    fn problems(&self, base: &str) -> Vec<String> {
        reuse::recipe_check(&self.0, base).unwrap()
    }
}

impl Drop for Git {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn a_log_text_edit_needs_no_raise() {
    let g = Git::new("log");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit(
        "scripts/29-step.sh",
        "echo \"Calling ${SAMPLE}\"",
        "echo \"Calling ${SAMPLE} now\" >&2\n# a new comment",
    );
    g.commit("wording");
    assert!(g.problems(&base).is_empty());
}

#[test]
fn a_command_change_needs_a_raise_or_a_trailer() {
    let g = Git::new("cmd");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit(
        "scripts/29-step.sh",
        "helper in.txt > out.txt",
        "helper in.txt | head > out.txt",
    );
    g.commit("change the command");
    let p = g.problems(&base);
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(
        p[0].contains("scripts/29-step.sh") && p[0].contains("CACHE_RECIPE stays 1"),
        "{p:?}"
    );
    // A message line that writes into a file is a command, not a message.
    let g2 = Git::new("echo-file");
    let base2 = g2.run(&["rev-parse", "HEAD"]);
    g2.edit(
        "scripts/29-step.sh",
        "echo \"Calling ${SAMPLE}\"",
        "echo \"Calling ${SAMPLE}\" > out.txt",
    );
    g2.commit("write the message into the output");
    assert_eq!(g2.problems(&base2).len(), 1);
    // The raise passes.
    g.edit("scripts/29-step.sh", "CACHE_RECIPE=1", "CACHE_RECIPE=2");
    g.commit("raise");
    assert!(g.problems(&base).is_empty());
}

#[test]
fn a_trailer_lets_a_change_that_cannot_alter_the_output_pass() {
    let g = Git::new("trailer");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit(
        "scripts/29-step.sh",
        "helper in.txt > out.txt",
        "helper ./in.txt > out.txt",
    );
    g.commit("same file, other spelling\n\nCache-Recipe: same 29 (the same file, named with ./)");
    assert!(g.problems(&base).is_empty());
    // A trailer with no reason does not count.
    let g = Git::new("trailer-empty");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit(
        "scripts/29-step.sh",
        "helper in.txt > out.txt",
        "helper ./in.txt > out.txt",
    );
    g.commit("no reason\n\nCache-Recipe: same 29 ()");
    assert_eq!(g.problems(&base).len(), 1);
}

#[test]
fn a_library_function_the_step_calls_counts_and_one_it_does_not_call_does_not() {
    let g = Git::new("lib");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit("scripts/lib/common.sh", "  wc -l \"$1\"", "  wc -c \"$1\"");
    g.commit("other() changes");
    assert!(
        g.problems(&base).is_empty(),
        "the step does not call other()"
    );
    g.edit("scripts/lib/common.sh", "  sort -u \"$1\"", "  sort \"$1\"");
    g.commit("helper() changes");
    let p = g.problems(&base);
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(p[0].contains("helper"), "{p:?}");
}

#[test]
fn a_step_that_takes_up_receipts_needs_no_raise() {
    let g = Git::new("new");
    g.edit("scripts/29-step.sh", "CACHE_RECIPE=1\n", "");
    g.commit("before receipts");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit(
        "scripts/29-step.sh",
        "helper in.txt",
        "CACHE_RECIPE=1\nhelper in.txt",
    );
    g.commit("take up receipts");
    assert!(g.problems(&base).is_empty());
}

#[test]
fn a_baseline_that_grew_since_the_base_fails() {
    let g = Git::new("grow");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.write(
        "scripts/x.sh",
        "if [ a -nt b ]; then :; fi\nif [ c -nt d ]; then :; fi\n",
    );
    g.write(
        "tests/reuse-baseline.tsv",
        "file\tfunction\tpattern\tsite\nscripts/x.sh\tmain\tnt\tif [ a -nt b ]; then :; fi\nscripts/x.sh\tmain\tnt\tif [ c -nt d ]; then :; fi\n",
    );
    g.commit("grow");
    let (rc, out) = check(&["check", "--root", g.0.to_str().unwrap(), "--base", &base]);
    assert_eq!(rc, 1, "{out}");
    assert!(out.contains("grew from 0 to 1"), "{out}");
    // Without --base only the sites are compared, and they match.
    let (rc, out) = check(&["check", "--root", g.0.to_str().unwrap()]);
    assert_eq!(rc, 0, "{out}");
}

#[test]
fn a_helper_the_step_runs_counts() {
    let g = Git::new("awk");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.write("scripts/lib/pick.awk", "# a comment\n{ print $1 }\n");
    g.commit("a comment in the awk program");
    assert!(g.problems(&base).is_empty());
    g.write("scripts/lib/pick.awk", "{ print $2 }\n");
    g.commit("the awk program changes");
    let p = g.problems(&base);
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(
        p[0].contains("scripts/30-step.sh") && p[0].contains("scripts/lib/pick.awk"),
        "{p:?}"
    );
    let g = Git::new("bin");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit("bin/tidy", "sort -u", "sort");
    g.commit("the bin helper changes");
    let p = g.problems(&base);
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(p[0].contains("bin/tidy"), "{p:?}");
}

#[test]
fn a_recipe_trailer_cannot_cover_another_commit() {
    for scope in ["all", "29", "29-step.sh"] {
        let g = Git::new(&format!("covered-{scope}"));
        let base = g.run(&["rev-parse", "HEAD"]);
        g.edit("scripts/29-step.sh", "helper in.txt", "helper ./in.txt");
        g.commit(&format!(
            "spell the path out\n\nCache-Recipe: same {scope} (same file)"
        ));
        assert!(g.problems(&base).is_empty());
        g.edit("scripts/lib/common.sh", "sort -u", "sort");
        g.commit("retain duplicate records");
        let p = g.problems(&base);
        assert_eq!(p.len(), 1, "{scope}: {p:?}");
        assert!(p[0].contains("scripts/lib/common.sh"), "{p:?}");
    }
}

#[test]
fn a_later_trailer_cannot_excuse_an_earlier_edit_to_the_same_file() {
    let g = Git::new("same-file");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit(
        "scripts/29-step.sh",
        "helper in.txt",
        "helper in.txt | head",
    );
    g.commit("keep only the first lines");
    g.edit("scripts/29-step.sh", "helper in.txt", "helper ./in.txt");
    g.commit("spell the path out\n\nCache-Recipe: same 29 (same file)");
    assert_eq!(g.problems(&base).len(), 1);
}

#[test]
fn same_all_does_not_excuse_a_sibling_or_a_removed_recipe() {
    let g = Git::new("all-sibling");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit("bin/tidy", "sort -u", "LC_ALL=C sort -u");
    g.commit("pin the existing locale\n\nCache-Recipe: same all (already the C locale)");
    g.edit(
        "scripts/29-step.sh",
        "helper in.txt",
        "helper in.txt | head",
    );
    g.commit("keep only the first lines");
    let p = g.problems(&base);
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(p[0].contains("29-step.sh"), "{p:?}");
    g.edit("scripts/29-step.sh", "CACHE_RECIPE=1\n", "");
    g.commit("drop the recipe\n\nCache-Recipe: same all (same output)");
    assert!(g.problems(&base).iter().any(|p| p.contains("gone now")));
}

#[test]
fn each_changed_path_can_have_its_own_trailer() {
    let g = Git::new("two-good");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit("scripts/29-step.sh", "helper in.txt", "helper ./in.txt");
    g.commit("spell the path out\n\nCache-Recipe: same 29 (same file)");
    g.edit("bin/tidy", "sort -u", "LC_ALL=C sort -u");
    g.commit("pin the existing locale\n\nCache-Recipe: same 30 (already the C locale)");
    g.write("notes.md", "No change to output.\n");
    g.commit("docs");
    assert!(g.problems(&base).is_empty());
}

#[test]
fn a_merge_inheriting_the_file_needs_no_duplicate_trailer() {
    let g = Git::new("merge");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit("scripts/29-step.sh", "helper in.txt", "helper ./in.txt");
    g.commit("use a relative path\n\nCache-Recipe: same 29 (same file)");
    let merge = g.run(&[
        "commit-tree",
        "HEAD^{tree}",
        "-p",
        &base,
        "-p",
        "HEAD",
        "-m",
        "test merge",
    ]);
    g.run(&["update-ref", "HEAD", &merge]);
    assert!(g.problems(&base).is_empty());
    g.edit(
        "scripts/29-step.sh",
        "helper ./in.txt",
        "helper ./in.txt | head",
    );
    assert_eq!(g.problems(&base).len(), 1);
}

#[test]
fn same_all_lets_a_change_to_every_step_pass() {
    let g = Git::new("all");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit(
        "scripts/lib/common.sh",
        "  sort -u \"$1\"",
        "  LC_ALL=C sort -u \"$1\"",
    );
    g.edit("bin/tidy", "sort -u", "LC_ALL=C sort -u");
    g.commit("one locale\n\nCache-Recipe: same all (the C locale was already set by common.sh)");
    assert!(g.problems(&base).is_empty());
    let g = Git::new("all-empty");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit("bin/tidy", "sort -u", "LC_ALL=C sort -u");
    g.commit("no reason\n\nCache-Recipe: same all ()");
    assert_eq!(g.problems(&base).len(), 1);
}

#[test]
fn an_mtime_read_and_a_skip_by_return_are_sites() {
    let none = std::env::temp_dir().join(format!("og-reuse-{}-none", std::process::id()));
    let contract = reuse::contract_paths(&none);
    let text = "a() {\n  t=$(stat -c %Y \"$f\")\n}\nb() {\n  t=$(stat -f %m \"$f\")\n}\nc() {\n  if [ \"$(date -r \"$f\" +%s)\" -gt 0 ]; then :; fi\n}\nd() {\n  [ -s \"$OUT\" ] && return 0\n}\ne() {\n  if [ -s \"$OUT\" ]; then\n    return 0\n  fi\n}\nf() {\n  echo \"stat -c %Y is how\" >&2\n  [ -s \"$OUT\" ] && echo ok\n}\n";
    let mut found = reuse::Counts::new();
    reuse::scan_text("scripts/x.sh", text, &contract, &mut found);
    let got: Vec<(String, String)> = found
        .keys()
        .map(|(_, f, p, _)| (f.clone(), p.clone()))
        .collect();
    let want: Vec<(String, String)> = [
        ("a", "mtime-read"),
        ("b", "mtime-read"),
        ("c", "mtime-read"),
        ("d", "presence-skip"),
        ("e", "presence-skip"),
        ("f", "mtime-read"),
    ]
    .iter()
    .map(|(f, p)| ((*f).to_owned(), (*p).to_owned()))
    .collect();
    assert_eq!(got, want);
}

#[test]
fn a_time_inside_a_longer_stat_format_and_a_negated_skip_are_sites() {
    let none = std::env::temp_dir().join(format!("og-reuse-{}-none2", std::process::id()));
    let contract = reuse::contract_paths(&none);
    let text = "a() {\n  t=$(stat -c '%s %Y' \"$f\")\n}\nb() {\n  t=$(stat -f '%z %m' \"$f\")\n}\nc() {\n  t=$(stat --format=\"%n %Z\" \"$f\")\n}\nd() {\n  [ ! -s \"$OUT\" ] || exit 0\n}\ne() {\n  [[ ! -f \"$OUT\" ]] || return 0\n}\nf() {\n  n=$(stat -c '%s' \"$f\")\n  [ ! -s \"$OUT\" ] || echo present\n}\n";
    let mut found = reuse::Counts::new();
    reuse::scan_text("scripts/x.sh", text, &contract, &mut found);
    let got: Vec<(String, String)> = found
        .keys()
        .map(|(_, f, p, _)| (f.clone(), p.clone()))
        .collect();
    let want: Vec<(String, String)> = [
        ("a", "mtime-read"),
        ("b", "mtime-read"),
        ("c", "mtime-read"),
        ("d", "presence-skip"),
        ("e", "presence-skip"),
        ("f", "mtime-read"),
    ]
    .iter()
    .map(|(f, p)| ((*f).to_owned(), (*p).to_owned()))
    .collect();
    assert_eq!(
        got, want,
        "any stat call is a site (a size read gets an allowlist row); a test that only prints is not"
    );
}

/// Every way the scanner knows to read a file's time is a site, in a step
/// and in a Nextflow task, by the command: one function per form, any
/// `stat` call included; `date` without a file, `find -name` and the
/// `stats` tools are not.
#[test]
fn each_form_of_a_time_read_is_a_site() {
    let none = std::env::temp_dir().join(format!("og-reuse-{}-none3", std::process::id()));
    let contract = reuse::contract_paths(&none);
    let forms = [
        ("gnu_human_mtime", "t=$(stat -c '%y' \"$f\")", true),
        ("gnu_human_ctime", "t=$(stat -c '%d:%i:%s:%z' \"$f\")", true),
        ("gnu_printf", "t=$(stat --printf='%Y' \"$f\")", true),
        ("bsd_float_mtime", "t=$(stat -f '%.9Fm' \"$f\")", true),
        (
            "bsd_float_ctime",
            "t=$(stat -f '%d:%i:%z:%.9Fc' \"$f\")",
            true,
        ),
        ("bsd_width", "t=$(stat -f '%10m' \"$f\")", true),
        ("bsd_string", "t=$(stat -f '%Sm' \"$f\")", true),
        ("find_mmin", "find \"$d\" -mmin -5 -print", true),
        ("find_mtime", "find \"$d\" -mtime +1 -delete", true),
        ("find_newermt", "find \"$d\" -newermt '2026-01-01'", true),
        ("find_cnewer", "find \"$d\" -cnewer \"$f\"", true),
        // Any stat call is a site: a size or mode read gets an allowlist row.
        ("bsd_size", "n=$(stat -f '%z' \"$f\")", true),
        ("gnu_mode", "m=$(stat -c '%a' \"$f\")", true),
        // Forms that matched no format pattern before (rvg88).
        ("date_flag_before_r", "t=$(date -u -r \"$f\" +%s)", true),
        ("date_reference", "t=$(date --reference=\"$f\" +%s)", true),
        (
            "stat_dereference_c",
            "t=$(stat --dereference -c %Y \"$f\")",
            true,
        ),
        ("stat_gnu_width", "t=$(stat -c '%010Y' \"$f\")", true),
        (
            "stat_bsd_t_then_f",
            "t=$(stat -t '%s' -f '%Sm' \"$f\")",
            true,
        ),
        ("stat_bsd_s", "eval \"$(stat -s \"$f\")\"", true),
        // stat by its path is the same command (rv60).
        ("absolute_stat", "t=$(/usr/bin/stat -f %m \"$f\")", true),
        ("find_name", "find \"$d\" -name '*.vcf' -print", false),
        ("date_now", "t=$(date +%s)", false),
        ("bcftools_stats", "bcftools stats \"$f\" > s.txt", false),
        (
            "samtools_idxstats",
            "samtools idxstats \"$f\" > s.txt",
            false,
        ),
    ];
    for lang in ["scripts/x.sh", "modules/local/x/main.nf"] {
        for (name, line, site) in forms {
            let text = if lang.ends_with(".nf") {
                format!(
                    "process X {{\n    script:\n    \"\"\"\n    {}\n    \"\"\"\n}}\n",
                    line.replace('$', "\\$")
                )
            } else {
                format!("{name}() {{\n  {line}\n}}\n")
            };
            let mut found = reuse::Counts::new();
            reuse::scan_text(lang, &text, &contract, &mut found);
            let got = found.keys().any(|k| k.2 == "mtime-read");
            assert_eq!(got, site, "{lang} {name}: {found:?}");
        }
    }
}

#[test]
fn a_cache_require_covers_its_own_path_only() {
    let contract = reuse::contract_paths(&repo());
    let text = "main_like() {\n  OUTSIDE=\"${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv\"\n  cache_require outside_calls \"$OUTSIDE\" \"scripts/36-pgx-consensus.sh ${SAMPLE}\"\n  [ -s \"${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv\" ] && echo outside\n  [ -f \"${GENOME_DIR}/${SAMPLE}/clinvar/${SAMPLE}_clinvar_hits.vcf\" ] && echo hits\n}\n";
    let mut found = reuse::Counts::new();
    reuse::scan_text(
        "scripts/07-pharmacogenomics.sh",
        text,
        &contract,
        &mut found,
    );
    let got: Vec<(String, String, u64)> = found
        .iter()
        .map(|((_, f, p, _), n)| (f.clone(), p.clone(), *n as u64))
        .collect();
    assert_eq!(
        got,
        vec![("main_like".to_owned(), "contract-read:06".to_owned(), 1)],
        "the outside calls are required, step 06's hits in the same function are not"
    );
}

#[test]
fn a_message_line_that_also_runs_a_command_needs_a_raise() {
    let g = Git::new("compound");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit(
        "scripts/29-step.sh",
        "echo \"Calling ${SAMPLE}\"",
        "echo \"Calling ${SAMPLE}\" && cp old-result.tsv out.txt",
    );
    g.commit("a log line that also copies");
    let p = g.problems(&base);
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(p[0].contains("command lines changed"), "{p:?}");
}

#[test]
fn a_dropped_recipe_fails() {
    let g = Git::new("dropped");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit("scripts/29-step.sh", "CACHE_RECIPE=1\n", "");
    g.commit("drop the number");
    let p = g.problems(&base);
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(p[0].contains("is gone now"), "{p:?}");
}

#[test]
fn a_require_covers_a_read_only_before_it_in_its_function_and_as_a_command() {
    let contract = reuse::contract_paths(&repo());
    let path = "\"${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv\"";
    let req = "cache_require outside_calls \"$OUTSIDE\" \"scripts/36-pgx-consensus.sh ${SAMPLE}\"";
    let cases = [
        (
            "before",
            format!("f() {{\n  OUTSIDE={path}\n  {req}\n  cat \"$OUTSIDE\"\n}}\n"),
            false,
        ),
        (
            "after",
            format!("f() {{\n  OUTSIDE={path}\n  cat \"$OUTSIDE\"\n  {req}\n}}\n"),
            true,
        ),
        (
            "other function",
            format!("g() {{\n  {req}\n}}\nf() {{\n  OUTSIDE={path}\n  cat \"$OUTSIDE\"\n}}\n"),
            true,
        ),
        (
            "message",
            format!(
                "f() {{\n  OUTSIDE={path}\n  echo \"{}\"\n  cat \"$OUTSIDE\"\n}}\n",
                req.replace('"', "'")
            ),
            true,
        ),
        (
            "does not stop",
            format!("f() {{\n  OUTSIDE={path}\n  {req} || true\n  cat \"$OUTSIDE\"\n}}\n"),
            true,
        ),
        (
            "deeper",
            format!(
                "f() {{\n  OUTSIDE={path}\n  if false; then\n    {req}\n  fi\n  cat \"$OUTSIDE\"\n}}\n"
            ),
            true,
        ),
        (
            "direct path, before",
            format!("f() {{\n  cache_require outside_calls {path}\n  cat {path}\n}}\n"),
            false,
        ),
        (
            "in a branch at the same indent",
            format!(
                "f() {{\n  OUTSIDE={path}\n  if false; then\n  {req}\n  fi\n  cat \"$OUTSIDE\"\n}}\n"
            ),
            true,
        ),
        (
            "in the other branch",
            format!(
                "f() {{\n  OUTSIDE={path}\n  if [ -n \"$X\" ]; then\n    {req}\n  else\n    cat \"$OUTSIDE\"\n  fi\n}}\n"
            ),
            true,
        ),
        (
            "in a loop the read is after",
            format!(
                "f() {{\n  OUTSIDE={path}\n  for x in $LIST; do\n    {req}\n  done\n  cat \"$OUTSIDE\"\n}}\n"
            ),
            true,
        ),
        (
            "in a case arm",
            format!(
                "f() {{\n  OUTSIDE={path}\n  case \"$X\" in\n    a) {req} ;;\n  esac\n  cat \"$OUTSIDE\"\n}}\n"
            ),
            true,
        ),
        (
            "before an if, read inside it",
            format!(
                "f() {{\n  OUTSIDE={path}\n  {req}\n  if [ -n \"$X\" ]; then\n    cat \"$OUTSIDE\"\n  fi\n}}\n"
            ),
            false,
        ),
        (
            "in the same branch as the read",
            format!(
                "f() {{\n  OUTSIDE={path}\n  if [ -n \"$X\" ]; then\n    {req}\n    cat \"$OUTSIDE\"\n  fi\n}}\n"
            ),
            false,
        ),
        (
            "after an else on its line",
            format!(
                "f() {{\n  OUTSIDE={path}\n  if false; then\n    {req}\n  else cat \"$OUTSIDE\"\n  fi\n}}\n"
            ),
            true,
        ),
        (
            "in the condition of an elif",
            format!(
                "f() {{\n  OUTSIDE={path}\n  if false; then\n    {req}\n  elif grep -q x \"$OUTSIDE\"; then\n    :\n  fi\n}}\n"
            ),
            true,
        ),
        (
            "after a fi on its line",
            format!(
                "f() {{\n  OUTSIDE={path}\n  if false; then\n    {req}\n  fi; cat \"$OUTSIDE\"\n}}\n"
            ),
            true,
        ),
        (
            "into a loop that holds the require",
            format!(
                "f() {{\n  OUTSIDE={path}\n  while read -r x; do\n    {req}\n  done < \"$OUTSIDE\"\n}}\n"
            ),
            true,
        ),
        (
            "the path itself, after an else on its line",
            format!(
                "f() {{\n  if false; then\n    cache_require outside_calls {path}\n  else cat {path}\n  fi\n}}\n"
            ),
            true,
        ),
        (
            "control: before the if, read after an else on its line",
            format!(
                "f() {{\n  OUTSIDE={path}\n  {req}\n  if false; then\n    :\n  else cat \"$OUTSIDE\"\n  fi\n}}\n"
            ),
            false,
        ),
        (
            "control: in the branch, which ends on the line of the read",
            format!(
                "f() {{\n  OUTSIDE={path}\n  if false; then\n    {req}\n    cat \"$OUTSIDE\"; fi\n}}\n"
            ),
            false,
        ),
        (
            "a here-document and a quote that say fi",
            format!(
                "f() {{\n  OUTSIDE={path}\n  if [ -n \"$X\" ]; then\n    cat <<EOF\nfi\nEOF\n    awk '\n      {{ if ($1) print }}\n      fi'\n    {req}\n  fi\n  cat \"$OUTSIDE\"\n}}\n"
            ),
            true,
        ),
    ];
    for (name, text, site) in cases {
        let mut found = reuse::Counts::new();
        reuse::scan_text(
            "scripts/07-pharmacogenomics.sh",
            &text,
            &contract,
            &mut found,
        );
        let reads = found.keys().filter(|k| k.2 == "contract-read:36").count();
        assert_eq!(reads > 0, site, "{name}: {found:?}");
    }
}

#[test]
fn a_require_in_a_here_document_or_a_quote_covers_nothing() {
    let contract = reuse::contract_paths(&repo());
    let path = "\"${GENOME_DIR}/${SAMPLE}/pgx_consensus/${SAMPLE}_outside_calls.tsv\"";
    let req = "cache_require outside_calls \"$OUTSIDE\" \"scripts/36-pgx-consensus.sh ${SAMPLE}\"";
    let cases = [
        (
            "here-document",
            format!(
                "f() {{\n  OUTSIDE={path}\n  cat <<'EOF'\n{req}\nEOF\n  cat \"$OUTSIDE\"\n}}\n"
            ),
            true,
        ),
        (
            "here-document with a dash",
            format!(
                "f() {{\n  OUTSIDE={path}\n  cat <<-EOF\n\t{req}\n\tEOF\n  cat \"$OUTSIDE\"\n}}\n"
            ),
            true,
        ),
        (
            "a quote over several lines",
            format!(
                "f() {{\n  OUTSIDE={path}\n  echo \"note:\n{req}\n\"\n  cat \"$OUTSIDE\"\n}}\n"
            ),
            true,
        ),
        (
            "control: the same require as a command",
            format!(
                "f() {{\n  OUTSIDE={path}\n  cat <<'EOF'\ntext\nEOF\n  {req}\n  cat \"$OUTSIDE\"\n}}\n"
            ),
            false,
        ),
    ];
    for (name, text, site) in cases {
        let mut found = reuse::Counts::new();
        reuse::scan_text(
            "scripts/07-pharmacogenomics.sh",
            &text,
            &contract,
            &mut found,
        );
        let reads = found.keys().filter(|k| k.2 == "contract-read:36").count();
        assert_eq!(reads > 0, site, "{name}: {found:?}");
    }
}

/// A keyed run reads only what its rows in the inputs table declare: a
/// read of a known input it does not declare is reported (directly, through
/// a variable that holds the same path, through `cpath`, through stdin, in
/// a run whose rows do not name it though another run's do, through a
/// call of the step's own function that names it in its arguments or its
/// environment, and through a file beside a declared one), and so is an
/// inline declaration. A declared read, an index of a declared file, a
/// presence test, a message and a step with no `cache_step` pass.
#[test]
fn a_read_of_an_input_the_run_does_not_declare_is_reported() {
    let root = std::env::temp_dir().join(format!("og-reuse-{}-undeclared", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(root.join("assets")).unwrap();
    fs::write(
        root.join(reuse::TABLE),
        "step\trun\tkind\trole\tpath\n29\tmain\tin\talignment\t$BAM\n29\tmain\tres\treference\t$REF_FASTA\n29\tmain\tout\tvcf\t$OUT\n29\tmain\tout-opt\tstats\t$STATS\n29\tlater\tres\tclinvar\t$CLINVAR\n28\tmain\tin\talignment\t$BAM\n06\tmain\tres\tclinvar\t$CLINVAR\n06\tmain\tres\tpanel\t$PON_USED\n",
    )
    .unwrap();
    let contract = reuse::contract_paths(&root);
    assert!(
        contract.table.problems.is_empty(),
        "{:?}",
        contract.table.problems
    );
    let head = "CACHE_RECIPE=1\ncache_step 29 main\ncache_image img\n";
    let cases = [
        (
            "a declared read",
            "29",
            format!("{head}samtools view \"$BAM\"\n"),
            false,
        ),
        (
            "an index of a declared file, through a copy of its path",
            "29",
            format!("REF=\"$REF_FASTA\"\n{head}cut -f1 \"${{REF}}.fai\" > c.txt\n"),
            false,
        ),
        (
            "an undeclared ClinVar",
            "29",
            format!("{head}bcftools view \"$CLINVAR\"\n"),
            true,
        ),
        (
            "through a variable that holds its path",
            "29",
            format!("CV=\"$CLINVAR\"\n{head}bcftools view \"$CV\"\n"),
            true,
        ),
        (
            "through cpath",
            "29",
            format!("{head}run_in img tool \"$(cpath \"$CLINVAR\")\"\n"),
            true,
        ),
        (
            "through stdin",
            "29",
            format!("{head}while read -r x; do :; done < \"$CLINVAR\"\n"),
            true,
        ),
        (
            "the reference, where no row declares it",
            "28",
            "CACHE_RECIPE=1\ncache_step 28 main\ncut -f1 \"${REF_FASTA}.fai\"\n".to_owned(),
            true,
        ),
        (
            "in run main, declared only by run later",
            "29",
            format!("{head}bcftools view \"$CLINVAR\"\ncache_step 29 later\n"),
            true,
        ),
        (
            "in run later, which declares it",
            "29",
            format!("{head}cache_step 29 later\nbcftools view \"$CLINVAR\"\n"),
            false,
        ),
        (
            "through the environment of the step's own function",
            "29",
            format!(
                "read_env() {{\n  cat \"$IN_FILE\"\n}}\n{head}IN_FILE=\"$PON_USED\" read_env\n"
            ),
            true,
        ),
        (
            "through an argument of the step's own function",
            "29",
            format!("probe() {{\n  cat \"$1\"\n}}\n{head}probe \"$PON_USED\"\n"),
            true,
        ),
        (
            "a file beside a declared one, by dirname",
            "29",
            format!(
                "{head}REF_DIR=$(dirname \"$REF_FASTA\")\nPON_USED=\"${{REF_DIR}}/pon.vcf.gz\"\nbcftools view \"$PON_USED\"\n"
            ),
            true,
        ),
        (
            "an optional output of the run",
            "29",
            format!("{head}cat \"$STATS\"\n"),
            false,
        ),
        (
            "an output of another step, which is no known input",
            "28",
            "CACHE_RECIPE=1\ncache_step 28 main\ncat \"$STATS\"\n".to_owned(),
            false,
        ),
        (
            "the file of a row's variable, named by cache_at",
            "29",
            format!("cache_at BAM \"$PON_USED\"\n{head}samtools view \"$BAM\"\n"),
            false,
        ),
        (
            "a cache_at of a variable that no row has",
            "29",
            format!("cache_at OTHER \"$PON_USED\"\n{head}"),
            true,
        ),
        (
            "a cache_at of another name for a row's variable",
            "29",
            format!("{head}ALIAS=\"$BAM\"\ncache_at ALIAS \"$PON_USED\"\n"),
            true,
        ),
        (
            "a presence test",
            "29",
            format!("{head}[ -f \"$CLINVAR\" ] || exit 1\n"),
            false,
        ),
        (
            "a message",
            "29",
            format!("{head}echo \"ClinVar: $CLINVAR\"\n"),
            false,
        ),
        (
            "a step with no cache_step",
            "29",
            "bcftools view \"$CLINVAR\"\n".to_owned(),
            false,
        ),
    ];
    for (name, step, text, site) in cases {
        let mut found = reuse::Counts::new();
        reuse::scan_text(
            &format!("scripts/{step}-step.sh"),
            &text,
            &contract,
            &mut found,
        );
        let reads = found.keys().filter(|k| k.2 == "undeclared-read").count();
        assert_eq!(reads > 0, site, "{name}: {found:?}\n{text}");
    }
    let mut found = reuse::Counts::new();
    reuse::scan_text(
        "scripts/29-step.sh",
        &format!("{head}cache_res clinvar \"$CLINVAR\"\n"),
        &contract,
        &mut found,
    );
    assert!(found.keys().any(|k| k.2 == "inline-input"), "{found:?}");
    let _ = fs::remove_dir_all(&root);
}

/// A Nextflow task's script is bash too: an mtime decision there is a site,
/// as it is in a step.
#[test]
fn an_mtime_decision_in_a_nextflow_script_is_a_site() {
    let contract = reuse::contract_paths(&repo());
    let text = "process X {\n    script:\n    \"\"\"\n    if [ a -ot b ]; then :; fi\n    find . -newer b -print\n    T=\\$(stat -c %Y b)\n    \"\"\"\n}\n";
    let mut found = reuse::Counts::new();
    reuse::scan_text("modules/local/x/main.nf", text, &contract, &mut found);
    for kind in ["ot", "newer", "mtime-read"] {
        assert!(found.keys().any(|k| k.2 == kind), "{kind}: {found:?}");
    }
    // Groovy's lastModified(), in a process or a function of the workflow.
    let text = "def newest(f) {\n    return f.lastModified()\n}\n";
    let mut found = reuse::Counts::new();
    reuse::scan_text("workflows/x.nf", text, &contract, &mut found);
    assert!(found.keys().any(|k| k.2 == "last-modified"), "{found:?}");
}

/// The undeclared-read check reports and never fails: a planted read of a
/// ClinVar file step 29 does not declare is a warning, and the check of the
/// same file passes.
#[test]
fn an_undeclared_read_warns_and_never_fails() {
    let root = repo();
    let (_, rel, extra, pat, rows) = reuse::PLANTED[6];
    assert_eq!(pat, "undeclared-read");
    let problems = reuse::check_file(&root, rel, extra, rows).unwrap();
    assert!(problems.is_empty(), "{problems:?}");
    let warned = reuse::warn_file(&root, rel, extra, rows).unwrap();
    assert!(
        warned.iter().any(|w| w.contains("undeclared-read")),
        "{warned:?}"
    );
}

#[test]
fn combining_parent_edits_needs_no_trailer_but_new_merge_code_does() {
    let g = Git::new("both-parents");
    let fork = g.run(&["rev-parse", "HEAD"]);
    let file = "scripts/lib/common.sh";
    g.edit(file, "# common", "# updated on main");
    g.commit("edit the comment");
    let main = g.run(&["rev-parse", "HEAD"]);

    g.run(&["checkout", "-q", "--detach", &fork]);
    g.edit(file, "sort -u", "LC_ALL=C sort -u");
    g.commit("pin locale\n\nCache-Recipe: same 29 (locale already set)");
    let branch = g.run(&["rev-parse", "HEAD"]);
    g.edit(file, "# common", "# updated on main");
    let merge = || {
        g.run(&["add", file]);
        let tree = g.run(&["write-tree"]);
        let head = g.run(&[
            "commit-tree",
            &tree,
            "-p",
            &main,
            "-p",
            &branch,
            "-m",
            "test merge",
        ]);
        g.run(&["update-ref", "HEAD", &head]);
    };
    merge();
    let p = g.problems(&main);
    assert!(p.is_empty(), "{p:?}");
    g.edit(file, "sort -u", "sort");
    merge();
    let p = g.problems(&main);
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(p[0].contains(file), "{p:?}");
}

#[test]
fn a_shared_helper_needs_a_reason_for_each_affected_step() {
    let g = Git::new("shared");
    g.edit("scripts/30-step.sh", "awk -f", "helper in.txt\nawk -f");
    g.commit("use helper in both steps");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit("scripts/lib/common.sh", "sort -u", "LC_ALL=C sort -u");
    g.commit("pin locale\n\nCache-Recipe: same 29 (already set)");
    let p = g.problems(&base);
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(p[0].contains("30-step.sh"), "{p:?}");
}

#[test]
fn body_text_cannot_excuse_a_top_level_library_change() {
    let g = Git::new("body");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit("scripts/lib/common.sh", "# common", "export LC_ALL=C");
    g.commit("pin locale\n\nCache-Recipe: same all (example only)\n\nMore prose.");
    let p = g.problems(&base);
    assert_eq!(p.len(), 2, "{p:?}");
    assert!(p.iter().all(|msg| msg.contains("scripts/lib/common.sh")));
}

#[test]
fn a_lowered_recipe_fails_whatever_else_changed() {
    let plain = "CACHE_RECIPE=2\n";
    for (name, then, now) in [
        ("plain", plain, "CACHE_RECIPE=1\n"),
        ("quoted", plain, "CACHE_RECIPE=\"1\"\n"),
        (
            "commented",
            "CACHE_RECIPE=2  # reads the index\n",
            "CACHE_RECIPE=1  # as before\n",
        ),
    ] {
        let g = Git::new(&format!("lowered-{name}"));
        g.edit("scripts/29-step.sh", "CACHE_RECIPE=1\n", then);
        g.commit("raise");
        let base = g.run(&["rev-parse", "HEAD"]);
        assert!(g.problems(&base).is_empty(), "{name}: the base itself");
        g.edit("scripts/29-step.sh", then, now);
        // No other line changed, and no trailer excuses it.
        g.commit("lower the number\n\nCache-Recipe: same all (same output)");
        let p = g.problems(&base);
        assert_eq!(p.len(), 1, "{name}: {p:?}");
        assert!(
            p[0].contains("was 2") && p[0].contains("is 1 now"),
            "{name}: {p:?}"
        );
        // Control: a raise passes.
        g.edit("scripts/29-step.sh", now, "CACHE_RECIPE=3\n");
        g.commit("raise");
        assert!(g.problems(&base).is_empty(), "{name}");
    }
}

/// Bash runs on what was set last: a number the check reads as a raise while
/// the step runs with a lower one would let old outputs count as current.
#[test]
fn a_recipe_not_set_once_on_a_line_of_its_own_is_refused() {
    let mut passed = Vec::new();
    for (i, now) in [
        "CACHE_RECIPE=3; CACHE_RECIPE=1",
        "CACHE_RECIPE=3; export CACHE_RECIPE=1",
        "CACHE_RECIPE=3 && CACHE_RECIPE=1",
        "CACHE_RECIPE=3 CACHE_RECIPE=1",
        "CACHE_RECIPE=3\nCACHE_RECIPE=1",
        "CACHE_RECIPE=3\nexport CACHE_RECIPE=1",
        "CACHE_RECIPE=3\ntrue; CACHE_RECIPE=1",
        "CACHE_RECIPE=3\n(( CACHE_RECIPE -= 2 ))",
        "CACHE_RECIPE=3\nread -r CACHE_RECIPE < old.txt",
        "CACHE_RECIPE=3\nunset CACHE_RECIPE; : \"${CACHE_RECIPE:=1}\"",
        "CACHE_RECIPE=1\ncat <<EOF > note.txt\nCACHE_RECIPE=3\nEOF",
        "CACHE_RECIPE=3#1",
        "CACHE_RECIPE=3\nprintf  -v CACHE_RECIPE '%s' 1",
        "CACHE_RECIPE=3\nprintf '-v' CACHE_RECIPE '%s' 1",
        "CACHE_RECIPE=3\nprintf 'x%n' CACHE_RECIPE",
        "CACHE_RECIPE=3\necho \"${CACHE_RECIPE:=1}\"",
        "CACHE_RECIPE=$((3 - 2))",
    ]
    .into_iter()
    .enumerate()
    {
        let g = Git::new(&format!("unclear-{i}"));
        g.edit("scripts/29-step.sh", "CACHE_RECIPE=1", "CACHE_RECIPE=2");
        g.commit("raise");
        let base = g.run(&["rev-parse", "HEAD"]);
        g.edit("scripts/29-step.sh", "CACHE_RECIPE=2", now);
        g.commit("set the number\n\nCache-Recipe: same all (same output)");
        let p = g.problems(&base);
        if p.len() != 1 || !p[0].contains("29-step.sh") || !p[0].contains("is not clear") {
            passed.push(format!("{now:?}: {p:?}"));
        }
    }
    assert!(passed.is_empty(), "{}", passed.join("\n"));
}

/// A `printf` that sets a variable is a command, however it is written.
#[test]
fn a_printf_that_sets_a_variable_needs_a_raise() {
    for (i, (line, counts)) in [
        ("printf  -v OPTS '%s' x", true),
        ("printf '-v' OPTS '%s' x", true),
        ("printf 'x%n' OPTS", true),
        ("printf '%s, 100%% done\\n' x", false),
    ]
    .into_iter()
    .enumerate()
    {
        let g = Git::new(&format!("printf-{i}"));
        let base = g.run(&["rev-parse", "HEAD"]);
        g.edit(
            "scripts/29-step.sh",
            "helper in.txt",
            &format!("{line}\nhelper in.txt"),
        );
        g.commit("add a line");
        assert_eq!(g.problems(&base).len(), usize::from(counts), "{line}");
    }
}

#[test]
fn a_new_step_sets_its_recipe_plainly_and_reading_it_is_free() {
    let g = Git::new("new-step");
    let base = g.run(&["rev-parse", "HEAD"]);
    let step = |n: &str| {
        format!(
            "#!/usr/bin/env bash\n# CACHE_RECIPE=9 is not set here\n{n}\n[ -n \"${{CACHE_RECIPE:-}}\" ] || exit 1\necho \"recipe $CACHE_RECIPE\"\nrun --recipe \"$CACHE_RECIPE\"\n"
        )
    };
    g.write(
        "scripts/28-step.sh",
        &step("CACHE_RECIPE=2; CACHE_RECIPE=1"),
    );
    g.commit("a new step");
    let p = g.problems(&base);
    assert!(p.len() == 1 && p[0].contains("28-step.sh"), "{p:?}");
    for n in ["CACHE_RECIPE=2", "CACHE_RECIPE='2'  # why"] {
        g.write("scripts/28-step.sh", &step(n));
        g.commit("set it plainly");
        assert!(g.problems(&base).is_empty(), "{n}");
    }
}

#[test]
fn a_command_on_the_line_of_the_number_counts() {
    let g = Git::new("number-line");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit(
        "scripts/29-step.sh",
        "CACHE_RECIPE=1\n",
        "CACHE_RECIPE=1; LC_ALL=C\n",
    );
    g.commit("set the locale");
    assert_eq!(g.problems(&base).len(), 1);
}

/// An `else` that stops belongs to no branch above it, with a command on its
/// line or without, and an `if` inside the branch does not end it.
#[test]
fn a_stop_after_an_else_on_its_line_is_not_in_the_branch_above() {
    let contract = reuse::contract_paths(&repo());
    for (body, site) in [
        ("  tool > \"$OUT\"\nelse\n  exit 1\nfi\n", true),
        ("  tool > \"$OUT\"\nelse echo done; exit 1\nfi\n", true),
        ("  exit 1\nfi\n", false),
        ("  tool > \"$OUT\"\nfi\nexit 1\n", true),
        (
            "  if a; then echo b\n  else echo c; fi\n  exit 1\nfi\n",
            false,
        ),
        (
            "  if a; then\n    b\n  else\n    c\n  fi\n  exit 1\nfi\n",
            false,
        ),
    ] {
        let text = format!("if ! have_output \"$OUT\"; then\n{body}");
        let mut found = reuse::Counts::new();
        reuse::scan_text("scripts/x.sh", &text, &contract, &mut found);
        let got = found.keys().any(|k| k.2 == "have-output-gate");
        assert_eq!(got, site, "{text}{found:?}");
    }
}

/// Text that looks like a message or a comment is content where bash writes
/// it: in a here-document, in a string over several lines, and in a command
/// whose redirection is on a later line.
#[test]
fn a_change_to_literal_text_needs_a_raise() {
    let mut wrong = Vec::new();
    for (i, (text, counts)) in [
        ("cat <<EOF > out.txt\necho OLD\nEOF", true),
        ("cat <<EOF > out.txt\n# OLD\nEOF", true),
        ("cat <<-'EOF' > out.txt\n\techo OLD\n\tEOF", true),
        ("cat <<\\EOF > out.txt\necho OLD\nEOF", true),
        ("cat <<EOF > out.txt\n EOF\necho OLD\nEOF", true),
        (
            "paste /dev/fd/3 3<<A - <<B > out.txt\nx\nA\necho OLD\nB",
            true,
        ),
        ("printf '%s\\n' 'a\n# OLD\n' > out.txt", true),
        ("echo \"OLD\nb\" > out.txt", true),
        ("echo OLD \\\n  > out.txt", true),
        ("tool \\\n  echo OLD", true),
        ("echo \"it's $(printf OLD > out.txt)\"", true),
        ("X=$(cat <<EOF\necho OLD\nEOF\n)", true),
        ("X=\"$(cat <<EOF\necho OLD\nEOF\n)\"", true),
        (
            "X=\"$(echo \"a\")\" cat <<EOF > out.txt\necho OLD\nEOF",
            true,
        ),
        ("X=$((1<<2)) cat <<EOF > out.txt\necho OLD\nEOF", true),
        // Controls: a message and a comment after each of them.
        ("cat <<EOF > out.txt\nx\nEOF\necho OLD", false),
        ("cat <<-EOF > out.txt\n\tx\n\tEOF\n# OLD", false),
        ("echo \"a\nb\" > out.txt\necho \"OLD\"", false),
        ("tool \\\n  x\necho OLD >&2", false),
        ("# cat <<EOF, it's an example\necho OLD", false),
        // No here-document: `<<` in a comment, a quote, a here-string,
        // arithmetic or a default value.
        ("tool # cat <<EOF\necho OLD", false),
        ("(# cat <<EOF\ntool)\necho OLD", false),
        ("echo \"example: cat <<EOF\"\necho OLD", false),
        ("echo 'example: cat <<EOF'\necho OLD", false),
        ("echo $'a\\n <<EOF'\necho OLD", false),
        ("echo \"$(echo \"a <<EOF\")\"\necho OLD", false),
        ("X='a\ncat <<EOF\n'\necho OLD", false),
        ("X=\"a\ncat <<EOF\n\"\necho OLD", false),
        ("tool \\<<EOF\necho OLD", false),
        ("tool <<<EOF\necho OLD", false),
        ("X=$((1<<2))\necho OLD", false),
        ("X=$((1<<N))\necho OLD", false),
        ("((X = (1<<N)))\necho OLD", false),
        ("X=\"$(tool $((1<<N)))\"\necho OLD", false),
        ("X=\"${Y:-it's <<EOF}\"\necho OLD", false),
    ]
    .into_iter()
    .enumerate()
    {
        let g = Git::new(&format!("literal-{i}"));
        g.edit(
            "scripts/29-step.sh",
            "helper in.txt",
            &format!("{text}\nhelper in.txt"),
        );
        g.commit("add the text");
        let base = g.run(&["rev-parse", "HEAD"]);
        g.edit("scripts/29-step.sh", "OLD", "NEW");
        g.commit("change the text");
        let p = g.problems(&base);
        if p.len() != usize::from(counts) {
            wrong.push(format!("{text:?}: {p:?}"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// What a script prints is a message only when nothing reads it. An `echo` in
/// a function whose output is taken, or in a block with a file or a pipe after
/// it, writes the result.
#[test]
fn a_change_to_printed_text_that_something_reads_needs_a_raise() {
    let mut wrong = Vec::new();
    for (i, (text, counts)) in [
        ("say() {\n  echo OLD\n}\nX=$(say)", true),
        ("say() {\n  echo OLD\n}\nX=\"$(say a)\"", true),
        ("say() {\n  echo OLD\n}\nX=`say`", true),
        ("say() {\n  echo OLD\n}\ntool <(say)", true),
        ("say() {\n  echo OLD\n}\nsay a | sort > out.txt", true),
        ("say() {\n  echo OLD\n}\nsay > out.txt", true),
        ("say() {\n  echo OLD\n}\nsay 2>/dev/null >> out.txt", true),
        ("say() {\n  echo OLD\n} > out.txt\nsay", true),
        (
            "say() {\n  echo OLD\n}\nboth() {\n  say\n}\nX=$(both)",
            true,
        ),
        (
            "say() {\n  echo OLD\n}\n{\n  tool\n  say\n} > out.txt",
            true,
        ),
        ("{\n  echo OLD\n  tool\n} > out.txt", true),
        ("{\n  tool\n  echo OLD\n} | sort > out.txt", true),
        ("(\n  echo OLD\n) > out.txt", true),
        ("X=$(\n  echo OLD\n)", true),
        ("for i in 1 2; do\n  echo OLD\ndone > out.txt", true),
        (
            "if tool; then\n  echo OLD\nelse\n  tool\nfi | gzip > out.gz",
            true,
        ),
        ("say() {\n  echo OLD\n}\nif ! say | grep -q x; then\n  tool\nfi", true),
        ("say() {\n  echo OLD\n}\nA=1 say > out.txt", true),
        ("say() {\n  echo OLD\n}\ncase x in\n  a|b) say > out.txt ;;\nesac", true),
        // An apostrophe in double quotes, and quotes inside a `$(`.
        ("say() {\n  echo OLD\n}\nX=\"it's $(say)\"", true),
        ("say() {\n  echo OLD\n}\nX=\"$(tool \"a # it's\") $(say)\"", true),
        ("say() {\n  echo OLD\n}\ntool 'a' $(say) 'b'", true),
        // Quotes and `#` follow other rules in these.
        ("say() {\n  echo OLD\n}\ntool $'it\\'s' \"$(say)\" 'tail'", true),
        ("say() {\n  echo OLD\n}\ntool ${x:- # $(say)}", true),
        // Stderr that goes where the output goes.
        ("say() {\n  echo OLD\n}\nboth() {\n  say 2>&1 >&2\n}\nX=$(both)", true),
        ("say() {\n  echo OLD\n}\nboth() {\n  say >&2\n}\nX=$(both 2>&1)", true),
        ("say() {\n  echo OLD\n}\nboth() {\n  say >&2\n}\nboth |& sort > out.txt", true),
        ("say() {\n  echo OLD\n}\nboth() {\n  say 2>out.txt >&2\n}\nX=$(both)", true),
        // The output of the call goes on, whatever else is sent away.
        ("say() {\n  echo OLD\n}\nboth() {\n  say 2>/dev/null\n}\nX=$(both)", true),
        ("say() {\n  echo OLD\n}\nboth() {\n  say $(tool >&2)\n}\nX=$(both)", true),
        ("say() {\n  echo OLD\n}\nboth() {\n  say \"a >&2\"\n}\nX=$(both)", true),
        ("say() {\n  echo OLD\n}\nboth() {\n  say; tool >&2\n}\nX=$(both)", true),
        ("say() {\n  echo OLD\n}\nboth() {\n  say >&2\n  say\n}\nX=$(both)", true),
        ("say() {\n  echo OLD\n}\nsay >&2 | sort > out.txt", true),
        (
            "say() {\n  echo OLD\n}\nboth() { say; }\nX=$(both)",
            true,
        ),
        // Controls: the log alone.
        ("say() {\n  echo OLD\n}\nsay", false),
        ("say() {\n  echo OLD\n}\nsay a || exit 1", false),
        ("say() {\n  echo OLD\n}\nsay 2>/dev/null", false),
        ("say() {\n  echo OLD\n}\nsay >&2", false),
        ("say() {\n  echo OLD\n}\nsay; tool > out.txt", false),
        ("say() {\n  echo OLD\n}\nsay || tool > out.txt", false),
        ("say() {\n  echo OLD\n}\nsay || tool | sort > out.txt", false),
        // Text that names a substitution runs none.
        ("say() {\n  echo OLD\n}\ntool '$(say)'\nsay", false),
        ("say() {\n  echo OLD\n}\ntool \"\\$(say) \\`say\\`\"\nsay", false),
        ("say() {\n  echo OLD\n}\ntool  # not $(say)\nsay", false),
        // The call itself sends its output away.
        ("say() {\n  echo OLD\n}\nboth() {\n  say >/dev/null 2>&1\n}\nX=$(both 2>&1)", false),
        (
            "say() {\n  echo OLD\n}\nboth() { say >&2; }\nX=$(both)",
            false,
        ),
        ("say() {\n  echo OLD\n}\nboth() {\n  say >&2\n}\nX=$(both)", false),
        ("say() {\n  echo OLD\n}\nboth() {\n  say a \"b c\" 2>/dev/null 1>&2\n}\nX=$(both)", false),
        ("say() {\n  echo OLD\n}\nboth() {\n  say > /dev/null || true\n}\nX=$(both)", false),
        ("say() {\n  echo OLD\n}\n{\n  tool\n  say >&2\n} > out.txt", false),
        // The name of the function as a variable, an argument, a pattern or
        // a word of a text is no call.
        (
            "say() {\n  echo OLD\n}\npath() {\n  tool \"$say\" $say say \"a; say\"\n}\nX=$(path)\nsay",
            false,
        ),
        ("say() {\n  echo OLD\n}\ntool say > out.txt\nsay", false),
        ("say() {\n  echo OLD\n}\ncase x in\n  say|b) tool ;;\nesac\nsay", false),
        ("say() {\n  echo OLD\n}\ntool \"a; say | b > c\"  # say > x\nsay", false),
        ("say() {\n  echo OLD >&2\n  tool\n}\nX=$(say)", false),
        ("say() {\n  >&2 tool\n  echo >&2 OLD\n}\nX=$(say)", false),
        ("{\n  echo OLD\n} >&2", false),
        ("{\n  echo OLD\n} 2> err.txt", false),
        ("echo OLD\n{\n  tool\n} > out.txt\necho OLD", false),
        ("for i in 1 2; do\n  echo OLD\ndone < <(tool | sort)", false),
        ("if tool; then\n  echo OLD\nfi  # a > b | c", false),
        ("X=(\n  a\n)\necho OLD", false),
    ]
    .into_iter()
    .enumerate()
    {
        let g = Git::new(&format!("printed-{i}"));
        g.edit(
            "scripts/29-step.sh",
            "helper in.txt",
            &format!("{text}\nhelper in.txt"),
        );
        g.commit("add the text");
        let base = g.run(&["rev-parse", "HEAD"]);
        g.edit("scripts/29-step.sh", "OLD", "NEW");
        g.commit("change the text");
        let p = g.problems(&base);
        if p.len() != usize::from(counts) {
            wrong.push(format!("{text:?}: {p:?}"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The step that takes the output need not be the script that prints it, and
/// what a `bin/` helper prints goes to the step.
#[test]
fn printed_text_of_a_library_or_a_helper_counts_where_a_step_reads_it() {
    let g = Git::new("printed-lib");
    g.edit("scripts/lib/common.sh", "sort -u \"$1\"", "echo OLD");
    g.commit("helper prints a word");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit("scripts/lib/common.sh", "echo OLD", "echo NEW");
    g.commit("another word");
    // Step 29 sends the output of helper() to a file.
    let p = g.problems(&base);
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(p[0].contains("changed: helper"), "{p:?}");
    g.edit(
        "scripts/29-step.sh",
        "helper in.txt > out.txt",
        "helper in.txt",
    );
    g.commit("Step 29 prints it to the log\n\nCache-Recipe: same 29 (test)");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit("scripts/lib/common.sh", "echo NEW", "echo LAST");
    g.commit("a third word");
    assert!(g.problems(&base).is_empty(), "{:?}", g.problems(&base));

    let g = Git::new("printed-bin");
    g.write("bin/tidy", "#!/bin/sh\necho OLD\necho old >&2\n");
    g.commit("the helper prints two words");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit("bin/tidy", "echo old >&2", "echo new >&2");
    g.commit("a message of the helper");
    assert!(g.problems(&base).is_empty(), "{:?}", g.problems(&base));
    g.edit("bin/tidy", "echo OLD", "echo NEW");
    g.commit("the output of the helper");
    let p = g.problems(&base);
    assert_eq!(p.len(), 1, "{p:?}");
    assert!(p[0].contains("bin/tidy"), "{p:?}");
}

/// The number in a here-document sets nothing.
#[test]
fn a_recipe_in_literal_text_is_no_recipe() {
    let g = Git::new("literal-number");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit(
        "scripts/29-step.sh",
        "CACHE_RECIPE=1",
        "cat <<EOF > note.txt\nCACHE_RECIPE=3\nEOF",
    );
    g.commit("only name the number");
    let p = g.problems(&base);
    assert!(p.len() == 1 && p[0].contains("is not clear"), "{p:?}");
}

/// Without its library function a call runs a command of that name, or
/// nothing: the step changed though its own line did not.
#[test]
fn a_removed_library_function_counts() {
    let add = "sort() {\n  command sort -u \"$@\"\n}\nhelper() {";
    let g = Git::new("removed");
    g.edit("scripts/lib/common.sh", "helper() {", add);
    g.edit("scripts/30-step.sh", "in.txt |", "in.txt | sort |");
    g.commit("sort without repeats");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit("scripts/lib/common.sh", add, "helper() {");
    g.commit("remove sort()");
    let p = g.problems(&base);
    // Step 30 calls it, step 29 through helper().
    assert_eq!(p.len(), 2, "{p:?}");
    assert!(p.iter().all(|p| p.contains("changed: sort")), "{p:?}");
    // One no step calls passes.
    let g = Git::new("removed-other");
    let base = g.run(&["rev-parse", "HEAD"]);
    g.edit(
        "scripts/lib/common.sh",
        "other() {\n  wc -l \"$1\"\n}\n",
        "",
    );
    g.commit("remove other()");
    assert!(g.problems(&base).is_empty());
}

#[test]
fn a_folder_with_nothing_to_check_fails() {
    let none = std::env::temp_dir().join(format!("og-reuse-{}-nothing", std::process::id()));
    let _ = fs::remove_dir_all(&none);
    let root = none.to_str().unwrap();
    for args in [
        &["check", "--root", root][..],
        &["check", "--write-baseline", "--root", root],
    ] {
        for what in ["missing", "empty"] {
            if what == "empty" {
                fs::create_dir_all(none.join("tests")).unwrap();
            }
            let (rc, out) = check(args);
            assert!(
                rc == 1 && out.contains("to check there"),
                "{what}: {rc} {out}"
            );
            assert!(!none.join(reuse::BASELINE).exists(), "{what}");
        }
        let _ = fs::remove_dir_all(&none);
    }
}

/// `cache_step` names its own script's step and a run of the table, however
/// its words are quoted.
#[test]
fn a_cache_step_names_its_own_step_and_a_run_of_the_table() {
    let g = Git::new("cache-step");
    fs::create_dir_all(g.0.join("assets")).unwrap();
    g.write(
        reuse::TABLE,
        "29\tmain\tin\treads\t$BAM\n30\tmain\tin\treads\t$BAM\n30\tmain\tres\tclinvar\t$CLINVAR\n",
    );
    let mut line = "helper in.txt".to_owned();
    for (call, says) in [
        ("cache_step 29 main", None),
        ("cache_step 29 \"main\"", None),
        ("cache_step 29 'main'", None),
        ("cache_step '29' m'ai'n", None),
        ("cache_step \"$STEP\" \"$RUN\"", None),
        ("cache_step 30 main", Some("not of its own step 29")),
        ("cache_step 29 other", Some("names no run")),
        ("cache_step 29 'other'", Some("names no run")),
        // Single quotes keep the dollar sign: this run is called $RUN.
        ("cache_step 29 '$RUN'", Some("names no run")),
        // In double quotes a backslash stays before all but $ ` " \\.
        ("cache_step 29 ma\\in", None),
        ("cache_step 29 \"ma\\in\"", Some("names no run")),
        ("cache_step 29 \"\\main\"", Some("names no run")),
        ("cache_step 29", Some("names no run")),
    ] {
        g.edit("scripts/29-step.sh", &line, call);
        line = call.to_owned();
        let (rc, out) = check(&["check", "--root", g.0.to_str().unwrap()]);
        match says {
            None => assert_eq!(rc, 0, "{call}: {out}"),
            Some(s) => assert!(rc == 1 && out.contains(s), "{call}: {out}"),
        }
    }
    // The quoted run is the one whose rows count for the reads after it.
    let contract = reuse::contract_paths(&g.0);
    let mut found = reuse::Counts::new();
    let text = "cache_step 29 'main'\nbcftools view \"$CLINVAR\"\ncat \"$BAM\"\n";
    reuse::scan_text("scripts/29-step.sh", text, &contract, &mut found);
    let reads: Vec<_> = found
        .keys()
        .filter(|k| k.2 == "undeclared-read")
        .map(|k| k.3.as_str())
        .collect();
    assert_eq!(reads, ["bcftools view \"$CLINVAR\""], "{found:?}");
}

/// Guard's own script: on a pull request the base is the first parent of the
/// merge it checked out, not the event's, which may be an older main.
#[test]
fn guard_compares_a_pull_request_with_the_base_of_the_tested_merge() {
    let yml = fs::read_to_string(repo().join(".github/workflows/guard.yml")).unwrap();
    let step = yml
        .split("- name: Every reuse goes through og cache;")
        .nth(1)
        .expect("the step of the check");
    let script: String = step
        .split_once("        run: |\n")
        .expect("its script")
        .1
        .lines()
        .map_while(|l| l.strip_prefix("          "))
        .map(|l| format!("{l}\n"))
        .collect();
    let g = Git::new("guard");
    let event = g.run(&["rev-parse", "HEAD"]);
    g.edit("scripts/x.sh", "a -nt b", "c -nt d");
    g.commit("main moves on");
    let tested = g.run(&["rev-parse", "HEAD"]);
    g.run(&["checkout", "-q", "--detach", &event]);
    g.write("notes.md", "the change\n");
    g.commit("the pull request");
    let head = g.run(&["rev-parse", "HEAD"]);
    g.run(&["checkout", "-q", "--detach", &tested]);
    g.run(&["merge", "-q", "--no-ff", "-m", "merge", &head]);
    g.write("og", "#!/bin/sh\necho \"$@\"\n");
    let run = |name: &str, base: &str| {
        let out = Command::new("bash")
            .args(["-e", "-c", &script])
            .current_dir(&g.0)
            .env("EVENT", name)
            .env("BASE", base)
            .env("OG", g.0.join("og"))
            .output()
            .unwrap();
        assert!(out.status.success(), "{out:?}");
        String::from_utf8_lossy(&out.stdout).trim().to_owned()
    };
    let mode = Command::new("chmod")
        .arg("755")
        .arg(g.0.join("og"))
        .status();
    assert!(mode.unwrap().success());
    assert_eq!(
        run("pull_request", &event),
        format!("dev reuse check --base {tested}")
    );
    assert_eq!(run("push", ""), "dev reuse check");
}

#[test]
fn the_recipe_table_follows_the_scripts() {
    let g = Git::new("recipes");
    g.write("scripts/x.sh", "if [ a -nt b ]; then :; fi\n");
    let root = g.0.to_str().unwrap();
    // Every step at 1: no table needed.
    let (rc, out) = check(&["check", "--root", root]);
    assert_eq!(rc, 0, "{out}");
    g.edit("scripts/29-step.sh", "CACHE_RECIPE=1", "CACHE_RECIPE=2");
    let (rc, out) = check(&["check", "--root", root]);
    assert_eq!(rc, 1, "{out}");
    assert!(
        out.contains("step 29 is at 2 in its script but absent in the table"),
        "{out}"
    );
    let (rc, out) = check(&["check", "--root", root, "--write-baseline"]);
    assert_eq!(rc, 0, "{out}");
    let table = fs::read_to_string(g.0.join("assets/cache_recipes.tsv")).unwrap();
    assert!(table.ends_with("step\tcache_recipe\n29\t2\n"), "{table}");
    let (rc, out) = check(&["check", "--root", root]);
    assert_eq!(rc, 0, "{out}");
    // Back to 1 with the row left: the table no longer says what the step is.
    g.edit("scripts/29-step.sh", "CACHE_RECIPE=2", "CACHE_RECIPE=1");
    let (rc, out) = check(&["check", "--root", root]);
    assert_eq!(rc, 1, "{out}");
    assert!(
        out.contains("step 29 is at 1 (no CACHE_RECIPE above 1) in its script but 2 in the table"),
        "{out}"
    );
}
