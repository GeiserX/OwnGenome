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
//! 7. `assets/cache_recipes.tsv` follows the step scripts: a step raised
//!    above 1 must be listed at its number, `--write-baseline` writes it,
//!    and a row left behind when the step goes back to 1 fails.
//! 8. A step that reads a file it declares before it takes its key fails:
//!    directly, through a variable that holds the same path, or through a
//!    function of the step or of scripts/lib; a test of whether the file is
//!    there, a message, and a read after the key pass.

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
    let got = reuse::check_file(&root, "scripts/07-pharmacogenomics.sh", fixed).unwrap();
    // No new site; the require also covers the file's own OUTSIDE= line.
    assert!(!got.iter().any(|p| p.contains(" known.")), "{got:?}");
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
    ]
    .iter()
    .map(|(f, p)| ((*f).to_owned(), (*p).to_owned()))
    .collect();
    assert_eq!(
        got, want,
        "a size alone and a test that only prints are not sites"
    );
}

/// Every way the scanner knows to read a file's time is a site, in a step
/// and in a Nextflow task: one function per form; a size or a mode alone is
/// not.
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
        ("bsd_size", "n=$(stat -f '%z' \"$f\")", false),
        ("gnu_mode", "m=$(stat -c '%a' \"$f\")", false),
        ("find_name", "find \"$d\" -name '*.vcf' -print", false),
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

#[test]
fn a_read_of_a_declared_input_before_the_key_fails() {
    let contract = reuse::contract_paths(&repo());
    let head = "REF=\"$REF_FASTA\"\nOUT=\"${GENOME_DIR}/${SAMPLE}/x.vcf\"\nCACHE_RECIPE=1\n";
    let decl = "cache_step 29\ncache_res reference \"$REF\"\ncache_out vcf \"$OUT\"\n";
    let cases = [
        (
            "a direct read",
            format!("{head}{decl}cut -f1 \"${{REF}}.fai\" > c.txt\ncache_hit && exit 0\n"),
            true,
        ),
        (
            "through the variable it was set from",
            format!("{head}{decl}cut -f1 \"${{REF_FASTA}}.fai\" > c.txt\ncache_hit && exit 0\n"),
            true,
        ),
        (
            "through a variable made from it",
            format!(
                "{head}FAI=\"${{REF}}.fai\"\n{decl}awk '{{print $1}}' \"$FAI\" > c.txt\ncache_hit && exit 0\n"
            ),
            true,
        ),
        (
            "through a function of the step",
            format!(
                "{head}contigs() {{\n  cut -f1 \"${{REF}}.fai\"\n}}\n{decl}C=$(contigs)\ncache_hit && exit 0\n"
            ),
            true,
        ),
        (
            "through a function given it as an argument",
            format!(
                "{head}firstcol() {{\n  cut -f1 \"$1\"\n}}\n{decl}firstcol \"${{REF}}.fai\" > c.txt\ncache_hit && exit 0\n"
            ),
            true,
        ),
        (
            "through a local of a function, set from the library's copy of the path",
            format!(
                "{head}intake() {{\n  local a b fai=\"${{REF_FASTA_C}}.fai\"\n  tool normalize \"$fai\"\n}}\n{decl}intake\ncache_hit && exit 0\n"
            ),
            true,
        ),
        (
            "a command with a variable set for it",
            format!("{head}{decl}LC_ALL=C sort \"$REF\" > /dev/null\ncache_hit && exit 0\n"),
            true,
        ),
        (
            "through the environment of a command",
            format!(
                "{head}{decl}IN_FILE=\"${{REF}}.fai\" python3 -c 'import os; open(os.environ[\"IN_FILE\"])'\ncache_hit && exit 0\n"
            ),
            true,
        ),
        (
            "through the environment of a function of the step",
            format!(
                "{head}use_env() {{\n  cut -f1 \"$IN_FILE\"\n}}\n{decl}IN_FILE=\"${{REF}}.fai\" use_env > c.txt\ncache_hit && exit 0\n"
            ),
            true,
        ),
        (
            "a function given it in its environment that reads it after the key",
            format!(
                "{head}use_env() {{\n  cache_hit && exit 0\n  cut -f1 \"$IN_FILE\"\n}}\n{decl}IN_FILE=\"${{REF}}.fai\" use_env > c.txt\n"
            ),
            false,
        ),
        (
            "through stdin",
            format!(
                "{head}{decl}while read -r c _; do :; done < \"${{REF}}.fai\"\ncache_hit && exit 0\n"
            ),
            true,
        ),
        (
            "in a branch before the key",
            format!(
                "{head}{decl}if [ -n \"$X\" ]; then\n  cut -f1 \"${{REF}}.fai\" > c.txt\nfi\ncache_hit && exit 0\n"
            ),
            true,
        ),
        (
            "before a key taken in a branch only",
            format!(
                "{head}{decl}if [ -n \"$X\" ]; then\n  cache_hit && exit 0\nfi\ncut -f1 \"${{REF}}.fai\" > c.txt\ncache_hit && exit 0\n"
            ),
            true,
        ),
        (
            "after the key",
            format!("{head}{decl}cache_hit && exit 0\ncut -f1 \"${{REF}}.fai\" > c.txt\n"),
            false,
        ),
        (
            "a test that the file is there",
            format!("{head}[ -s \"${{REF}}.fai\" ] || exit 1\n{decl}cache_hit && exit 0\n"),
            false,
        ),
        (
            "a list of files to test",
            format!(
                "{head}for f in \"$REF\" \"${{REF}}.fai\"; do\n  [ -f \"$f\" ] || exit 1\ndone\n{decl}cache_hit && exit 0\n"
            ),
            false,
        ),
        (
            "a message",
            format!("{head}echo \"Reference: ${{REF}}\"\n{decl}cache_hit && exit 0\n"),
            false,
        ),
        (
            "a key taken in a function before the read",
            format!(
                "{head}declare_run() {{\n  {}\n  cache_start\n}}\ndeclare_run\ncut -f1 \"${{REF}}.fai\" > c.txt\ncache_hit && exit 0\n",
                decl.replace('\n', "\n  ")
            ),
            false,
        ),
        (
            "a lock in the genome folder, with the folder set for a call that names an input",
            format!(
                "{head}part() {{\n  GENOME_DIR=\"${{GENOME_DIR:?}}\" og_setup install \"$REF\"\n}}\nLOCK=\"${{GENOME_DIR}}/.lock\"\nexec 7<\"$LOCK\"\n{decl}cache_hit && exit 0\n"
            ),
            false,
        ),
        (
            "an array of the paths",
            format!(
                "{head}{decl}PATHS=(\"$REF\" \"$OUT\")\nPATHS+=(\"$REF\")\nARGS=(--ref \"$(cpath \"$REF\")\")\ncache_hit && exit 0\n"
            ),
            false,
        ),
        (
            "a read in a substitution inside an array",
            format!("{head}{decl}FIRST=(\"$(head -1 \"$REF\")\")\ncache_hit && exit 0\n"),
            true,
        ),
        (
            "a read before the key of the next run",
            format!(
                "{head}{decl}cache_start\ncache_seal\nnext_run() {{\n  cache_step 29\n  cache_in vcf \"$OUT\"\n}}\nFLAG=$(awk '/x/' \"$OUT\")\nif [ -n \"$FLAG\" ] && next_run && cache_hit; then exit 0; fi\n"
            ),
            true,
        ),
        (
            "a read after the key of the next run",
            format!(
                "{head}{decl}cache_start\ncache_seal\nnext_run() {{\n  cache_step 29\n  cache_in vcf \"$OUT\"\n}}\nnext_run\ncache_start\nFLAG=$(awk '/x/' \"$OUT\")\nif [ -n \"$FLAG\" ] && cache_hit; then exit 0; fi\n"
            ),
            false,
        ),
        (
            "a move of the run's own output before its seal",
            format!(
                "{head}{decl}cache_start\nmv -f \"${{OUT}}.part\" \"$OUT\"\ncache_seal\nnext_run() {{\n  cache_step 29\n  cache_in vcf \"$OUT\"\n}}\nnext_run\ncache_start\n"
            ),
            false,
        ),
        (
            "an awk program's own $1",
            format!("{head}{decl}awk '{{print $1}}' other.txt\ncache_hit && exit 0\n"),
            false,
        ),
    ];
    for (name, text, site) in cases {
        let mut found = reuse::Counts::new();
        reuse::scan_text("scripts/29-step.sh", &text, &contract, &mut found);
        let reads = found.keys().filter(|k| k.2 == "read-before-key").count();
        assert_eq!(reads > 0, site, "{name}: {found:?}\n{text}");
    }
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
}
