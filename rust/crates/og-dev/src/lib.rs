//! `og dev`: verbs for development and CI, never run by a pipeline step.
//!
//! - `og dev parity-compare KIND ORACLE NEW` ([`parity`]): is the file a
//!   port wrote the same, by meaning, as the one the Python it replaces
//!   wrote? `scripts/ci/oracle-diff.sh` calls it for every output of every
//!   case in `tests/parity/cases.tsv`.
//! - `og dev golden-claims` ([`golden_claims`]): is every change a landing
//!   train's regenerated goldens make one a car of the train made on purpose?
//!   `scripts/ci/regen-goldens.sh` calls it.
//! - `og dev contract` ([`contract`]): the output contract against the code
//!   (`--static`) and against a run's results (`--outputs`).
//! - `og dev schema SCHEMA DOC` ([`schema`]): a JSON document against its
//!   JSON Schema (`summary.json` against `tests/schema/summary.schema.json`).
//! - `og dev report-only` ([`report_only`]): every process that feeds only
//!   the report carries the report-only error strategy.
//! - `og dev reuse check` ([`reuse`]): every reuse of earlier work goes
//!   through `og cache`, apart from a baseline that only shrinks.
//! - `og dev helpers` ([`helpers`]): the helper binaries each script and
//!   module calls, and the image the call runs in
//!   (`scripts/ci/check-container-helpers.sh`).
//! - `og dev python-gate` ([`python_gate`]): reject owned scripts and check interpreter counts in tests/python-allow.tsv.
//! - `og dev scan personal-data` ([`personal_data`]): no tracked file holds
//!   a home path, a private address or a genotype.
//! - `og dev scan images`, `og dev versions coupled` ([`images`]): no file
//!   names an image outside `versions.env`; the alignment task's image holds
//!   the releases of step 02's two images.
//! - `og dev versions check-run`, `og dev versions expand` ([`versions`]): a
//!   run used the images `conf/containers.config` names; download URLs with
//!   their `versions.env` variables filled.
//! - `og dev links` ([`links`]): download URLs from scripts, fenced examples
//!   and the setup source table.
//! - `og dev pgs` ([`pgs`]): the PGS Catalog's answers against
//!   `assets/pgs_scores.tsv`.
//! - `og dev fixture` ([`fixture`]): writers of test fixtures (the
//!   compound-het reads, a trimmed PharmCAT report).
//! - `og dev evidence` ([`evidence`]): the measurements of the public
//!   evidence workflow on GIAB's HG002 and its accuracy gate, its Y
//!   placement benchmark on published 1000 Genomes men, and its LPA
//!   benchmark.
//! - `og dev renovate-check LOG` ([`renovate`]): what a Renovate dry run
//!   found, against every pin in the repository.
//! - `og dev install-manifest` ([`install_manifest`]): what an install
//!   tree holds, file by file, and the compare of two trees that each Rust
//!   slice of `scripts/setup.sh` must pass (`tests/setup/ab.sh`).
//! - `og dev build cn-intervals|callability|sv-rule-regions|roh-af|acmg-lof|gene-overlap`
//!   ([`build`]): rebuild a committed asset table from its pinned downloads.
//! - `og dev pharmcat diplotypes` ([`pharmcat`]): the diplotypes of a
//!   PharmCAT report, read from its flat or source-nested gene map.
//! - `og dev nf-trace requests|attempts` ([`nf_trace`]): strict checks over
//!   one raw Nextflow trace.
//! - `og dev smoke` ([`smoke`]): small local smoke fixtures and table checks.
//! - `og dev demo-sample` ([`demo`]): DEMO-001, the made-up sample of the
//!   docs pictures and the live-site demo, and `check` of a written one.
//! - `og dev demo-events` ([`demo_events`]): the public demo's made-up
//!   Nextflow weblog, from `assets/steps.tsv`.
//! - `og dev params-doc` ([`params_doc`]): `docs/parameters.md` lists every
//!   parameter of `nextflow_schema.json`, and nothing else.
//! - `og dev everything-check` ([`everything`]): `assets/everything.tsv`
//!   against every tool, switch, installer and optional image.
//! - `og dev licences notices|check` ([`licences`]): the notices of the
//!   third-party code in the og binary, and the register of the data files
//!   the repository ships.
//! - `og dev docs-check` ([`docs_checks`]): the checks that keep the docs
//!   true to the code.
//! - `og dev steps-check` ([`steps_check`]): `assets/steps.tsv` against the
//!   code that runs the steps.
//! - `og dev stub-http` ([`stub_http`]): a local HTTP server with scripted
//!   answers for the shell download tests.
//! - `og dev site-check SITE [ZENSICAL_TOML]` ([`site_check`]): the built
//!   docs site and `zensical.toml`, for what `zensical build --strict` does
//!   not check.
//! - `og dev traits-sources` ([`traits_sources`]): the traits panel's
//!   reference bases against a FASTA, and its PubMed ids and rsIDs against
//!   PubMed and dbSNP.
//! - `og dev pictures take|live|check|same-sample` ([`pictures`]): the docs
//!   pictures of DEMO-001 taken in a headless Chrome, their PNG and text
//!   checks, and whether the pictured report and the live demo show one
//!   sample.

pub mod build;
pub mod contract;
pub mod demo;
pub mod demo_events;
pub mod docs_checks;
pub mod everything;
pub mod evidence;
pub mod fixture;
mod git_files;
pub mod golden_claims;
pub mod helpers;
pub mod images;
pub mod install_manifest;
pub mod licences;
pub mod links;
mod lookaround;
pub mod nf_trace;
mod output;
pub mod params_doc;
pub mod parity;
pub mod personal_data;
pub mod pgs;
pub mod pharmcat;
pub mod pictures;
pub mod python_gate;
pub mod renovate;
pub mod report_only;
pub mod reuse;
pub mod schema;
pub mod shlex;
pub mod site_check;
pub mod smoke;
pub mod steps_check;
pub mod stub_http;
pub mod traits_sources;
pub mod versions;
pub mod versions_env;
mod zip;

use std::io::Write;

/// Every `og dev` verb og-dev runs, one form a line. `og dev --help` (the
/// og binary) prints these lines, and a test checks them against each
/// verb's own usage.
pub const USAGE: &str = "usage: og dev parity-compare KIND ORACLE NEW\n       og dev parity-compare --self-test\n       og dev golden-claims --main DIR --regen DIR --paths FILE [--car NAME BASE_DIR HEAD_DIR]... [--note KEY=VALUE]... [--write-expected DIR]\n       og dev golden-claims --self-test\n       og dev contract --static [--repo DIR] [--contract FILE]\n       og dev contract --outputs DIR --leg bash|nextflow --sample S [--observe]\n       og dev schema SCHEMA.json DOC.json\n       og dev report-only [--repo DIR]\n       og dev fixture comphet OUT [--swap]\n       og dev fixture trim-pharmcat REPORT OUT [MAX]\n       og dev fixture check-pharmcat [args]\n       og dev fixture add-sites|ancient-panel|append-n|base-count [args]\n       og dev fixture consumer-expected|consumer-roundtrip|contains|contig-cut [args]\n       og dev fixture csv-count|cut-haplotype|hba-tiles|hla-spike|mito-sam [args]\n       og dev fixture mocha-vcf|mt-roundtrip|parity-clinvar|parity-consumer [args]\n       og dev fixture parity-ibd|parity-vep-500k|plant-snv|prs-sites|rfc1 [args]\n       og dev fixture segments-check|sex-loss-woman|sites-fasta|sites-vcf [args]\n       og dev fixture str-extra|tas2r38|truth-genotypes|vep-af|viral-spike [args]\n       og dev fixture x-ref-sites|y-seed|ystr-cut|ystr-periodic|ystr-readcount [args]\n       og dev evidence clashes RAW.vcf.gz SPLIT.vcf.gz DATA_DIR OUT.tsv\n       og dev evidence hg002-gvcf TRUTH.vcf.gz TRUTH.bed REF.fasta SITES.tsv OUT.vcf\n       og dev evidence y-bench TREE.json CALLS.tsv OUT.tsv MIN\n       og dev evidence lpa-truth|lpa-bench [args]\n       og dev evidence accuracy|accuracy-measure|accuracy-controls [args]\n       og dev renovate-check LOG [--pins FILE] [--repo DIR]\n       og dev helpers --list|--static|--images|--orad-calls [--root DIR]\n       og dev helpers --orad --help-file FILE [--orad-version V] [--root DIR]\n       og dev install-manifest DIR [--exclude PATH]...\n       og dev install-manifest --compare A.tsv B.tsv [--allow ALLOW.tsv]\n       og dev install-manifest --control B.tsv [--allow ALLOW.tsv] [--not-in SEED.tsv]\n       og dev install-manifest --flip DIR PATH\n       og dev install-manifest --compare-logs A.log B.log\n       og dev build cn-intervals|callability|sv-rule-regions [args]\n       og dev build roh-af rows|panel [args]\n       og dev build acmg-lof --clingen FILE --overrides FILE --ttn-exons FILE --table FILE [--check]\n       og dev build gene-overlap --mane GTF --gencode GTF --refseq GTF --repo DIR --out FILE [--check]\n       og dev scan personal-data|images [args]\n       og dev versions check-run|expand|coupled [args]\n       og dev links [--list|--since REF] [ROOT]\n       og dev links --self-test\n       og dev pgs trait|label-match|metric-match|licence [args]\n\n       og dev pharmcat diplotypes REPORT [--called|--called-lines]\n       og dev nf-trace requests|attempts TRACE [options]\n       og dev smoke mini-ref|long-reads|eh-catalog|csv-cell|check [args]\n       og dev demo-sample [args]\n       og dev demo-sample check [args]\n       og dev demo-events [args]\n       og dev params-doc [args]\n       og dev python-gate [--root DIR] [--allow FILE] [--list]\n       og dev everything-check [args]\n       og dev licences notices|check [args]\n       og dev docs-check [args]\n       og dev stub-http [args]\n       og dev steps-check [args]\n       og dev reuse check [--root DIR] [--base REV] [--write-baseline] [--self-test]\n       og dev site-check [--skip-dir DIR]... SITE_DIR [ZENSICAL_TOML]\n       og dev traits-sources [--table T] [--fasta F [--min-fasta-rows N]] [--online]\n       og dev pictures take|live|check|same-sample [args]";

/// Python's `str(OSError)`: `[Errno 2] No such file or directory: 'path'`.
pub(crate) fn py_os_error(e: &std::io::Error, path: &str) -> String {
    let quoted = pycompat::value::py_repr(&pycompat::json::Value::Str(path.to_owned()))
        .unwrap_or_else(|_| format!("'{path}'"));
    match e.raw_os_error() {
        Some(code) => {
            let text = e.to_string();
            let msg = text
                .strip_suffix(&format!(" (os error {code})"))
                .unwrap_or(&text);
            format!("[Errno {code}] {msg}: {quoted}")
        }
        None => format!("{e}: {quoted}"),
    }
}

/// Runs a verb that writes to stdout and stderr, flushing both.
fn run(f: fn(&[String], &mut dyn Write, &mut dyn Write) -> u8, args: &[String]) -> u8 {
    use std::os::fd::AsFd;
    // Stdout/StdoutLock suppress EBADF on Unix. Duplicating the descriptor
    // preserves its access mode and exposes write errors without unsafe code.
    let out = match std::io::stdout().as_fd().try_clone_to_owned() {
        Ok(fd) => std::fs::File::from(fd),
        Err(e) => {
            let _ = writeln!(std::io::stderr().lock(), "og dev: stdout: {e}");
            return 1;
        }
    };
    let mut err = match std::io::stderr().as_fd().try_clone_to_owned() {
        Ok(fd) => std::fs::File::from(fd),
        Err(_) => return 1,
    };
    let mut out = std::io::BufWriter::new(out);
    run_with_writers(f, args, &mut out, &mut err)
}

pub(crate) fn run_with_writers(
    f: fn(&[String], &mut dyn Write, &mut dyn Write) -> u8,
    args: &[String],
    out: &mut dyn Write,
    err: &mut dyn Write,
) -> u8 {
    let mut out = CheckedWriter {
        inner: out,
        failure: None,
    };
    let mut err = CheckedWriter {
        inner: err,
        failure: None,
    };
    let code = f(args, &mut out, &mut err);
    let _ = out.flush();
    if let Some(reason) = &out.failure {
        let _ = writeln!(err, "og dev: stdout: {reason}");
    }
    let _ = err.flush();
    if code == 0 && (out.failure.is_some() || err.failure.is_some()) {
        1
    } else {
        code
    }
}

/// Remember errors even when an older verb ignores its Write result.
struct CheckedWriter<'a> {
    inner: &'a mut dyn Write,
    failure: Option<String>,
}
impl Write for CheckedWriter<'_> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        let result = match self.inner.write(bytes) {
            Ok(0) if !bytes.is_empty() => Err(std::io::Error::from(std::io::ErrorKind::WriteZero)),
            result => result,
        };
        if let Err(e) = &result {
            self.failure.get_or_insert_with(|| e.to_string());
        }
        result
    }
    fn flush(&mut self) -> std::io::Result<()> {
        let result = self.inner.flush();
        if let Err(e) = &result {
            self.failure.get_or_insert_with(|| e.to_string());
        }
        result
    }
}

fn unknown(verb: &str) -> u8 {
    eprint!("{USAGE}");
    eprintln!("og dev: error: unknown verb '{verb}'");
    2
}

/// Runs `og dev ARGS`; returns the exit code.
pub fn main(args: &[String]) -> u8 {
    match args.first().map(String::as_str) {
        Some("parity-compare") => parity::cli(&args[1..]),
        Some("golden-claims") => golden_claims::cli(&args[1..]),
        Some("contract") => run(contract::cli, &args[1..]),
        Some("schema") => run(schema::cli, &args[1..]),
        Some("report-only") => run(report_only::cli, &args[1..]),
        Some("reuse") => run(reuse::cli, &args[1..]),
        Some("scan") => match args.get(1).map(String::as_str) {
            Some("personal-data") => run(personal_data::cli, &args[2..]),
            Some("images") => run(images::cli_scan, &args[2..]),
            _ => unknown(args.get(1).map_or("scan", String::as_str)),
        },
        Some("versions") => match args.get(1).map(String::as_str) {
            Some("check-run") => run(versions::cli_check_run, &args[2..]),
            Some("expand") => run(versions::cli_expand, &args[2..]),
            Some("coupled") => run(images::cli_coupled, &args[2..]),
            _ => unknown(args.get(1).map_or("versions", String::as_str)),
        },
        Some("links") => run(links::cli, &args[1..]),
        Some("pgs") => run(pgs::cli, &args[1..]),
        Some("fixture") => run(fixture::cli, &args[1..]),
        Some("evidence") => run(evidence::cli, &args[1..]),
        Some("renovate-check") => run(renovate::cli, &args[1..]),
        Some("pharmcat") => run(pharmcat::cli, &args[1..]),
        Some("nf-trace") => run(nf_trace::cli, &args[1..]),
        Some("smoke") => run(smoke::cli, &args[1..]),
        Some("build") => run(build::cli, &args[1..]),
        Some("helpers") => run(helpers::cli, &args[1..]),
        Some("install-manifest") => run(install_manifest::cli, &args[1..]),
        Some("demo-sample") => run(demo::cli, &args[1..]),
        Some("demo-events") => run(demo_events::cli, &args[1..]),
        Some("params-doc") => run(params_doc::cli, &args[1..]),
        Some("python-gate") => run(python_gate::cli, &args[1..]),
        Some("everything-check") => run(everything::cli, &args[1..]),
        Some("licences") => run(licences::cli, &args[1..]),
        Some("docs-check") => run(docs_checks::cli, &args[1..]),
        Some("stub-http") => run(stub_http::cli, &args[1..]),
        Some("steps-check") => run(steps_check::cli, &args[1..]),
        Some("site-check") => run(site_check::cli, &args[1..]),
        Some("traits-sources") => run(traits_sources::cli, &args[1..]),
        Some("pictures") => run(pictures::cli, &args[1..]),
        Some("-h" | "--help") => {
            print!("{USAGE}");
            0
        }
        Some(other) => unknown(other),
        None => {
            eprint!("{USAGE}");
            eprintln!("og dev: error: the following arguments are required: verb");
            2
        }
    }
}

#[cfg(test)]
mod stream_tests {
    use super::*;
    struct Fails {
        flush_only: bool,
    }
    impl Write for Fails {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            if self.flush_only {
                Ok(bytes.len())
            } else {
                Err(std::io::Error::other("write control"))
            }
        }
        fn flush(&mut self) -> std::io::Result<()> {
            if self.flush_only {
                Err(std::io::Error::other("flush control"))
            } else {
                Ok(())
            }
        }
    }
    #[test]
    fn stdio_process_control() {
        if let Ok(verb) = std::env::var("OG_DEV_STREAM_CONTROL") {
            std::process::exit(i32::from(main(&[verb, "--help".into()])));
        }
    }

    #[test]
    fn read_only_stdout_descriptor_makes_added_verbs_fail() {
        let path = std::env::temp_dir().join(format!("og-stream-fd-{}", std::process::id()));
        std::fs::write(&path, b"previous bytes").unwrap();
        for verb in ["fixture", "evidence", "renovate-check"] {
            let result = std::process::Command::new(std::env::current_exe().unwrap())
                .args([
                    "--exact",
                    "stream_tests::stdio_process_control",
                    "--nocapture",
                ])
                .env("OG_DEV_STREAM_CONTROL", verb)
                .stdout(std::fs::File::open(&path).unwrap())
                .output()
                .unwrap();
            assert!(!result.status.success(), "{verb} silently lost stdout");
            assert!(
                String::from_utf8_lossy(&result.stderr).contains("og dev: stdout:"),
                "{verb}: {:?}",
                result.stderr
            );
            assert_eq!(std::fs::read(&path).unwrap(), b"previous bytes");
        }
        std::fs::remove_file(path).unwrap();
    }

    pub(crate) fn assert_status_errors(
        verb: fn(&[String], &mut dyn Write, &mut dyn Write) -> u8,
        args: &[String],
        writes: bool,
    ) {
        for flush_only in [false, true] {
            let mut bad = Fails { flush_only };
            let mut err = Vec::new();
            assert_eq!(
                run_with_writers(verb, args, &mut bad, &mut err),
                u8::from(writes || flush_only),
                "{}",
                String::from_utf8_lossy(&err)
            );
        }
    }

    #[test]
    fn added_verbs_propagate_write_and_flush_errors() {
        let verbs = [fixture::cli, evidence::cli, renovate::cli];
        for verb in verbs {
            for flush_only in [false, true] {
                let mut bad = Fails { flush_only };
                let mut err = Vec::new();
                assert_eq!(
                    run_with_writers(verb, &["--help".into()], &mut bad, &mut err),
                    1
                );
                assert!(String::from_utf8(err).unwrap().contains("stdout:"));
            }
        }
    }
    #[test]
    fn shared_runner_checks_stderr_and_an_empty_stdout() {
        fn clean(_: &[String], _: &mut dyn Write, err: &mut dyn Write) -> u8 {
            let _ = writeln!(err, "status");
            0
        }
        for flush_only in [false, true] {
            assert_eq!(
                run_with_writers(clean, &[], &mut Vec::new(), &mut Fails { flush_only }),
                1
            );
        }
        assert_eq!(
            run_with_writers(clean, &[], &mut Fails { flush_only: true }, &mut Vec::new()),
            1
        );
    }
}

#[cfg(test)]
mod usage_tests {
    use super::*;
    use std::collections::BTreeSet;

    /// Every `(verb, sub-verb)` pair a usage text names: the first word after
    /// `og dev VERB` that is no option or placeholder, split at `|`.
    fn sub_verbs(text: &str) -> BTreeSet<(String, String)> {
        let mut pairs = BTreeSet::new();
        for line in text.lines() {
            let mut rest = line;
            while let Some(at) = rest.find("og dev ") {
                rest = &rest[at + "og dev ".len()..];
                let mut words = rest.split_whitespace();
                let (Some(verb), Some(sub)) = (words.next(), words.next()) else {
                    continue;
                };
                let is_word = |w: &str| {
                    w.starts_with(|c: char| c.is_ascii_lowercase())
                        && w.chars()
                            .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '-')
                };
                if !is_word(verb) {
                    continue;
                }
                for alt in sub.split('|') {
                    if is_word(alt) {
                        pairs.insert((verb.to_owned(), alt.to_owned()));
                    }
                }
            }
        }
        pairs
    }

    /// `og dev --help` names every sub-verb each verb's own usage names, so
    /// a sub-verb added to a verb cannot stay out of the help.
    #[test]
    fn og_dev_usage_lists_every_sub_verb() {
        type Verb = fn(&[String], &mut dyn Write, &mut dyn Write) -> u8;
        let verbs: [(&str, Verb); 13] = [
            ("pgs", pgs::cli),
            ("fixture", fixture::cli),
            ("evidence", evidence::cli),
            ("pharmcat", pharmcat::cli),
            ("nf-trace", nf_trace::cli),
            ("smoke", smoke::cli),
            ("build", build::cli),
            ("licences", licences::cli),
            ("demo-sample", demo::cli),
            ("pictures", pictures::cli),
            ("scan personal-data", personal_data::cli),
            ("scan images", images::cli_scan),
            ("versions", versions::cli_check_run),
        ];
        let listed = sub_verbs(USAGE);
        let mut missing = Vec::new();
        for (name, verb) in verbs {
            let (mut out, mut err) = (Vec::new(), Vec::new());
            verb(&["--help".into()], &mut out, &mut err);
            out.extend(err);
            let own = sub_verbs(&String::from_utf8_lossy(&out));
            assert!(!own.is_empty(), "og dev {name} --help names no sub-verb");
            missing.extend(own.difference(&listed).cloned());
        }
        assert!(
            missing.is_empty(),
            "og dev --help lacks: {}",
            missing
                .iter()
                .map(|(v, s)| format!("{v} {s}"))
                .collect::<Vec<_>>()
                .join(", ")
        );
    }

    #[test]
    fn og_dev_usage_lists_every_install_manifest_form() {
        for form in super::install_manifest::USAGE.lines() {
            let form = form.trim_start_matches("usage: ").trim();
            assert!(
                super::USAGE.contains(&format!("       {form}\n")),
                "og dev usage lacks: {form}"
            );
        }
    }
}
