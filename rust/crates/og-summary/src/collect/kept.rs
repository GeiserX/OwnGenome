//! The results that stay although nobody can check what they were made from.
//!
//! `kept_without_bam`: the steps that did not run because the BAM is gone, and
//! whose result of an earlier run stays. `run-all.sh` records them as
//! [`NO_BAM`]. A step made again after that run is not one of them.
//!
//! `inputs_unknown`: the steps whose result OwnGenome 1.0 made and this
//! release kept. The run record of 1.0 says nothing about the content of the
//! reference the calls were made on, so nobody can say that it is the one in
//! use (`scripts/lib/kept-result.sh`).

use super::Input;
use super::model::{RUN_ALL_STEPS, RunStatus, is_stale};
use super::scan::FolderIndex;

/// The key of summary.json. It is there only when a step is in it.
pub const KEY: &str = "inputs_unknown";

/// The key of the steps without their BAM. It is there only with a step in it.
pub const KEY_NO_BAM: &str = "kept_without_bam";

/// What `run-all.sh` records for such a step (a test keeps the two in step).
pub const NO_BAM: &str = "skipped (no BAM, old result kept)";

/// The main results that `assets/output_contract.tsv` does not name: a row
/// there is a promise to keep the path (a test keeps them in step with the
/// scripts, and another one finds a step without any). With who writes it, as
/// in the contract: the script (bash) or the pipeline (nextflow).
const RESULTS: [(&str, &str, &str); 10] = [
    ("03b", "vcf_freebayes/{sample}.vcf.gz", "bash"),
    (
        "03c",
        "vcf_strelka2/results/variants/variants.vcf.gz",
        "bash",
    ),
    ("03d", "vcf_octopus/{sample}.vcf.gz", "bash"),
    ("04a", "sv_tiddit/{sample}_sv.vcf.gz", "bash"),
    ("04b", "sv_gridss/{sample}_gridss.vcf.gz", "bash"),
    ("09", "expansion_hunter/{sample}_eh.vcf", "bash"),
    (
        "10",
        "telomere/{sample}/{sample}/{sample}_summary.tsv",
        "bash",
    ),
    ("10", "telomere/{sample}/{sample}_summary.tsv", "nextflow"),
    ("15", "duphold/{sample}_sv_filtered.vcf.gz", "bash"),
    ("29", "somatic/{sample}_somatic_filtered.vcf.gz", "bash"),
];

/// GRIDSS writes every call first and the high-confidence ones from them. A
/// run that stopped in between left one of the two, so it did not finish.
const GRIDSS: (&str, [&str; 2]) = (
    "04b",
    [
        "sv_gridss/{sample}_gridss.vcf.gz",
        "sv_gridss/{sample}_gridss.high.vcf.gz",
    ],
);

/// The steps the last run skipped for want of the BAM, with an earlier
/// result that stays, in the order of the pipeline. A step that was made again
/// since, by hand and with the BAM back, is left out.
pub fn without_bam(
    run: Option<&RunStatus>,
    input: &Input,
    index: &FolderIndex,
) -> Vec<&'static str> {
    let Some(run) = run else {
        return Vec::new();
    };
    let mut steps: Vec<_> = RUN_ALL_STEPS
        .iter()
        .copied()
        .filter(|step| run.steps.get(*step).is_some_and(|r| r == NO_BAM))
        .collect();
    if !steps.is_empty()
        && let Some(started) = run.started_epoch
        && let Ok(contract) =
            std::fs::read_to_string(crate::join(&input.assets, "output_contract.tsv"))
    {
        steps.retain(|step| !made_again(step, started, &contract, input, index));
    }
    steps
}

/// Whether every result file of STEP that is there was written since the run
/// STARTED, which itself wrote none. One old file is enough for "no": the step
/// was made again in part. No file, or one without a time, is a "no" as well.
///
/// The script of a step writes some results under another name than the
/// pipeline. The reports then read the script's file, so the old one of the
/// pipeline beside it does not count.
fn made_again(
    step: &str,
    started: f64,
    contract: &str,
    input: &Input,
    index: &FolderIndex,
) -> bool {
    let sample = pycompat::mtime::escape(&input.sample);
    let files = |path: &str| index.all(&path.replace("{sample}", &sample));
    if step == GRIDSS.0 && GRIDSS.1.iter().any(|path| files(path).is_empty()) {
        return false;
    }
    // The path, and who writes it: the script (bash), the pipeline (nextflow)
    // or both.
    let named = contract.lines().filter_map(|l| {
        let c: Vec<&str> = l.split('\t').collect();
        let path = c.get(1)?.strip_prefix("{sample}/")?;
        (c[0] == "file" && c.get(2) == Some(&step))
            .then(|| (path, c.get(4).copied().unwrap_or("both")))
    });
    let own = RESULTS
        .iter()
        .filter(|(s, _, _)| *s == step)
        .map(|(_, path, writer)| (*path, *writer));
    let mut found: Vec<(&str, bool)> = Vec::new();
    for (path, writer) in named.chain(own) {
        // An index or a run record can be new beside a result that is not.
        if [".tbi", ".csi", ".bai", ".run"] // index-gate: not-an-open
            .iter()
            .any(|x| path.ends_with(x))
        {
            continue;
        }
        for rel in files(path) {
            let file = crate::join(&input.sample_dir, rel);
            let new = pycompat::mtime::mtime(std::path::Path::new(&file))
                .is_ok_and(|t| !is_stale(t, started));
            found.push((writer, new));
        }
    }
    if found.iter().any(|(writer, _)| *writer == "bash") {
        found.retain(|(writer, _)| *writer != "nextflow");
    }
    !found.is_empty() && found.iter().all(|(_, new)| *new)
}

/// The last line of the record of a kept result: `KEPT_MARK` of
/// `scripts/lib/kept-result.sh` (a test keeps the two in step).
pub const MARK: &str =
    "inputs unknown: made by OwnGenome 1.0, which did not record the content of the reference";

/// The steps that keep such a result, the folder of each and its VCF there
/// (`{}` is the sample).
const STEPS: [(&str, &str, &str); 4] = [
    ("03a (GATK HaplotypeCaller)", "vcf_gatk", "{}.vcf.gz"),
    ("03b (FreeBayes)", "vcf_freebayes", "{}.vcf.gz"),
    (
        "03c (Strelka2)",
        "vcf_strelka2",
        "results/variants/variants.vcf.gz",
    ),
    ("03d (Octopus)", "vcf_octopus", "{}.vcf.gz"),
];

/// Whether a run record leaves the reference unknown: it carries [`MARK`], or
/// it is still one of 1.0 (the settings and the stamp of the BAM, no more)
/// because the step was not asked for since the upgrade.
fn unknown(record: &str) -> bool {
    let lines: Vec<&str> = record.lines().collect();
    lines.last() == Some(&MARK) || lines.len() == 2
}

/// The steps of the sample folder with a result kept from 1.0, in step order.
/// A run record without its VCF or the index is no result: deleting the VCF is
/// how a person asks for the step again.
pub fn steps(input: &Input, index: &FolderIndex) -> Vec<&'static str> {
    let sample = pycompat::mtime::escape(&input.sample);
    STEPS
        .iter()
        .filter(|(_, dir, vcf)| {
            let vcf = format!("{dir}/{}", vcf.replace("{}", &sample));
            index.first(&[format!("{vcf}.tbi")]).is_some() && index.first(&[vcf]).is_some() // index-gate: not-an-open
        })
        .filter(|(_, dir, _)| {
            index
                .first(&[format!("{dir}/{sample}.run")])
                .and_then(|rel| std::fs::read_to_string(crate::join(&input.sample_dir, rel)).ok())
                .is_some_and(|record| unknown(&record))
        })
        .map(|(step, _, _)| *step)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::collect::post;
    use crate::testutil::Dir;
    use pycompat::json::Value;

    const DESC: &str =
        "INTERVALS= scatter=true bam=/g/S/aligned/S_sorted.bam reference=/g/r.fa image=i";
    const STAMP: &str = "f\t1\t2\taa\tbb";

    #[test]
    fn the_mark_is_the_one_the_steps_write() {
        let lib = include_str!("../../../../../scripts/lib/kept-result.sh");
        assert!(lib.contains(&format!("KEPT_MARK=\"{MARK}\"\n")));
    }

    #[test]
    fn the_steps_without_their_bam_come_from_the_run_status() {
        let run_all = include_str!("../../../../../scripts/run-all.sh");
        assert!(run_all.contains(&format!("st=\"{NO_BAM}\"")));
        assert!(run_all.contains(&format!("\\t{NO_BAM}\\n")));
        let run = RunStatus::parse(&format!(
            "step\t29\t{NO_BAM}\nstep\t04\tskipped (no BAM)\nstep\t16b\t{NO_BAM}\nstep\t06\tok\n"
        ));
        let d = Dir::new("kept-status");
        std::fs::create_dir_all(d.path("S")).unwrap();
        let (input, index) = folder(&d);
        assert_eq!(without_bam(Some(&run), &input, &index), ["16b", "29"]);
        assert!(without_bam(None, &input, &index).is_empty());
    }

    fn repo(p: &str) -> String {
        format!("{}/../../../{p}", env!("CARGO_MANIFEST_DIR"))
    }

    fn folder(d: &Dir) -> (Input, FolderIndex) {
        let input = Input {
            sample: "S".into(),
            sample_dir: d.path("S"),
            declared_sex: None,
            assets: repo("assets"),
            group: crate::collect::Group::All,
            tables: String::new(),
        };
        let index = FolderIndex::walk(std::path::Path::new(&input.sample_dir));
        (input, index)
    }

    #[test]
    fn a_step_made_again_after_the_run_is_not_kept_any_more() {
        const START: u64 = 1_700_000_000;
        const OLD: u64 = START - 3600;
        const NEW: u64 = START + 3600;
        let coverage = "coverage/S.regions.bed.gz";
        let summary = "coverage/S.mosdepth.summary.txt";
        let hba = "paralogs/S_hba_copy_number.tsv";
        let pms2 = "paralogs/S_pms2_copy_number.tsv";
        let (octopus, record) = ("vcf_octopus/S.vcf.gz", "vcf_octopus/S.run");
        // The step, its files with their times, and whether it stays listed.
        type Case<'a> = (&'a str, &'a [(&'a str, u64)], bool);
        let telomere = "telomere/S/S/S_summary.tsv";
        let piped = "telomere/S/S_summary.tsv";
        let (raw, high) = (
            "sv_gridss/S_gridss.vcf.gz",
            "sv_gridss/S_gridss.high.vcf.gz",
        );
        let bash = "mosdepth/S.mosdepth.summary.txt";
        let cases: [Case; 28] = [
            ("16b", &[], true),
            ("16b", &[(coverage, OLD), (summary, OLD)], true),
            ("16b", &[(coverage, NEW), (summary, NEW)], false),
            ("16b", &[(coverage, START)], false),
            ("16b", &[(coverage, START - 1)], true),
            // Made again in part.
            ("16b", &[(coverage, NEW), (summary, OLD)], true),
            ("03d", &[(octopus, OLD)], true),
            ("03d", &[(octopus, NEW)], false),
            // Only the index, only the run record.
            (
                "03d",
                &[(octopus, OLD), ("vcf_octopus/S.vcf.gz.tbi", NEW)], // index-gate: not-an-open
                true,
            ),
            ("03d", &[(octopus, OLD), (record, NEW)], true),
            ("03d", &[(record, NEW)], true),
            // One old file of a row whose name varies.
            ("35", &[(hba, NEW), (pms2, OLD)], true),
            ("35", &[(hba, NEW), (pms2, NEW)], false),
            // The contract names only the folder.
            ("10", &[(telomere, OLD)], true),
            ("10", &[(telomere, NEW)], false),
            // The pipeline has one folder less.
            ("10", &[(piped, OLD)], true),
            ("10", &[(piped, NEW)], false),
            ("10", &[(piped, OLD), (telomere, NEW)], false),
            ("10", &[(piped, NEW), (telomere, OLD)], true),
            // GRIDSS writes the high-confidence calls last.
            ("04b", &[(raw, NEW), (high, NEW)], false),
            ("04b", &[(raw, NEW)], true),
            ("04b", &[(high, NEW)], true),
            ("04b", &[(raw, NEW), (high, OLD)], true),
            // The script's file is read before the old one of the pipeline.
            ("16b", &[(coverage, OLD), (bash, NEW)], false),
            ("16b", &[(coverage, OLD), (bash, OLD)], true),
            ("09", &[("expansion_hunter/S.vcf", OLD)], true),
            (
                "09",
                &[
                    ("expansion_hunter/S.vcf", OLD),
                    ("expansion_hunter/S_eh.vcf", NEW),
                ],
                false,
            ),
            // The new file of another step.
            ("03d", &[(octopus, OLD), ("vcf_gatk/S.vcf.gz", NEW)], true),
        ];
        for (step, files, listed) in cases {
            let d = Dir::new("kept-again");
            std::fs::create_dir_all(d.path("S")).unwrap();
            for (name, at) in files {
                d.put(&format!("S/{name}"), "x\n");
                std::fs::File::options()
                    .write(true)
                    .open(d.path(&format!("S/{name}")))
                    .unwrap()
                    .set_modified(std::time::UNIX_EPOCH + std::time::Duration::from_secs(*at))
                    .unwrap();
            }
            let (mut input, index) = folder(&d);
            let run =
                |meta: &str| Some(RunStatus::parse(&format!("{meta}step\t{step}\t{NO_BAM}\n")));
            let timed = run(&format!("meta\tstarted_epoch\t{START}\n"));
            let got = without_bam(timed.as_ref(), &input, &index);
            assert_eq!(got == [step], listed, "{step} {files:?}: {got:?}");
            // In doubt it stays: no start time, or no contract.
            assert_eq!(without_bam(run("").as_ref(), &input, &index), [step]);
            input.assets = d.path("none");
            assert_eq!(without_bam(timed.as_ref(), &input, &index), [step]);
        }
    }

    #[test]
    fn a_new_index_or_run_record_alone_is_no_result() {
        let files = [("S.vcf.gz.tbi", false), ("S.run", false), ("S.vcf", true)]; // index-gate: not-an-open
        for (name, again) in files {
            let d = Dir::new("kept-index");
            d.put(&format!("S/calls/{name}"), "x\n");
            let (input, index) = folder(&d);
            let row = format!("file\t{{sample}}/calls/{name}\t04a\n");
            assert_eq!(
                made_again("04a", 1.0, &row, &input, &index),
                again,
                "{name}"
            );
        }
    }

    /// Every step that run-all.sh can record as [`NO_BAM`] leaves the list once
    /// its script wrote its results again. A step whose rows in the contract are
    /// folders, or files of the pipeline only, needs its result in [`RESULTS`].
    #[test]
    fn every_step_without_its_bam_can_be_made_again() {
        const START: u64 = 1_700_000_000;
        let run_all = std::fs::read_to_string(repo("scripts/run-all.sh")).unwrap();
        // The steps of the plan, and the scripts that keep a result by themselves.
        let plan = run_all
            .split_once(r#"[[ -n "$NOBAM" || " "#)
            .unwrap()
            .1
            .split_once('"')
            .unwrap()
            .0;
        let mut steps: Vec<String> = plan.split_whitespace().map(str::to_owned).collect();
        for e in std::fs::read_dir(repo("scripts")).unwrap() {
            let p = e.unwrap().path();
            if p.extension().is_some_and(|x| x == "sh")
                && std::fs::read_to_string(&p)
                    .unwrap()
                    .lines()
                    // Some name the BAM for the call: `if BAM=... keep_without_bam`.
                    .any(|l| l.trim().starts_with("if ") && l.contains(" keep_without_bam "))
            {
                let name = p.file_name().unwrap().to_str().unwrap();
                steps.push(name.split_once('-').unwrap().0.to_owned());
            }
        }
        for s in ["10", "16b", "35", "35b", "03a", "04b", "29"] {
            assert!(steps.iter().any(|x| x == s), "{s} is not in {steps:?}");
        }
        let contract = std::fs::read_to_string(repo("assets/output_contract.tsv")).unwrap();
        // Step 33 first removes what the pipeline alone keeps there.
        let qc = std::fs::read_to_string(repo("scripts/33-sample-qc.sh")).unwrap();
        let removed = [
            r#"rm -f "${OUT}/somalier/"*.somalier "#,
            r#" "${OUT}/verifybamid2/${SAMPLE}".* "#,
        ];
        for step in &steps {
            let rows: Vec<Vec<&str>> = contract
                .lines()
                .map(|l| l.split('\t').collect())
                // An internal file is never published.
                .filter(|c: &Vec<&str>| {
                    c[0] == "file" && c[2] == step && c[5] != "dir" && c[6] != "internal"
                })
                .collect();
            let own = RESULTS.iter().filter(|(s, _, w)| s == step && *w == "bash");
            assert!(
                own.clone().count() > 0
                    || rows
                        .iter()
                        .any(|c| c[4] != "nextflow" && !["text", "index"].contains(&c[5])),
                "step {step}: the contract names no file its script writes; add its main result to RESULTS"
            );
            let files: Vec<(String, bool)> = rows
                .iter()
                .filter_map(|c| Some((c[1].strip_prefix("{sample}/")?, c[4] != "nextflow")))
                .chain(own.map(|(_, p, _)| (*p, true)))
                .map(|(p, script)| (p.replace("{sample}", "S").replace('*', "x"), script))
                .collect();
            for again in [false, true] {
                let d = Dir::new("kept-every");
                for (name, script) in &files {
                    if again && !script && step == "33" {
                        let dir = name.split('/').nth(1).unwrap();
                        assert!(
                            removed
                                .iter()
                                .any(|r| r.contains(&format!("/{dir}/")) && qc.contains(r)),
                            "step 33 leaves {name}"
                        );
                        continue;
                    }
                    d.put(&format!("S/{name}"), "x\n");
                    let at = if again && *script {
                        START + 60
                    } else {
                        START - 60
                    };
                    std::fs::File::options()
                        .write(true)
                        .open(d.path(&format!("S/{name}")))
                        .unwrap()
                        .set_modified(std::time::UNIX_EPOCH + std::time::Duration::from_secs(at))
                        .unwrap();
                }
                let (input, index) = folder(&d);
                assert_eq!(
                    made_again(step, START as f64, &contract, &input, &index),
                    again,
                    "step {step}: {files:?}"
                );
            }
        }
    }

    #[test]
    fn the_results_outside_the_contract_are_those_the_scripts_write() {
        let contract = std::fs::read_to_string(repo("assets/output_contract.tsv")).unwrap();
        for (step, path, writer) in RESULTS {
            assert!(
                !contract.contains(&format!("\t{{sample}}/{path}\t")),
                "{path} is in the contract now"
            );
            if writer == "nextflow" {
                // The reader looks for the pipeline's file by the same name.
                let reader = include_str!("group_c/tables.rs");
                assert!(reader.contains(&path.replace("{sample}", "{s_}")), "{path}");
                continue;
            }
            let script = std::fs::read_dir(repo("scripts"))
                .unwrap()
                .map(|e| e.unwrap().path())
                .find(|p| {
                    let n = p.file_name().unwrap().to_str().unwrap();
                    n.starts_with(&format!("{step}-")) && n.ends_with(".sh")
                })
                .unwrap();
            let text = std::fs::read_to_string(script).unwrap();
            let path = path.replace("{sample}", "${SAMPLE}");
            assert!(
                path.match_indices('/').any(|(i, _)| {
                    let (dir, name) = (&path[..i], &path[i + 1..]);
                    text.contains(&format!("OUTPUT_DIR=\"${{SAMPLE_DIR}}/{dir}\"\n"))
                        && (text.contains(&format!("\"${{OUTPUT_DIR}}/{name}\""))
                            || text.contains(&format!("=\"{name}\"\n")))
                }),
                "step {step} does not write {path}"
            );
        }
    }

    #[test]
    fn a_kept_and_an_untouched_result_of_1_0_are_unknown_and_a_new_one_is_not() {
        let new = format!("{DESC}\n{STAMP}\n{STAMP}\n{STAMP}\n");
        assert!(unknown(&format!("{DESC}\n{STAMP}\n")));
        assert!(unknown(&format!("{new}{MARK}\n")));
        assert!(!unknown(&new));
        assert!(!unknown(""));
    }

    #[test]
    fn the_steps_of_a_folder_come_in_order_and_only_those_with_an_old_result() {
        let d = std::env::temp_dir().join(format!("og-kept-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        for (dir, record) in [
            ("vcf_octopus", format!("{DESC}\n{STAMP}\n")),
            ("vcf_freebayes", format!("{DESC}\n{STAMP}\n")),
            ("vcf_strelka2", format!("{DESC}\n{STAMP}\n")),
            (
                "vcf_gatk",
                format!("{DESC}\n{STAMP}\n{STAMP}\n{STAMP}\n{MARK}\n"),
            ),
        ] {
            std::fs::create_dir_all(d.join(dir)).unwrap();
            std::fs::write(d.join(dir).join("S.run"), record).unwrap();
            let vcf = d.join(dir).join(if dir == "vcf_strelka2" {
                "results/variants/variants.vcf.gz"
            } else {
                "S.vcf.gz"
            });
            std::fs::create_dir_all(vcf.parent().unwrap()).unwrap();
            std::fs::write(&vcf, "v").unwrap();
            std::fs::write(vcf.with_extension("gz.tbi"), "t").unwrap(); // index-gate: not-an-open
        }
        let input = Input {
            sample: "S".into(),
            sample_dir: d.to_str().unwrap().into(),
            declared_sex: None,
            assets: String::new(),
            group: crate::collect::Group::All,
            tables: String::new(),
        };
        let got = || steps(&input, &FolderIndex::walk(&d));
        assert_eq!(got(), STEPS.map(|(step, _, _)| step));
        // A new record is not one of 1.0.
        std::fs::write(
            d.join("vcf_freebayes/S.run"),
            format!("{DESC}\n{STAMP}\n{STAMP}\n{STAMP}\n"),
        )
        .unwrap();
        assert_eq!(
            got(),
            [
                "03a (GATK HaplotypeCaller)",
                "03c (Strelka2)",
                "03d (Octopus)"
            ]
        );
        // Without the VCF, or without its index, no result is there to keep.
        std::fs::remove_file(d.join("vcf_gatk/S.vcf.gz")).unwrap();
        std::fs::remove_file(d.join("vcf_strelka2/results/variants/variants.vcf.gz")).unwrap();
        assert_eq!(got(), ["03d (Octopus)"]);
        std::fs::remove_file(d.join("vcf_octopus/S.vcf.gz.tbi")).unwrap(); // index-gate: not-an-open
        assert!(got().is_empty());
        let _ = std::fs::remove_dir_all(&d);
    }

    /// Without the BAM, run-all.sh moves the results made with the reads to
    /// `previous/` in the step's folder. The report, the live page and `og mcp`
    /// show what is collected here, so those files must change nothing.
    #[test]
    fn files_in_previous_are_not_read_as_results() {
        let repo = |p: &str| format!("{}/../../../{p}", env!("CARGO_MANIFEST_DIR"));
        let contract = std::fs::read_to_string(repo("assets/output_contract.tsv")).unwrap();
        let files: Vec<(&str, String)> = contract
            .lines()
            .map(|l| l.split('\t').collect::<Vec<_>>())
            .filter(|c| c[0] == "file" && ["06", "12", "17", "31", "41"].contains(&c[2]))
            .filter_map(|c| c[1].strip_prefix("{sample}/")?.split_once('/'))
            .filter(|(_, name)| !name.contains(['*', '/']))
            .map(|(dir, name)| (dir, name.replace("{sample}", "S")))
            .collect();
        let d = Dir::new("kept-previous");
        let input = Input {
            sample: "S".into(),
            sample_dir: d.path("S"),
            declared_sex: None,
            assets: repo("assets"),
            group: crate::collect::Group::All,
            tables: crate::collect::group_c::util::default_tables(),
        };
        let both = || {
            [post::collect(&input), post::collect_within(&input)].map(|v| {
                let Value::Object(mut m) = v.unwrap() else {
                    panic!()
                };
                m.shift_remove("generated_utc");
                m
            })
        };
        std::fs::create_dir_all(d.path("S")).unwrap();
        let empty = both();
        for (dir, name) in &files {
            d.put(&format!("S/{dir}/previous/{name}"), "h\nx\n");
        }
        assert!(both() == empty, "a file in previous/ was read");
        // The same files in the step's own folder are read.
        for folder in ["clinvar", "mito", "cpsr", "slivar", "bloodtype"] {
            for (dir, name) in files.iter().filter(|(dir, _)| *dir == folder) {
                d.put(&format!("S/{dir}/{name}"), "h\nx\n");
            }
            let read = both();
            assert!(read[0] != empty[0] && read[1] != empty[1], "{folder}");
            std::fs::remove_dir_all(d.path(&format!("S/{folder}"))).unwrap();
        }
    }
}
