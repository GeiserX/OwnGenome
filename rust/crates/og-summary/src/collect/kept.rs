//! The results that stay although nobody can check what they were made from.
//!
//! `kept_without_bam`: the steps that did not run because the BAM is gone, and
//! whose result of an earlier run stays. `run-all.sh` records them as
//! [`NO_BAM`].
//!
//! `inputs_unknown`: the steps whose result OwnGenome 1.0 made and this
//! release kept. The run record of 1.0 says nothing about the content of the
//! reference the calls were made on, so nobody can say that it is the one in
//! use (`scripts/lib/kept-result.sh`).

use super::Input;
use super::model::{RUN_ALL_STEPS, RunStatus};
use super::scan::FolderIndex;

/// The key of summary.json. It is there only when a step is in it.
pub const KEY: &str = "inputs_unknown";

/// The key of the steps without their BAM. It is there only with a step in it.
pub const KEY_NO_BAM: &str = "kept_without_bam";

/// What `run-all.sh` records for such a step (a test keeps the two in step).
pub const NO_BAM: &str = "skipped (no BAM, old result kept)";

/// The steps the last run skipped for want of the BAM, with an earlier
/// result that stays, in the order of the pipeline.
pub fn without_bam(run: Option<&RunStatus>) -> Vec<&'static str> {
    let Some(run) = run else {
        return Vec::new();
    };
    RUN_ALL_STEPS
        .iter()
        .copied()
        .filter(|step| run.steps.get(*step).is_some_and(|r| r == NO_BAM))
        .collect()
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
        assert_eq!(without_bam(Some(&run)), ["16b", "29"]);
        assert!(without_bam(None).is_empty());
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
