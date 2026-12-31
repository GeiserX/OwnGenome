//! The other files a section reads. [`Section::new`] judges a section by the
//! time of its main file alone. A step made again in part, or one that failed
//! half-way, can leave a new main file beside an older one that the section
//! shows a value of too. The section stays `ok`, and names those files.

use super::model::{OlderFile, RunStatus, Section, State, is_stale};
use super::scan::FolderIndex;
use super::sections::Data;
use super::time::utc_minute;
use super::{Folder, Input};
use pycompat::json::Value;
use pycompat::mtime::{escape, fnmatch};

/// How the note of such a section starts.
pub const LEAD: &str = "In part from an earlier run";

/// The step that writes a file, and the file: `{s}` is the sample and `{dir}`
/// the folder of the section's main file, `{stem}` that file without its
/// extension; `|` parts the names a reader looks
/// for, first one first.
type Part = (&'static str, &'static str);

/// The section's own step.
const OWN: &str = "";

/// The files, beside its main file, that a section shows a value of, links to
/// or decides something with. A file the reader already leaves out when it is
/// older than the main one is not here, and neither is one of a step that
/// `run_status.tsv` does not record.
const PARTS: [(&str, &[Part]); 29] = [
    ("coverage", &[(OWN, "{dir}/{s}.regions.bed.gz")]),
    (
        "callability",
        &[(OWN, "{dir}/{s}_callability_exons.bed.gz")],
    ),
    (
        "clinvar",
        &[
            (OWN, "clinvar/{s}_clinvar_cdna_check.tsv"),
            (OWN, "clinvar/{s}_clinvar_cdna_scan.tsv"),
            (OWN, "clinvar/{s}_clinvar_deep_intronic.tsv"),
            (OWN, "clinvar/{s}_clinvar_conflicting.tsv"),
            // The export takes the VariationIDs from it.
            (OWN, "clinvar/{s}_clinvar_hits.tsv"),
            ("13", "vep/{s}_vep.vcf.gz"),
        ],
    ),
    ("carrier", &[(OWN, "clinvar/{s}_clinvar_cdna_check.tsv")]),
    (
        "acmg_sf",
        &[
            (OWN, "clinvar/{s}_clinvar_cdna_check.tsv"),
            ("23", "clinical/{s}_clinical.vcf.gz"),
        ],
    ),
    (
        "pharmcat",
        &[(OWN, "{stem}.html"), (OWN, "{stem}.pair.tsv")],
    ),
    (
        "cpic",
        &[
            (OWN, "{dir}/{s}_cpic_recommendations.txt"),
            (OWN, "{dir}/{s}_cpic.proof"),
            (OWN, COMPARISON),
            // Step 27 checks PharmCAT's calls against it.
            ("32", "pypgx/{s}_pypgx_summary.tsv"),
        ],
    ),
    (
        "pypgx",
        &[
            (OWN, "{dir}/{s}_cyp2d6_depth_check.tsv"),
            (OWN, "{dir}/{s}_pypgx_depth_check.tsv"),
            ("27", "cpic/{s}_cpic.proof"),
        ],
    ),
    (
        "parascopy",
        &[
            (OWN, "paralogs/{s}_*_copy_number.tsv"),
            (OWN, "paralogs/{s}_smn1_marker.tsv"),
            (OWN, "paralogs/{s}_cn_intervals.tsv"),
            (OWN, "paralogs/{s}_cyp21a2_psv.tsv"),
            (OWN, "paralogs/{s}_cn_dosage.tsv"),
        ],
    ),
    (
        "paralogs",
        &[
            ("35", "paralogs/{s}_smn_copy_number.tsv"),
            (OWN, "{dir}/{s}_paraphase_variants.tsv"),
        ],
    ),
    (
        "hla",
        &[
            (
                OWN,
                "hla_optitype/{s}_hla_concordance.tsv|hla_optitype/{s}_optitype_result.tsv",
            ),
            (OWN, "kir_t1k/{s}_kir_genotype.tsv|kir/{s}_kir_genotype.tsv"),
        ],
    ),
    (
        "prs",
        &[(OWN, "ancestry/{s}_ancestry.tsv|prs/{s}_ancestry.tsv")],
    ),
    ("ancestry_fine", &[(OWN, "ancestry_fine/{s}_painting.png")]),
    (
        "expansions",
        &[
            (OWN, "expansion_hunter/{s}_eh_catalog.json"),
            (OWN, "expansion_hunter/{s}_eh.json"),
            ("27", "cpic/{s}_phenotypes.tsv"),
            ("27", "cpic/{s}_cpic.proof"),
            ("27", COMPARISON),
            ("42", "traits/{s}_traits.tsv"),
        ],
    ),
    (
        "haplogroup",
        &[
            (OWN, "mito/{s}_haplocheck.txt"),
            (OWN, "mito/{s}_haplocheck.raw.txt"),
        ],
    ),
    ("y_tree", &[(OWN, "y_haplogroup/{s}_y_tree_path.tsv")]),
    (
        "lpa",
        &[
            ("42", "traits/{s}_traits.tsv"),
            (OWN, "{dir}/{s}_lpa_kiv2_4925.tsv"),
        ],
    ),
    (
        "locityper",
        &[
            (
                "08",
                "hla_t1k/{s}_hla_genotype.tsv|hla/{s}_hla_genotype.tsv",
            ),
            (
                "08",
                "kir_t1k/{s}_kir_genotype.tsv|kir/{s}_kir_genotype.tsv",
            ),
            ("21", "cyrius/{s}_cyp2d6.tsv"),
            ("32", "pypgx/{s}_pypgx_summary.tsv"),
        ],
    ),
    (
        "mito",
        &[
            (OWN, "mito/{s}_mtdna_copies.tsv"),
            (OWN, "mito/{s}_chrM_deletions.tsv"),
        ],
    ),
    ("traits", &[(OWN, "traits/{s}_genotype_rules.tsv")]),
    (
        "ancient",
        &[
            (OWN, "ancient/{s}_ancient_info.tsv"),
            (OWN, "ancient/{s}_ancient_pca.svg"),
        ],
    ),
    (
        "exomiser",
        &[
            (OWN, "{dir}/{s}_exomiser_terms.tsv"),
            (OWN, "{dir}/{s}_exomiser.ped"),
        ],
    ),
    ("chip", &[(OWN, "chip/{s}_chip_depth.tsv")]),
    ("mei", &[(OWN, "{dir}/{s}_mei.tsv")]),
    ("mosaic", &[(OWN, "mosaic/{s}_mocha.tsv")]),
    (
        "cpsr",
        &[
            (OWN, "cpsr/{s}.cpsr.grch38.html|cpsr/*.cpsr.*.html"),
            (OWN, "cpsr/{s}_cpsr_cdna_check.tsv"),
        ],
    ),
    // The table is the main file; the ACMG tier reads the VCF.
    (
        "clinical",
        &[
            ("06", "clinvar/{s}_clinvar_hits.vcf"),
            ("06", "clinvar/{s}_clinvar_cdna_check.tsv"),
            (OWN, "clinical/{s}_clinical.vcf.gz"),
        ],
    ),
    (
        "slivar",
        &[
            (OWN, "{dir}/{s}_compound_hets.tsv"),
            (OWN, "{dir}/{s}_compound_het_pairs.tsv"),
            (OWN, "{dir}/{s}_same_codon.tsv"),
        ],
    ),
    // How many SVs got no class comes from its status file. A run without that
    // file counts its input.
    (
        "annotsv",
        &[
            (
                OWN,
                "annotsv/{s}_annotsv_status.tsv|annotsv/{s}_annotsv_input.vcf",
            ),
            ("22", "sv_merged/{s}_sv_consensus.vcf.gz"),
        ],
    ),
];

/// What the two-hit rule reads for the carrier list, the ACMG card and the
/// clinical filter. A file with no deletion at a gene also decides: without
/// the file, a step that the run selected leaves the pair unresolved.
const TWO_HITS: [Part; 28] = [
    ("06", "clinvar/{s}_pass.vcf.gz"),
    ("16", "indexcov/*-indexcov.ped"),
    ("05", "annotsv/{s}_sv_class4_5_checked.tsv"),
    (
        "05",
        "annotsv/{s}_annotsv_status.tsv|annotsv/{s}_annotsv_input.vcf",
    ),
    ("22", "sv_merged/{s}_sv_consensus.vcf.gz"),
    ("35", "paralogs/{s}_*_copy_number.tsv"),
    ("35", "paralogs/{s}_cn_intervals.tsv"),
    ("35", "paralogs/{s}_cyp21a2_psv.tsv"),
    ("35", "paralogs/{s}_cn_dosage.tsv"),
    ("35b", PARAPHASE),
    ("04", "manta/results/variants/diploidSV.vcf.gz"),
    ("04", "manta/results/variants/diploidSV.raw.vcf.gz"),
    ("04", "manta/results/variants/candidateSV.vcf.gz"),
    ("04", "manta/diploidSV.vcf.gz"),
    ("04", "manta2/results/variants/diploidSV.vcf.gz"),
    ("04", "manta2/results/variants/diploidSV.raw.vcf.gz"),
    ("04", "manta2/results/variants/candidateSV.vcf.gz"),
    ("04a", "sv_tiddit/{s}_sv.vcf.gz"),
    ("04b", "sv_gridss/{s}_gridss.vcf.gz"),
    ("15", "duphold/{s}_sv_duphold.vcf"),
    ("15", "duphold/{s}_sv_filtered.vcf.gz"),
    ("15", "sv_filtered/{s}_sv_filtered.vcf.gz"),
    ("18", "cnvpytor/{s}_cnvs.vcf.gz"),
    ("18", "cnvpytor/{s}_cnvs.txt"),
    ("19", "delly/{s}_sv.vcf.gz"),
    ("50", "mei/{s}_megane.vcf"),
    ("51", "mosaic/{s}_mocha.tsv"),
    ("51", "mosaic/{s}_mocha_summary.tsv"),
];

/// Step 27's comparison of PharmCAT with pypgx.
const COMPARISON: &str = "pypgx/{s}_pharmcat_comparison.tsv";

/// Step 35b's table, whose name is one of step 35's kind.
const PARAPHASE: &str = "paralogs/{s}_paraphase_copy_number.tsv";

/// The files of a section, from both tables.
fn parts(key: &str) -> impl Iterator<Item = &'static Part> {
    let own = PARTS
        .iter()
        .find(|(k, _)| *k == key)
        .map_or(&[][..], |p| p.1);
    let shared = matches!(key, "carrier" | "acmg_sf" | "clinical");
    own.iter().chain(TWO_HITS.iter().filter(move |_| shared))
}

/// Names on each section that is `ok` its `PARTS` from an earlier run. Each
/// file is judged by the rule for a main file, with the result of the step
/// that writes it.
pub fn mark(sections: &mut [Section], input: &Input, folder: &Folder) {
    let Some(run) = folder.run.as_ref() else {
        return;
    };
    let report = old_report(sections, run);
    for section in sections.iter_mut().filter(|s| s.state == State::Ok) {
        // Without the ACMG tier, the clinical filter shows its table alone.
        if section.spec.key == "clinical" && !folder.secondary_findings {
            continue;
        }
        section.older_files = older_files(section, input, &folder.index, run);
        if shows_report(section) {
            section.older_files.extend(report.clone());
        }
        if !section.older_files.is_empty() {
            section.note = Some(format!("{LEAD}: {}", words(&section.older_files)));
        }
    }
}

/// The files, their dates and what their steps did. The files of one step
/// share its words.
fn words(files: &[OlderFile]) -> String {
    let mut steps: Vec<&OlderFile> = Vec::new();
    for f in files {
        if !steps.iter().any(|s| s.step == f.step) {
            steps.push(f);
        }
    }
    let of_step = |s: &&OlderFile| {
        let of = || files.iter().filter(|f| f.step == s.step);
        let mut names: Vec<&str> = Vec::new();
        for f in of() {
            if !names.contains(&f.file.as_str()) {
                names.push(&f.file);
            }
        }
        let first = of().map(|f| f.date.as_str()).min().unwrap_or_default();
        let last = of().map(|f| f.date.as_str()).max().unwrap_or_default();
        let dates = if first == last {
            first.to_owned()
        } else {
            format!("{first} to {last}")
        };
        format!(
            "{} ({dates}), step {} was {}",
            names.join(", "),
            s.step,
            s.result
        )
    };
    steps.iter().map(of_step).collect::<Vec<_>>().join("; ")
}

/// The folders `{dir}` stands for.
const FOLDERS: [&str; 11] = [
    "coverage", "cpic", "exomiser", "lpa", "mei", "mosdepth", "paralogs", "pharmcat", "pypgx",
    "slivar", "vcf",
];

/// The PharmCAT reports [`old_report`] and `{stem}` name.
const REPORTS: [&str; 7] = [
    "{dir}/{s}.report.json|{dir}/{s}.report.html",
    "{dir}/{s}.report.pair.tsv|{dir}/{s}_pharmcat.pair.tsv",
    "{dir}/{s}_pharmcat.json|{dir}/{s}_pharmcat.html",
    "{dir}/*.report.json|{dir}/*.report.html",
    "{dir}/*.report.pair.tsv|{dir}/*_pharmcat.pair.tsv",
    "{dir}/*_pharmcat.json",
    "{dir}/*_pharmcat.html",
];

/// `file` for a reader who knows the sample as `alias` only. A real file name
/// can hold any name the sample had, at any place. So this gives the
/// pipeline's own pattern for the file, never a part of the name itself:
/// `{s}` is the alias, and a `*` stays a `*`. A file of no such pattern is
/// named by its folder, when that is one of the pipeline's.
fn public_name(file: &str, names: &[&str], alias: &str) -> String {
    let mut patterns: Vec<String> = PARTS
        .iter()
        .flat_map(|p| p.1)
        .chain(&TWO_HITS)
        .map(|p| p.1)
        .chain(REPORTS)
        .flat_map(|p| p.split('|'))
        .filter(|p| !p.contains("{stem}"))
        .flat_map(|p| {
            let folders = if p.contains("{dir}") {
                &FOLDERS[..]
            } else {
                &[""]
            };
            folders.iter().map(move |d| p.replace("{dir}", d))
        })
        .collect();
    // The pattern that says most about the file first.
    patterns.sort_by_key(|p| (p.contains('*'), !p.contains("{s}")));
    let known = patterns.iter().find(|p| {
        names
            .iter()
            .filter(|n| !n.is_empty())
            .any(|n| fnmatch(file, p.replace("{s}", &escape(n))))
    });
    if let Some(p) = known {
        return p.replace("{s}", alias);
    }
    match file.split_once('/') {
        Some((dir, _)) if patterns.iter().any(|p| p.split('/').next() == Some(dir)) => {
            format!("a file of an earlier run in {dir}/")
        }
        _ => "a file of an earlier run".to_owned(),
    }
}

/// What a step did, without the free text a run can add to it.
pub(super) fn public_result(result: &str) -> String {
    let exit = result
        .strip_prefix("failed (exit ")
        .and_then(|r| r.strip_suffix(')'))
        .is_some_and(|n| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()));
    if exit {
        return result.to_owned();
    }
    ["failed", "skipped", "planned", "not finished", "not run"]
        .into_iter()
        .find(|w| result.starts_with(w))
        .unwrap_or("not ok")
        .to_owned()
}

/// The files named in the `evidence_notes` of every row under `v`, taken out.
fn hide_noted_files(v: &mut Value) {
    match v {
        Value::Array(items) => items.iter_mut().for_each(hide_noted_files),
        Value::Object(fields) => {
            for (key, v) in fields {
                match v {
                    Value::Array(notes) if key == "evidence_notes" => {
                        for note in notes {
                            if let Value::Str(s) = note {
                                *s = super::phase::public_note(s);
                            }
                        }
                    }
                    v => hide_noted_files(v),
                }
            }
        }
        _ => {}
    }
}

/// Rewrites the older files of a summary, the note that names them and the
/// files a row's evidence notes name, for a reader who knows the sample as
/// `alias` only. `names` are the names the
/// sample is known to have; an earlier one is in no field of the summary.
pub fn hide_names(summary: &mut Value, names: &[&str], alias: &str) {
    let Value::Object(root) = summary else { return };
    let Some(Value::Object(sections)) = root.get_mut("sections") else {
        return;
    };
    for section in sections.values_mut() {
        let Value::Object(section) = section else {
            continue;
        };
        if let Some(data) = section.get_mut("data") {
            hide_noted_files(data);
        }
        let Some(files) = section
            .get("older_files")
            .filter(|v| pycompat::value::truthy(v))
        else {
            continue;
        };
        let field = |f: &Value, key: &str| match f {
            Value::Object(f) => match f.get(key) {
                Some(Value::Str(s)) => s.clone(),
                _ => String::new(),
            },
            _ => String::new(),
        };
        let only = |s: String, ok: fn(char) -> bool| {
            let known = !s.is_empty() && s.chars().all(ok);
            if known { s } else { "not known".to_owned() }
        };
        let files = match files {
            Value::Array(files) => files.as_slice(),
            other => std::slice::from_ref(other),
        };
        let files: Vec<OlderFile> = files
            .iter()
            .map(|f| OlderFile {
                file: public_name(&field(f, "file"), names, alias),
                date: only(field(f, "date"), |c| {
                    c.is_ascii_digit() || matches!(c, '-' | ':' | ' ' | 'U' | 'T' | 'C')
                }),
                step: only(field(f, "step"), |c| {
                    c.is_ascii_digit() || matches!(c, 'a' | 'b')
                }),
                result: public_result(&field(f, "result")),
            })
            .collect();
        section.insert(
            "note".into(),
            Value::Str(format!("{LEAD}: {}", words(&files))),
        );
        section.insert(
            "older_files".into(),
            Value::Array(files.iter().map(OlderFile::to_json).collect()),
        );
    }
}

/// The PharmCAT report of an earlier run. Its name and folder vary, so it is
/// the file the PharmCAT section was read from.
fn old_report(sections: &[Section], run: &RunStatus) -> Option<OlderFile> {
    let pharmcat = sections
        .iter()
        .find(|s| s.spec.key == "pharmcat" && s.state == State::Stale)?;
    Some(OlderFile {
        file: pharmcat.source.clone()?,
        date: pharmcat.file_date.clone().unwrap_or_default(),
        step: pharmcat.spec.step.to_owned(),
        result: result_words(run.steps.get(pharmcat.spec.step).map(String::as_str)),
    })
}

/// Step 27's table is made from PharmCAT's report, and so is the comparison
/// that pypgx's section counts.
fn shows_report(section: &Section) -> bool {
    match &section.data {
        Some(Data::Pypgx(data)) => data.comparison.is_some(),
        _ => section.spec.key == "cpic",
    }
}

/// True when the `expansions` section actually consulted the CPIC/PharmCAT
/// UGT1A1 call (as opposed to an early `not_sized` or out-of-range TA return).
fn expansions_used_cpic(section: &Section) -> bool {
    let Some(Data::Json(Value::Object(data))) = &section.data else {
        return false;
    };
    let Some(Value::Array(readings)) = data.get("readings") else {
        return false;
    };
    readings.iter().any(|r| {
        let Value::Object(m) = r else {
            return false;
        };
        if !matches!(m.get("locus"), Some(Value::Str(l)) if l == "UGT1A1") {
            return false;
        }
        if !matches!(m.get("status"), Some(Value::Str(st)) if st == "read") {
            return false;
        }
        let has_pharmcat =
            matches!(m.get("pharmcat"), Some(Value::Str(pc)) if !pc.is_empty() && pc != ".");
        let compared = matches!(m.get("agreement"), Some(Value::Str(ag)) if ag != "not_compared");
        let consulted_reading = matches!(
            m.get("reading"),
            Some(Value::Str(txt))
                if txt.contains("Not compared with PharmCAT")
                    || txt.contains("PharmCAT (step 7) called")
        );
        has_pharmcat || compared || consulted_reading
    })
}

/// Attaches the actually selected older PharmCAT report from group b onto
/// `expansions` when `expansions` actually consulted `cpic`, so alternate
/// report filenames are tracked and unused older files (including absent or
/// unsized UGT1A1 readings) are never misattributed.
pub fn mark_selected_report(
    c_sections: &mut [Section],
    b_sections: &[Section],
    run: Option<&RunStatus>,
) {
    let Some(run) = run else { return };
    let cpic_ok = b_sections
        .iter()
        .any(|s| s.spec.key == "cpic" && s.state == State::Ok);
    if !cpic_ok {
        return;
    }
    let Some(report) = old_report(b_sections, run) else {
        return;
    };
    for section in c_sections
        .iter_mut()
        .filter(|s| s.spec.key == "expansions" && s.state == State::Ok && expansions_used_cpic(s))
    {
        if !section.older_files.iter().any(|f| f.file == report.file) {
            section.older_files.push(report.clone());
            section.note = Some(format!("{LEAD}: {}", words(&section.older_files)));
        }
    }
}

fn result_words(result: Option<&str>) -> String {
    result
        .filter(|r| !r.is_empty())
        .unwrap_or("not run")
        .to_owned()
}

fn older_files(
    section: &Section,
    input: &Input,
    index: &FolderIndex,
    run: &RunStatus,
) -> Vec<OlderFile> {
    // Only an exome's mean depth uses the lengths of the capture targets.
    let unused = matches!(&section.data, Some(Data::Coverage(c)) if !c.on_target);
    let (Some(started), Some(source), false) =
        (run.started_epoch, section.source.as_deref(), unused)
    else {
        return Vec::new();
    };
    let sample = pycompat::mtime::escape(&input.sample);
    let dir = pycompat::mtime::escape(source.rsplit_once('/').map_or("", |(d, _)| d));
    let stem = pycompat::mtime::escape(source.rsplit_once('.').map_or(source, |(p, _)| p));
    let mut out: Vec<OlderFile> = Vec::new();
    for (step, part) in parts(section.spec.key) {
        let step = if *step == OWN {
            section.spec.step
        } else {
            step
        };
        let result = run.steps.get(step).map(String::as_str);
        if result == Some("ok") || !run.records(step) {
            continue;
        }
        if *part == COMPARISON && super::group_b::step27_made_no_comparison(input, index) {
            continue;
        }
        let names: Vec<String> = part
            .split('|')
            .map(|p| {
                p.replace("{stem}", &stem)
                    .replace("{dir}", &dir)
                    .replace("{s}", &sample)
            })
            .collect();
        let found = match names.as_slice() {
            [one] => index.all(one),
            _ => index.first(&names).into_iter().collect(),
        };
        for rel in found {
            if *part != PARAPHASE && rel.ends_with("_paraphase_copy_number.tsv") {
                continue;
            }
            let path = crate::join(&input.sample_dir, rel);
            let Ok(at) = pycompat::mtime::mtime(std::path::Path::new(&path)) else {
                continue;
            };
            if is_stale(at, started) && !out.iter().any(|f| f.file == *rel) {
                out.push(OlderFile {
                    file: rel.to_owned(),
                    date: utc_minute(at).unwrap_or_default(),
                    step: step.to_owned(),
                    result: result_words(result),
                });
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::super::model::RUN_ALL_STEPS;
    use super::super::{Group, model::Spec, post, sections::Coverage};
    use super::*;
    use crate::testutil::Dir;

    const START: u64 = 1_700_000_000;
    const OLD: u64 = START - 3600;
    const NEW: u64 = START + 3600;

    fn put(d: &Dir, name: &str, text: &str, at: u64) {
        d.put(&format!("S/{name}"), text);
        set_time(d, name, at);
    }

    fn set_time(d: &Dir, name: &str, at: u64) {
        std::fs::File::options()
            .write(true)
            .open(d.path(&format!("S/{name}")))
            .unwrap()
            .set_modified(std::time::UNIX_EPOCH + std::time::Duration::from_secs(at))
            .unwrap();
    }

    fn input(d: &Dir) -> Input {
        Input {
            sample: "S".into(),
            sample_dir: d.path("S"),
            declared_sex: None,
            assets: format!("{}/../../../assets", env!("CARGO_MANIFEST_DIR")),
            group: Group::All,
            tables: format!("{}/../../../bin", env!("CARGO_MANIFEST_DIR")),
        }
    }

    fn status(d: &Dir, steps: &str) {
        d.put(
            "S/logs/run_status.tsv",
            format!("meta\tstarted_epoch\t{START}\nmeta\tstarted_utc\tT\n{steps}"),
        );
    }

    /// The state and note of `key` in the summary of the folder.
    fn read(d: &Dir, key: &str) -> (String, String) {
        let all = post::collect(&input(d)).unwrap();
        let get = |v: &Value, k: &str| match v {
            Value::Object(m) => m.get(k).cloned().unwrap(),
            _ => panic!("{k}: no object"),
        };
        let section = get(&get(&all, "sections"), key);
        let text = |k: &str| match get(&section, k) {
            Value::Str(s) => s,
            _ => String::new(),
        };
        (text("state"), text("note"))
    }

    fn depth(d: &Dir, capture: u64, main: u64, targets: u64) {
        let table = format!(
            "chrom\tlength\tbases\tmean\tmin\tmax\n\
             total\t1000000\t3000000\t3.00\t0\t90\n\
             total_region\t{capture}\t900000\t90.00\t0\t90\n"
        );
        put(d, "coverage/S.mosdepth.summary.txt", &table, main);
        put(
            d,
            "coverage/S.regions.bed.gz",
            "chr1\t0\t20000\t45.00\n",
            targets,
        );
    }

    #[test]
    fn a_section_with_a_value_of_an_old_file_stays_ok_and_names_it() {
        let d = Dir::new("parts-coverage");
        status(&d, "step\t16b\tskipped (no BAM, old result kept)\n");
        depth(&d, 10_000, NEW, OLD);
        let (state, note) = read(&d, "coverage");
        assert_eq!(state, "ok");
        assert!(
            note.starts_with("In part from an earlier run: coverage/S.regions.bed.gz (")
                && note.ends_with("), step 16b was skipped (no BAM, old result kept)"),
            "{note}"
        );
        // Both files are new, or the step was ok in that run.
        depth(&d, 10_000, NEW, NEW);
        assert_eq!(read(&d, "coverage"), ("ok".into(), String::new()));
        depth(&d, 10_000, NEW, OLD);
        status(&d, "step\t16b\tok\n");
        assert_eq!(read(&d, "coverage"), ("ok".into(), String::new()));
        // A whole genome's mean uses no target length.
        status(&d, "");
        depth(&d, 1_000_000, NEW, OLD);
        assert_eq!(read(&d, "coverage"), ("ok".into(), String::new()));
    }

    /// Every file of [`PARTS`] is named on its section when it is old, and none
    /// is when it is new. A file of another section's step does not.
    #[test]
    fn each_file_a_section_reads_is_judged() {
        let specs: Vec<Spec> = super::super::model::GROUP_A
            .iter()
            .chain(&super::super::group_b::GROUP_B)
            .chain(&super::super::group_c::GROUP_C)
            .copied()
            .collect();
        for (key, _) in PARTS {
            let spec = specs.iter().find(|s| s.key == key).unwrap();
            assert!(RUN_ALL_STEPS.contains(&spec.step), "{key}");
            for name in parts(key).flat_map(|(_, p)| p.split('|')) {
                let name = name
                    .replace("{dir}", "main")
                    .replace("{s}", "S")
                    .replace("{stem}", "main/S")
                    .replace('*', "x");
                for (at, want) in [(OLD, 1), (NEW, 0)] {
                    let d = Dir::new("parts-each");
                    put(&d, &name, "x\n", at);
                    if parts(key).all(|p| p.1 != PARAPHASE) {
                        put(&d, "paralogs/S_paraphase_copy_number.tsv", "x\n", OLD);
                    }
                    status(&d, "");
                    let input = input(&d);
                    let folder = Folder::open(&input).unwrap();
                    let data = if key == "coverage" {
                        Data::Coverage(Coverage {
                            mean_depth: None,
                            on_target: true,
                        })
                    } else {
                        Data::Json(Value::Null)
                    };
                    let mut section = [Section::new(
                        *spec,
                        Ok(Some(("main/S.tsv".into(), NEW as f64, data))),
                        folder.run.as_ref(),
                    )];
                    mark(&mut section, &input, &folder);
                    assert_eq!(section[0].state, State::Ok, "{key} {name}");
                    assert_eq!(section[0].older_files.len(), want, "{key} {name}");
                    assert_eq!(section[0].note.is_some(), want == 1, "{key} {name}");
                }
            }
        }
    }

    /// The result of the step that writes a file counts, not the section's.
    #[test]
    fn a_file_of_another_step_is_judged_by_that_step() {
        let sv = "annotsv/S_sv_class4_5_checked.tsv";
        for (steps, want) in [
            (
                "step\t06\tok\nstep\t05\tfailed (exit 1)\n",
                Some("failed (exit 1)"),
            ),
            ("step\t06\tok\n", Some("not run")),
            ("step\t06\tfailed\nstep\t05\tok\n", None),
        ] {
            let d = Dir::new("older-other-step");
            put(&d, sv, "x\n", OLD);
            status(&d, steps);
            let input = input(&d);
            let folder = Folder::open(&input).unwrap();
            let spec = super::super::group_b::GROUP_B
                .iter()
                .find(|s| s.key == "carrier")
                .unwrap();
            let read = Ok(Some((
                "main/S.tsv".into(),
                NEW as f64,
                Data::Json(Value::Null),
            )));
            let mut section = [Section::new(*spec, read, folder.run.as_ref())];
            mark(&mut section, &input, &folder);
            let got = section[0].older_files.first();
            assert_eq!(got.map(|f| f.result.as_str()), want, "{steps}");
            assert!(got.is_none_or(|f| f.step == "05" && f.file == sv));
        }
    }

    /// A new pypgx call beside an old depth check: the call stays, and the
    /// check does not make it a probable result.
    #[test]
    fn an_old_depth_check_does_not_support_a_new_cyp2d6_call() {
        let probable = |depth: u64| {
            let d = Dir::new("older-cyp2d6");
            status(&d, "step\t32\tfailed\n");
            put(
                &d,
                "pypgx/S_pypgx_summary.tsv",
                "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_variants\tMin_GQ\tWeakest_variant\tDefining_filter\tQuality\n\
                 CYP2D6\t*2/*4\tIntermediate Metabolizer\tNormal\tBAM\tcalled\t1/1 in the VCF\t50\tx\tPASS\tok (defining ALT copies, phase and sites verified)\n",
                NEW,
            );
            put(&d, "pypgx/S_cyp2d6_depth_check.tsv", "status\tok\n", depth);
            let all = post::collect(&input(&d)).unwrap();
            let get = |v: &Value, k: &str| match v {
                Value::Object(m) => m.get(k).cloned().unwrap_or(Value::Null),
                _ => Value::Null,
            };
            let block = get(&all, "cyp2d6");
            assert_eq!(read(&d, "pypgx").0, "ok");
            assert_eq!(
                get(&get(&block, "calls"), "pypgx"),
                Value::Str("*2/*4".into())
            );
            get(&block, "probable") != Value::Null
        };
        assert!(probable(NEW), "control");
        assert!(!probable(OLD));
    }

    /// Step 27 made again on the report of an earlier step 07: its table and
    /// pypgx's comparison name the report that was read, wherever it is. A
    /// report that step 07 took from the cache is no older file.
    #[test]
    fn a_table_made_again_from_an_old_pharmcat_report_names_it() {
        for report in [
            "pharmcat/S.report.json",
            "pharmcat/x_pharmcat.json",
            "vcf/S.report.json",
        ] {
            for (result, comparison, want) in [
                ("failed (exit 1)", true, ["cpic", "pypgx"].as_slice()),
                ("failed (exit 1)", false, &["cpic"]),
                ("ok", true, &[]),
            ] {
                let d = Dir::new("older-pharmcat");
                status(&d, &format!("step\t07\t{result}\nstep\t27\tskipped\n"));
                let rep_body = r#"{"pharmcatVersion":"3.4.0","genes":{"CYP2C19":{"geneSymbol":"CYP2C19","callSource":"MATCHER","sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}}}"#;
                let phen_body = "Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*2/*2\tPoor Metabolizer\tnon-normal\n";
                let rec_body = "Synthetic\n";
                put(&d, report, rep_body, OLD);
                put(&d, "cpic/S_phenotypes.tsv", phen_body, NEW);
                put(&d, "cpic/S_cpic_recommendations.txt", rec_body, NEW);
                put(
                    &d,
                    "pypgx/S_pypgx_summary.tsv",
                    "Gene\tDiplotype\tPhenotype\tStatus\nCYP2D6\t*1/*4\tIntermediate Metabolizer\tcalled\n",
                    NEW,
                );
                let comp_body = "Gene\tMatch\nCYP2C19\tYes\n";
                if comparison {
                    put(&d, "pypgx/S_pharmcat_comparison.tsv", comp_body, NEW);
                }
                let proof = og_pgx::origin::format_cpic_proof(
                    rep_body.as_bytes(),
                    phen_body.as_bytes(),
                    rec_body.as_bytes(),
                    comparison.then_some(comp_body.as_bytes()),
                    false,
                );
                put(&d, "cpic/S_cpic.proof", &proof, NEW);
                for key in ["cpic", "pypgx"] {
                    let (state, note) = read(&d, key);
                    assert_eq!(state, "ok", "{key} {report}");
                    if want.contains(&key) {
                        assert!(
                            note.starts_with(&format!("{LEAD}: {report} ("))
                                && note.ends_with("), step 07 was failed (exit 1)"),
                            "{key}: {note}"
                        );
                    } else {
                        assert_eq!(note, "", "{key} {report} {result}");
                    }
                }
            }
        }
    }

    /// An old comparison is named only when step 27's table was made with it.
    /// One that an earlier run left is read by no section.
    #[test]
    fn a_comparison_that_step_27_did_not_make_is_not_named() {
        const COMP: &str = "pypgx/S_pharmcat_comparison.tsv";
        let mut wrong = Vec::new();
        for (made, comparison_at, named) in
            [(false, OLD, false), (true, OLD, true), (true, NEW, false)]
        {
            let d = Dir::new("older-left-comparison");
            status(&d, "step\t07\tok\nstep\t27\tskipped\n");
            let rep_body = r#"{"pharmcatVersion":"3.4.0","genes":{"CYP2C19":{"geneSymbol":"CYP2C19","callSource":"MATCHER","sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}}}"#;
            let phen_body =
                "Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*1/*1\tNormal Metabolizer\tnormal\n";
            let comp_body = "Gene\tMatch\nCYP2C19\tYes\n";
            put(&d, "pharmcat/S.report.json", rep_body, NEW);
            put(&d, "cpic/S_phenotypes.tsv", phen_body, NEW);
            put(&d, "cpic/S_cpic_recommendations.txt", "Synthetic\n", NEW);
            put(&d, COMP, comp_body, comparison_at);
            let proof = og_pgx::origin::format_cpic_proof(
                rep_body.as_bytes(),
                phen_body.as_bytes(),
                b"Synthetic\n",
                made.then_some(comp_body.as_bytes()),
                false,
            );
            put(&d, "cpic/S_cpic.proof", &proof, NEW);
            let (state, note) = read(&d, "cpic");
            assert_eq!(state, "ok", "{made} {comparison_at}: {note}");
            if note.contains(COMP) != named {
                wrong.push(format!("made {made}, at {comparison_at}: {note:?}"));
            }
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    }

    /// Step 32 alone runs again after step 27, with the same call or another
    /// one: the comparison is gone, the disagreement is not, and no diplotype
    /// is given as the current one.
    #[test]
    fn a_disagreement_stays_when_step_32_alone_runs_again() {
        use crate::pgx_disagreement::{EARLIER, disagreements};
        let warning = "PharmCAT and pypgx (step 32) disagree on CYP2C19: PharmCAT called *1/*1 (Normal Metabolizer), pypgx called *1/*2 (Intermediate Metabolizer).";
        for (pypgx, at, current) in [
            ("*1/*2\tIntermediate Metabolizer", NEW, true),
            ("*1/*2\tIntermediate Metabolizer", NEW + 60, false),
            ("*1/*3\tIntermediate Metabolizer", NEW + 60, false),
        ] {
            let d = Dir::new("pypgx-again");
            status(&d, "step\t27\tok\nstep\t32\tok\n");
            let rep_body = r#"{"pharmcatVersion":"3.4.0","genes":{"CYP2C19":{"geneSymbol":"CYP2C19","callSource":"MATCHER","sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}}}"#;
            let phen_body =
                "Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*1/*1\tNormal Metabolizer\tnormal\n";
            let rec_body = format!("  WARNING: {warning}\n");
            let comp_body =
                "Gene\tPharmCAT_diplotype\tpypgx_diplotype\tMatch\nCYP2C19\t*1/*1\t*1/*2\tNo\n";
            put(&d, "pharmcat/S.report.json", rep_body, NEW);
            put(&d, "cpic/S_phenotypes.tsv", phen_body, NEW);
            put(&d, "cpic/S_cpic_recommendations.txt", &rec_body, NEW);
            put(&d, "pypgx/S_pharmcat_comparison.tsv", comp_body, NEW);
            let proof = og_pgx::origin::format_cpic_proof(
                rep_body.as_bytes(),
                phen_body.as_bytes(),
                rec_body.as_bytes(),
                Some(comp_body.as_bytes()),
                false,
            );
            put(&d, "cpic/S_cpic.proof", &proof, NEW);
            put(
                &d,
                "pypgx/S_pypgx_summary.tsv",
                &format!("Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t{pypgx}\tcalled\n"),
                at,
            );
            let found = disagreements(&post::collect(&input(&d)).unwrap());
            assert_eq!(found.len(), 1, "{pypgx} {at}: {found:?}");
            let one = &found[0];
            assert_eq!((one.gene.as_str(), one.both_normal), ("CYP2C19", false));
            assert_eq!(one.pypgx.as_deref(), current.then_some("*1/*2"));
            let said = one.warning.as_deref().unwrap();
            assert_eq!(said.starts_with(EARLIER), !current, "{said}");
            assert!(said.ends_with(warning), "{said}");
        }
    }

    /// Step 27 made again beside the pypgx call of an earlier step 32: the
    /// disagreements it warns about rest on that call, and the section says so.
    #[test]
    fn a_table_checked_against_an_old_pypgx_call_names_it() {
        for (at, state, want) in [
            (
                OLD,
                "stale",
                "In part from an earlier run: pypgx/S_pypgx_summary.tsv (",
            ),
            (NEW, "ok", ""),
        ] {
            let d = Dir::new("older-pypgx");
            status(&d, "step\t32\tfailed (exit 1)\nstep\t27\tok\n");
            let rep_body = r#"{"pharmcatVersion":"3.4.0","genes":{"CYP2C19":{"geneSymbol":"CYP2C19","callSource":"MATCHER","sourceDiplotypes":[{"label":"*1/*1","phenotypes":["Normal Metabolizer"]}]}}}"#;
            let phen_body =
                "Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*1/*1\tNormal Metabolizer\tnormal\n";
            let rec_body = "Synthetic\n";
            put(&d, "pharmcat/S.report.json", rep_body, NEW);
            put(&d, "cpic/S_phenotypes.tsv", phen_body, NEW);
            put(&d, "cpic/S_cpic_recommendations.txt", rec_body, NEW);
            let proof = og_pgx::origin::format_cpic_proof(
                rep_body.as_bytes(),
                phen_body.as_bytes(),
                rec_body.as_bytes(),
                None,
                false,
            );
            put(&d, "cpic/S_cpic.proof", &proof, NEW);
            put(
                &d,
                "pypgx/S_pypgx_summary.tsv",
                "Gene\tDiplotype\tPhenotype\tStatus\nCYP2C19\t*1/*2\tIntermediate Metabolizer\tcalled\n",
                at,
            );
            assert_eq!(read(&d, "pypgx").0, state);
            let (cpic, note) = read(&d, "cpic");
            assert_eq!(cpic, "ok");
            assert_eq!(note.is_empty(), want.is_empty(), "{note}");
            assert!(note.starts_with(want), "{note}");
        }
    }

    /// The HTML report beside the PharmCAT report that was read, whatever its
    /// name: another HTML file of an earlier run is no part of the section.
    #[test]
    fn the_html_report_beside_the_report_that_was_read_is_named() {
        const HTML: [&str; 2] = ["pharmcat/S.report.html", "pharmcat/x_pharmcat.html"];
        for (json, old) in [
            ("pharmcat/S.report.json", HTML[0]),
            ("pharmcat/x_pharmcat.json", HTML[1]),
            ("pharmcat/x_pharmcat.json", HTML[0]),
            ("pharmcat/S.report.json", HTML[1]),
        ] {
            let d = Dir::new("older-pharmcat-html");
            status(&d, "step\t07\tfailed (exit 1)\n");
            put(&d, json, r#"{"pharmcatVersion":"3.4.0"}"#, NEW);
            for html in HTML {
                put(&d, html, "", if html == old { OLD } else { NEW });
            }
            let (state, note) = read(&d, "pharmcat");
            assert_eq!(state, "ok", "{json}");
            let beside = json.replace(".json", ".html");
            assert_eq!(
                note.contains(&beside),
                beside == old,
                "{json} {old}: {note}"
            );
            assert_eq!(note.is_empty(), beside != old, "{json} {old}: {note}");
        }
    }

    /// Every file a section can name gets its pattern, never the real name.
    #[test]
    fn a_public_name_is_the_pattern_of_the_file() {
        let shown = |file: &str| public_name(file, &["S1", "Now"], "me");
        for (file, want) in [
            (
                "clinvar/S1_clinvar_cdna_check.tsv",
                "clinvar/me_clinvar_cdna_check.tsv",
            ),
            (
                "cpic/Now_cpic_recommendations.txt",
                "cpic/me_cpic_recommendations.txt",
            ),
            (
                "paralogs/S1_smn_copy_number.tsv",
                "paralogs/me_smn_copy_number.tsv",
            ),
            (
                "paralogs/S1_Given_copy_number.tsv",
                "paralogs/me_*_copy_number.tsv",
            ),
            ("indexcov/Given-indexcov.ped", "indexcov/*-indexcov.ped"),
            ("cpsr/Given.cpsr.grch38.html", "cpsr/*.cpsr.*.html"),
            ("vcf/Given.report.json", "vcf/*.report.json"),
            ("pharmcat/Given_pharmcat.html", "pharmcat/*_pharmcat.html"),
            (
                "manta/results/variants/diploidSV.vcf.gz",
                "manta/results/variants/diploidSV.vcf.gz",
            ),
            (
                "clinvar/x_Given_clinvar_hits.tsv",
                "a file of an earlier run in clinvar/",
            ),
            (
                "clinvar/Given/S1_clinvar_hits.tsv",
                "a file of an earlier run in clinvar/",
            ),
            ("Given/S1_clinvar_hits.tsv", "a file of an earlier run"),
            (
                "clinvar/S1Given_clinvar_hits.tsv",
                "a file of an earlier run in clinvar/",
            ),
            ("Given", "a file of an earlier run"),
        ] {
            assert_eq!(shown(file), want, "{file}");
        }
        // Control: the folder of every section's main file is known.
        for (key, parts) in PARTS {
            if parts.iter().any(|p| p.1.contains("{dir}")) {
                let known = shown(&format!("{}/Given", folder_of(key)));
                assert!(known.ends_with('/'), "{key}: {known}");
            }
        }
        for (said, want) in [
            ("failed (exit 137)", "failed (exit 137)"),
            ("failed (Given)", "failed"),
            ("skipped: no Given.bam", "skipped"),
            ("Given", "not ok"),
        ] {
            assert_eq!(public_result(said), want);
        }
    }

    /// The folder a section with a `{dir}` file is read from.
    fn folder_of(key: &str) -> &'static str {
        match key {
            "coverage" | "callability" => "mosdepth",
            "paralogs" => "paralogs",
            "lpa" => "lpa",
            "exomiser" => "exomiser",
            "mei" => "mei",
            "slivar" => "slivar",
            "cpic" => "cpic",
            "pypgx" => "pypgx",
            other => panic!("the folder of {other} is not in FOLDERS"),
        }
    }

    #[test]
    fn the_files_of_one_step_share_its_words() {
        let file = |file: &str, date: &str, step: &str, result: &str| OlderFile {
            file: file.into(),
            date: date.into(),
            step: step.into(),
            result: result.into(),
        };
        assert_eq!(
            words(&[
                file("a", "2023-11-14 21:15 UTC", "35", "failed"),
                file("b", "2023-11-13 08:00 UTC", "05", "not run"),
                file("c", "2023-11-14 21:13 UTC", "35", "failed"),
            ]),
            "a, c (2023-11-14 21:13 UTC to 2023-11-14 21:15 UTC), step 35 was failed; b (2023-11-13 08:00 UTC), step 05 was not run"
        );
    }

    /// What the guard below lets through, with the reason: a section and a
    /// file that it reads and does not name, a file alone that no section
    /// names, or a name that readers look for and the folder lacks.
    const EXCUSED: &[(&str, &str)] = &[
        (
            "callability *",
            "each gene says that its caller's result is from an earlier run",
        ),
        (
            "hla pgx_consensus/S_pgx_consensus.tsv",
            "run_status.tsv has no step 36",
        ),
        (
            "read_count qc/S_read_count.tsv",
            "run_status.tsv has no step 02",
        ),
        ("* vcf/S.vcf.gz", "run_status.tsv has no step 03"),
        ("vcf/S.g.vcf.gz", "the calls of the same step"),
        ("sv_sniffles/S_sv.vcf.gz", "run_status.tsv has no step 04c"),
        (
            "vcf_*/S.run",
            "the record of a caller, which gives no value",
        ),
        ("*.tbi", "the index of a file that is judged itself"), // index-gate: not-an-open
        (
            "expansions cpic/S_cpic_recommendations.txt",
            "an old one makes the CPIC section unreadable, and the comparison goes",
        ),
        (
            "expansions expansion_hunter/S_eh_stranger.vcf",
            "left out when it is older than the main file, which the section says",
        ),
        (
            "annotsv/S_sv_annotated.tsv",
            "read only without a status file: then the section names an old input, \
             and a table older than a new input reads as unverified",
        ),
        (
            "mito mito/S_chrM_annotated.tsv",
            "left out when it is older than the calls, which the section says",
        ),
        (
            "mito mito/S_haplocheck.txt",
            "left out when it is older than the calls, which the section says",
        ),
        (
            "expansion_hunter/S_eh.vcf",
            "read only without Stranger's copy, and the main file then",
        ),
    ];

    fn like(pattern: &str, name: &str) -> bool {
        pycompat::mtime::fnmatch(name, pattern)
    }

    /// Every file under `dir`, relative to it.
    fn tree(dir: &std::path::Path) -> Vec<String> {
        let (mut out, mut todo) = (Vec::new(), vec![dir.to_path_buf()]);
        while let Some(d) = todo.pop() {
            for e in std::fs::read_dir(d).unwrap() {
                let p = e.unwrap().path();
                if p.is_dir() {
                    todo.push(p);
                } else {
                    let rel = p.strip_prefix(dir).unwrap();
                    out.push(rel.to_str().unwrap().to_owned());
                }
            }
        }
        out.sort();
        out
    }

    /// The sections of the folder with one file old, or without it: the state,
    /// the data, the main file and the older files of each.
    type Read = std::collections::BTreeMap<String, (String, Value, String, Vec<String>)>;

    fn sections(d: &Dir, asked: Option<&mut std::collections::BTreeSet<String>>) -> Read {
        let input = input(d);
        let folder = Folder::open(&input).unwrap();
        let log = folder.index.asked.clone();
        let Value::Object(all) = post::collect_folder(&input, folder).unwrap() else {
            panic!("no object")
        };
        if let Some(asked) = asked {
            asked.extend(log.lock().unwrap().iter().cloned());
        }
        let Some(Value::Object(sections)) = all.get("sections") else {
            panic!("no sections")
        };
        let text = |v: Option<&Value>| match v {
            Some(Value::Str(s)) => s.clone(),
            _ => String::new(),
        };
        sections
            .iter()
            .map(|(key, v)| {
                let Value::Object(v) = v else { panic!("{key}") };
                let older = match v.get("older_files") {
                    Some(Value::Array(files)) => files
                        .iter()
                        .map(|f| match f {
                            Value::Object(f) => text(f.get("file")),
                            _ => panic!("{key}"),
                        })
                        .collect(),
                    _ => Vec::new(),
                };
                let data = v.get("data").cloned().unwrap_or(Value::Null);
                let read = (text(v.get("state")), data, text(v.get("source")), older);
                (key.clone(), read)
            })
            .collect()
    }

    /// A full sample folder: the parity cases' folder, with the files of the
    /// structural callers that it lacks. All are new.
    fn full_folder(name: &str) -> (Dir, Vec<String>) {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../tests/parity");
        let made = Dir::new(name);
        let index = ".tbi"; // index-gate: not-an-open
        for x in ["", index] {
            let vep = format!("cb_vep.vcf.gz{x}");
            let from = root.join("inputs/summary-collect").join(&vep);
            std::fs::copy(from, made.0.join(&vep)).unwrap();
        }
        let done = std::process::Command::new("bash")
            .arg(root.join("gen/summary-collect-full.sh"))
            .current_dir(&made.0)
            .output()
            .unwrap();
        assert!(done.status.success(), "{done:?}");
        let d = Dir::new(&format!("{name}-s"));
        let from = made.0.join("all");
        for f in tree(&from) {
            d.put(&format!("S/{f}"), std::fs::read(from.join(&f)).unwrap());
        }
        let calls = std::fs::read(from.join("manta/results/variants/diploidSV.vcf.gz")).unwrap();
        let mut plain = Vec::new();
        std::io::Read::read_to_end(&mut flate2::read::MultiGzDecoder::new(&*calls), &mut plain)
            .unwrap();
        for (_, f) in TWO_HITS {
            let f = f.rsplit('|').next().unwrap().replace("{s}", "S");
            if d.0.join("S").join(&f).exists() {
                continue;
            }
            if f.ends_with(".vcf.gz") {
                d.put(&format!("S/{f}"), &calls);
            } else if f.ends_with(".vcf") {
                d.put(&format!("S/{f}"), &plain);
            }
        }
        let same_codon = format!(
            "{}\n{}\nS\tGENEX\tENST00000000001\t141\tCGT\tArg\tchr1:1001 C>T + chr1:1003 T>A\t0/1 + 0/1\t. + .\tunphased\t10/0/0/10\t.\tTGA\tstop\tstop_gained\t.\t0.0001\trare\t.\tconditional\tApplying only these two substitutions to the reference codon gives TGA (stop) from CGT (Arg).\n",
            og_vcf::codon::LIMIT_COMMENT,
            og_vcf::codon::COLUMNS.join("\t"),
        );
        d.put("S/slivar/S_same_codon.tsv", same_codon);
        status(&d, "");
        let mut files = tree(&d.0.join("S"));
        files.retain(|f| !f.starts_with("logs/") && f != "run_manifest.tsv");
        for f in &files {
            set_time(&d, f, NEW);
        }
        (d, files)
    }

    /// No section reads a file of an earlier run and keeps quiet about it. The
    /// test makes one file at a time old and then takes it away: a section
    /// that is another one without the file has to name it. The names that the
    /// readers look for show a file that this folder lacks.
    #[test]
    fn no_section_reads_an_old_file_in_silence() {
        let excused = |name: &str| EXCUSED.iter().any(|(p, _)| like(p, name));
        // One worker of four, on a folder of its own.
        let work = |n: usize| {
            let (d, files) = full_folder(&format!("older-all-{n}"));
            let mut asked = std::collections::BTreeSet::new();
            let now = sections(&d, Some(&mut asked));
            let mut quiet = Vec::new();
            for f in files.iter().skip(n).step_by(4) {
                let path = d.0.join("S").join(f);
                set_time(&d, f, OLD);
                let old = sections(&d, None);
                let away = d.0.join("away");
                std::fs::rename(&path, &away).unwrap();
                let gone = sections(&d, None);
                std::fs::rename(&away, &path).unwrap();
                set_time(&d, f, NEW);
                // Left out when it is old: the same as without it.
                let mut seen = excused(f);
                for (key, (state, data, _, older)) in &old {
                    let id = format!("{key} {f}");
                    let said = *state != now[key].0 || older.contains(f) || excused(&id);
                    let same = gone.get(key).is_some_and(|g| g.1 == *data);
                    seen |= said || same && now[key].1 != *data;
                    if !(said || same || excused(f)) {
                        quiet.push(id);
                    }
                }
                if !seen {
                    quiet.push(format!("no section {f}"));
                }
            }
            // A name of the tables above has its own test.
            let root = format!("{}/", d.path("S"));
            let judged: Vec<String> = PARTS
                .iter()
                .flat_map(|(key, _)| parts(key))
                .flat_map(|(_, p)| p.split('|'))
                .map(|p| p.replace("{s}", "S").replace("{dir}", "*"))
                .collect();
            for name in asked.iter().filter(|_| n == 0) {
                let name = name.strip_prefix(&root).unwrap_or(name);
                let known = excused(name)
                    || judged.iter().any(|p| p == name || like(p, name))
                    || files.iter().any(|f| like(name, f));
                if !known {
                    quiet.push(format!("not in the folder {name}"));
                }
            }
            quiet
        };
        let quiet: Vec<String> = std::thread::scope(|s| {
            let workers: Vec<_> = (0..4).map(|n| s.spawn(move || work(n))).collect();
            workers
                .into_iter()
                .flat_map(|w| w.join().unwrap())
                .collect()
        });
        assert!(
            quiet.is_empty(),
            "read, and not named when it is old: {quiet:#?}"
        );
    }

    /// AnnotSV's own table is not named itself. Beside a status file it is not
    /// read. Without one, an old input is named, and a table older than a new
    /// input makes the class 4 and 5 rows unverified.
    #[test]
    fn an_old_annotsv_table_is_never_read_in_silence() {
        const STATUS: &str = "annotsv/S_annotsv_status.tsv";
        const INPUT: &str = "annotsv/S_annotsv_input.vcf";
        const TABLE: &str = "annotsv/S_sv_annotated.tsv";
        const READERS: [&str; 3] = ["annotsv", "carrier", "acmg_sf"];
        let (d, _) = full_folder("older-annotsv-table");
        for status in [None, Some(OLD), Some(NEW)] {
            for (input, table) in [(OLD, OLD), (OLD, NEW), (NEW, OLD), (NEW, NEW)] {
                let at = format!("status {status:?}, input {input}, table {table}");
                set_time(&d, INPUT, input);
                put(
                    &d,
                    TABLE,
                    "AnnotSV_ID\tAnnotation_mode\tACMG_class\nx\tfull\t4\n",
                    table,
                );
                if let Some(time) = status {
                    put(
                        &d,
                        STATUS,
                        "status\tinput_svs\tannotated_svs\tunannotated_svs\tclassified_svs\n\
                         classified\t1\t1\t0\t1\n",
                        time,
                    );
                }
                let with = sections(&d, None);
                std::fs::remove_file(d.0.join("S").join(TABLE)).unwrap();
                let without = sections(&d, None);
                let want: &[&str] = match (status, input) {
                    (Some(OLD), _) => &[STATUS],
                    (None, OLD) => &[INPUT],
                    _ => &[],
                };
                for key in READERS {
                    assert_eq!(with[key].0, "ok", "{key}, {at}");
                    assert_eq!(with[key].3, want, "{key}, {at}");
                    if status.is_some() {
                        assert_eq!(with[key].1, without[key].1, "{key}, {at}");
                    }
                }
                let older = status.is_none() && (input, table) == (NEW, OLD);
                let says = match &with["annotsv"].1 {
                    Value::Object(m) => {
                        m.get("annotsv_status") == Some(&Value::Str("unverified".into()))
                    }
                    _ => panic!("{at}"),
                };
                assert_eq!(says, older, "{at}");
                if status.is_none() {
                    // The control: here the table is read.
                    assert_ne!(with["annotsv"].1, without["annotsv"].1, "{at}");
                }
            }
        }
    }

    /// After the opt-out from secondary findings, a mark tells only of files
    /// behind what is left: the clinical filter's table reads no other file.
    #[test]
    fn the_opt_out_leaves_no_mark_of_a_hidden_part() {
        let (d, _) = full_folder("older-opt-out");
        let marks = |d: &Dir| sections(d, None).remove("clinical").unwrap();
        for f in ["clinvar/S_clinvar_hits.vcf", "clinical/S_clinical.vcf.gz"] {
            set_time(&d, f, OLD);
        }
        assert_eq!(marks(&d).3.len(), 2, "control");
        d.put(
            &format!("S/{}", crate::secondary_findings::PREFERENCE),
            "false\n",
        );
        let old = marks(&d);
        assert_eq!((old.0.as_str(), old.3.len()), ("ok", 0));
        for f in ["clinvar/S_clinvar_hits.vcf", "clinical/S_clinical.vcf.gz"] {
            std::fs::remove_file(d.0.join("S").join(f)).unwrap();
        }
        assert_eq!(marks(&d).1, old.1, "it reads neither file");
    }

    /// The opt-out leaves out the ACMG card, and with it every mark of that
    /// card. The carrier list stays, and names the files of its own genes: a
    /// deletion in one of them still decides a pair.
    #[test]
    fn the_opt_out_leaves_no_mark_of_the_acmg_card() {
        let (d, files) = full_folder("older-opt-out-acmg");
        let mains = [
            "clinvar/S_clinvar_hits.vcf",
            "clinical/S_clinical_summary.tsv",
        ];
        for f in files.iter().filter(|f| !mains.contains(&f.as_str())) {
            set_time(&d, f, OLD);
        }
        // Every file the summary names as old, on any section.
        let named = |s: &Read| -> Vec<String> { s.values().flat_map(|s| s.3.clone()).collect() };
        let hidden = "clinical/S_clinical.vcf.gz".to_owned();
        let before = sections(&d, None);
        assert_eq!(before["acmg_sf"].0, "ok", "control");
        assert!(before["acmg_sf"].3.contains(&hidden), "control");
        d.put(
            &format!("S/{}", crate::secondary_findings::PREFERENCE),
            "false\n",
        );
        let after = sections(&d, None);
        assert!(!after.contains_key("acmg_sf"));
        assert!(after["clinical"].3.is_empty());
        assert!(!named(&after).contains(&hidden), "{:?}", named(&after));
        let carrier = &after["carrier"];
        assert_eq!(carrier.0, "ok");
        assert_eq!(carrier.3, before["carrier"].3);
        for f in [
            "clinvar/S_clinvar_cdna_check.tsv",
            "annotsv/S_sv_class4_5_checked.tsv",
        ] {
            assert!(carrier.3.iter().any(|x| x == f), "{f}");
            std::fs::remove_file(d.0.join("S").join(f)).unwrap();
            assert_ne!(sections(&d, None)["carrier"].1, carrier.1, "{f}");
        }
    }
}
