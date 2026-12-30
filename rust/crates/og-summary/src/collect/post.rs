//! The whole summary.json: every section of groups a, b and c, read over
//! one walk of the folder, then the post pass.
//!
//! The post pass is what joins sections after each is read:
//!
//! - the repeat readings with the traits and CPIC states, Locityper's
//!   primary calls with HLA, pypgx and Cyrius, and CNVpytor's chrY filter
//!   with the declared sex (`super::post_c`);
//! - the `cyp2d6` block over CPIC, pypgx and Cyrius;
//! - `not_run`: missing, failed or unreadable sections, and
//!   `selected_no_result`: the ones of those the run selected
//!   ([`super::sections::selected_no_result`]);
//! - `not_assessed`: what no step looked at, with the lines that depend on
//!   the polygenic scores, HBA1/HBA2, mobile elements, VNtyper and MoChA,
//!   and on a sample VCF converted from a genotyping array;
//! - `scope`: what part of the genome the run called, and the `partial`
//!   mark on each genome-wide section of a run that called less, and on
//!   each stale one, whose earlier run's scope is not known, and
//!   on each current site screen whose zero could read as a negative;
//! - `recheck`: the last database re-check of the sample;
//! - `new_since`: what changed since the previous run kept in `history/`.
//!
//! Each part that changes a section runs on its own: when it returns an
//! error, only its section becomes `unreadable`, with a note naming the
//! file, and the summary is still written. The parts read with defaults, so
//! a row of an unexpected shape is no error; a panic is not caught, and it
//! ends og with an error. The Python collector ran this pass outside
//! its per-section error handling, so one failure there lost summary.json
//! and both reports. A previous run that cannot be read leaves `new_since`
//! out, as before; the comparison itself has no error to hide.

use super::group_c::Others;
use super::model::{RunStatus, Section, State, Summary};
use super::sections::Data;
use super::{Folder, Input, declared, group_b, post_c, qc_declared, read_a, read_c, scan, time};
use og_runlog::{delta, files};
// The couple screen consumes the same step 06 file through this crate.
pub use og_vcf::envelope;
use pycompat::json::Value;
use pycompat::value::truthy;
use std::path::Path;

/// summary.json's sections, in its order.
pub const ORDER: [&str; 49] = [
    "coverage",
    "callability",
    "sex_check",
    "sample_qc",
    "mosaic_sex_loss",
    "read_count",
    "variants",
    "clinvar",
    "couple",
    "carrier",
    "acmg_sf",
    "pharmcat",
    "cpic",
    "pypgx",
    "cyrius",
    "parascopy",
    "paralogs",
    "hla",
    "prs",
    "ancestry_fine",
    "manta",
    "delly",
    "cnvpytor",
    "sv_consensus",
    "annotsv",
    "expansions",
    "telomere",
    "roh",
    "haplogroup",
    "y_haplogroup",
    "y_tree",
    "y_str",
    "consumer_export",
    "bloodtype",
    "lpa",
    "vntyper",
    "locityper",
    "mito",
    "traits",
    "archaic",
    "ancient",
    "viral",
    "exomiser",
    "chip",
    "mei",
    "mosaic",
    "cpsr",
    "clinical",
    "slivar",
];

/// Sections that are no step of their own, so never in `not_run`: the read
/// count is written by alignment, which a run from a BAM or a VCF never
/// does; the couple screen, the carrier list and the ACMG secondary-findings
/// card come with other steps (39 and 06), whose own sections say not run.
const NOT_A_STEP: [&str; 4] = ["read_count", "couple", "carrier", "acmg_sf"];

/// What no step assesses.
pub const NOT_ASSESSED: [&str; 5] = [
    "Mosaic and low-fraction small variants (only chrM heteroplasmy is reported, and with step 49 the CHIP genes)",
    "Methylation and imprinting",
    "Repeat expansions outside the ExpansionHunter catalog",
    "Phase: step 31 places two variants in one gene in trans or cis only when at least 2 reads or read pairs \
cover both positions and 80% of them agree; other pairs stay unknown, and any pair needs a clinical test to confirm",
    "Variants of uncertain significance (not interpreted)",
];

/// Added unless step 25 ran with an ancestry reference panel.
const PRS_NOT_ADJUSTED: &str =
    "Polygenic score percentiles: no ancestry reference panel was used, so the scores are raw sums";

/// Added in its place when the panel ran but every percentile was withheld,
/// because the input lists variants only (a score's `percentile_note`).
const PRS_WITHHELD: &str = "Polygenic score percentiles: the input lists variants only, so the \
percentiles were withheld and the scores are raw sums";

/// Added in its place when pgsc_calc computed no score (every `score` NA).
const PRS_NOT_COMPUTED: &str = "Polygenic scores: pgsc_calc computed none (each fell under its \
minimum overlap of 75% of the score's variants), so there are no sums and no percentiles";

/// Added unless step 35's depth count (short reads) or step 35b
/// (Paraphase, PacBio HiFi, both genes) made a call.
const HBA_NOT_ASSESSED: &str = "HBA1/HBA2 copy number (alpha-thalassaemia deletions): neither step 35's read-depth count \
(short reads) nor step 35b (Paraphase, PacBio HiFi) made a call";

/// Added unless step 35 (Parascopy, short reads) resolved an SMN1 copy
/// number at exon 7 or step 35b (Paraphase, PacBio HiFi) called SMN1.
const SMN1_NOT_ASSESSED: &str = "SMN1 copy number (SMA carrier status): neither step 35 (Parascopy, short reads, opt-in) \
nor step 35b (Paraphase, PacBio HiFi) made a usable call";

/// Added unless step 35's CYP21A2 table or step 35b's RCCX region made a
/// call.
const CYP21A2_NOT_ASSESSED: &str = "CYP21A2 30 kb deletion and gene conversions (congenital adrenal hyperplasia): \
neither step 35 (Parascopy, short reads, opt-in) nor step 35b (Paraphase, PacBio HiFi) made a usable call";

/// Added when step 50 (opt-in, MEGAnE) did not run. A failed step 50 is
/// listed under not run, and an unreadable table under its section.
const MEI_NOT_ASSESSED: &str = "Mobile element insertions (Alu, L1 and SVA, the FKTN, TAF1 and BBS1 SVA insertions among them): \
not looked for (step 50, MEGAnE, is opt-in)";

/// Added unless step 52 (VNtyper) gave a positive, possible or negative
/// reading: no other step sees a frameshift inside the MUC1 VNTR.
const VNTYPER_NOT_ASSESSED: &str = "MUC1 VNTR frameshifts (ADTKD-MUC1): step 52 (VNtyper, opt-in) gave no reading; \
no standard caller sees them";

/// Added when step 05 ran and has no class 4 and 5 count that can be shown:
/// its empty list is no negative screen.
const ANNOTSV_NOT_ASSESSED: &str = "Class 4 and 5 structural variants: step 05 (AnnotSV) has no classification that can be shown, \
so an empty list is not a negative result";

/// Added unless step 51 (MoChA) assessed the sample.
const MCA_NOT_ASSESSED: &str = "Autosomal mosaic chromosomal alterations (large gains, losses and copy-neutral LOH in a share \
of the blood cells): step 51 (MoChA) did not assess this sample";

/// Added when the sample VCF is a genotyping array's calls (the header the
/// chip converter writes): an array types only its preselected sites, so a
/// finding that is not there was mostly never tested.
const ARRAY_NOT_ASSESSED: &str = "Variants at positions the genotyping array does not type: only the array's \
preselected sites were tested, so a missing finding is not a negative result";

/// The scope mark of a run on a genotyping array's calls.
pub const ARRAY_MARK: &str = "partial: genotyping array, only its preselected sites were typed";

/// Chromosome X is needed for the site screens but not for autosomal estimates.
pub const NO_CHRX_MARK: &str = "partial: no calls on chrX";

/// The sections that list findings at sites, whose zero count reads as a
/// negative screen. Each current screen takes the run's scope mark.
const SITE_SCREENS: [&str; 4] = ["clinvar", "carrier", "acmg_sf", "cpsr"];

/// Reads the whole summary of a sample folder, over one walk of the
/// folder. An error is a run status or a manifest that is there and cannot
/// be read.
pub fn collect(input: &Input) -> Result<Value, String> {
    collect_folder(input, Folder::open(input)?)
}

/// Collect for Live, restricting sample inputs to the resolved sample folder.
pub fn collect_within(input: &Input) -> Result<Value, String> {
    collect_folder(input, Folder::open_within(input)?)
}

pub(super) fn collect_folder(input: &Input, folder: Folder) -> Result<Value, String> {
    // One sample VCF, compressed or plain, for both the array header and
    // the scope scan, so a plain array VCF is not array input and full scope.
    let vcf = folder
        .index
        .first(&[
            format!("vcf/{}.vcf.gz", pycompat::mtime::escape(&input.sample)),
            format!("vcf/{}.vcf", pycompat::mtime::escape(&input.sample)),
        ])
        .map(|rel| crate::join(&input.sample_dir, rel));
    let array = vcf.as_deref().is_some_and(super::clinvar::has_array_header);
    // Group a reads the sample VCF, the input that takes time, on its own
    // thread, and so does the read of its contigs; groups b and c read
    // their sections meanwhile, one at a time, so the peak memory stays
    // near the biggest section's.
    let (a, b, mut c, contigs) = std::thread::scope(|scope| {
        let contigs = scope.spawn(|| vcf.as_deref().and_then(|p| scan::vcf_contigs(p).ok()));
        let a = scope.spawn(|| read_a(input, &folder));
        let b = group_b::read(input, &folder);
        let c = read_c(input, &folder);
        let stopped = |specs: &[super::model::Spec]| -> Vec<Section> {
            specs
                .iter()
                .map(|s| {
                    Section::new(
                        *s,
                        Err("internal error: the section reader stopped".into()),
                        folder.run.as_ref(),
                    )
                })
                .collect()
        };
        let a = a.join().unwrap_or_else(|_| stopped(&super::model::GROUP_A));
        (a, b, c, contigs.join().ok().flatten())
    });
    let intervals = folder
        .manifest
        .as_ref()
        .and_then(|m| m.value("run", "intervals"))
        .map(str::trim)
        .filter(|v| !v.is_empty())
        .map(str::to_owned);
    // The manifest's row, or a capture in the coverage of this run: run-all.sh
    // writes no row. A stale coverage section is an earlier run's.
    let exome = super::exome(&folder)
        || a.iter().any(|s| {
            s.state == State::Ok && matches!(&s.data, Some(Data::Coverage(c)) if c.on_target)
        });
    let declared_sex = declared(input, &folder, qc_declared(&a));
    post_c(input, &folder, &mut c, &others(&b), declared_sex.as_deref());
    super::older::mark_selected_report(&mut c, &b, folder.run.as_ref());
    let cyp2d6 = group_b::cyp2d6(input, &folder.index, &b);
    let mut sections = in_order(a.into_iter().chain(b).chain(c).collect());
    let selected = super::sections::selected_no_result(
        &mut sections,
        folder.manifest.as_ref(),
        &input.assets,
        &NOT_A_STEP,
        declared_sex.as_deref(),
    );
    let mut selected = selected;
    long_read_skips(
        &mut sections,
        &folder.index,
        input,
        folder.run.as_ref(),
        selected.as_mut(),
    );
    let not_run = not_run(
        &sections,
        selected.as_deref().unwrap_or_default(),
        folder.run.as_ref(),
    );
    let not_assessed = not_assessed(&sections, array);
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0.0, |d| d.as_secs_f64());
    let no_bam = super::kept::without_bam(folder.run.as_ref(), input, &folder.index);
    let hits_clinvar_date = super::hits_clinvar_date(input, &folder);
    let summary = Summary {
        sample: input.sample.clone(),
        generated_utc: time::utc_minute(now).unwrap_or_default(),
        run: folder.run,
        manifest: folder.manifest,
        secondary_findings: folder.secondary_findings,
        declared_sex,
        sections,
        cyp2d6,
        hits_clinvar_date,
    };
    let mut v = summary.to_json();
    drop(summary);
    let Value::Object(m) = &mut v else {
        return Err("internal error: the summary is not an object".into());
    };
    m.insert(
        "not_run".into(),
        Value::Array(not_run.into_iter().map(Value::Str).collect()),
    );
    if let Some(keys) = selected {
        m.insert(
            "selected_no_result".into(),
            Value::Array(keys.into_iter().map(|k| Value::Str(k.into())).collect()),
        );
    }
    m.insert(
        "not_assessed".into(),
        Value::Array(
            not_assessed
                .into_iter()
                .map(|x| Value::Str(x.to_owned()))
                .collect(),
        ),
    );
    let mut kept = super::kept::steps(input, &folder.index);
    kept.retain(|step| !no_bam.iter().any(|x| step.starts_with(x)));
    for (key, steps) in [(super::kept::KEY, kept), (super::kept::KEY_NO_BAM, no_bam)] {
        if !steps.is_empty() {
            let steps = steps.into_iter().map(|x| Value::Str(x.into())).collect();
            m.insert(key.into(), Value::Array(steps));
        }
    }
    // The array header is read on its own, so a chip VCF whose records
    // cannot be read to their end still marks its sections.
    let scope = scope(contigs.as_deref(), intervals.as_deref(), array, exome);
    if scope.is_none()
        && let Some(i) = intervals.as_deref()
    {
        // No sample VCF to read, but the manifest says the run was limited
        // to intervals: its genome-wide results are partial all the same.
        let mut only = indexmap::IndexMap::new();
        only.insert("intervals".to_owned(), Value::Str(i.to_owned()));
        only.insert("mark".to_owned(), Value::Str(interval_mark(i)));
        mark_partial(m, Some(&Value::Object(only)), array, exome);
    } else {
        mark_partial(m, scope.as_ref(), array, exome);
    }
    if let Some(scope) = scope {
        m.insert("scope".into(), scope);
    }
    let dir = Path::new(&input.sample_dir);
    super::family_hold::hold_in(dir, &mut v);
    let Value::Object(m) = &mut v else {
        return Err("internal error: the summary is not an object".into());
    };
    if let Some(r) = delta::read_recheck_where(&dir.join("recheck/state.json"), |path| {
        folder.index.allows(path)
    }) {
        m.insert("recheck".into(), Value::Object(r));
    }
    if let Some(n) = new_since(dir, &v, &folder.index)
        && let Value::Object(m) = &mut v
    {
        m.insert("new_since".into(), n);
    }
    Ok(v)
}

/// The sections whose result is a share, a sum or a placement over the
/// whole genome: a run over a part of it gives a different result that
/// reads the same. MoChA's negative covers only the chromosomes it read,
/// the ancient PCA places the sample from the sites it has, and mosdepth's
/// `total` mean leaves out the contigs with no reads.
pub const GENOME_WIDE: [&str; 9] = [
    "callability",
    "prs",
    "ancestry_fine",
    "telomere",
    "roh",
    "archaic",
    "mosaic",
    "ancient",
    "coverage",
];

/// The mark of an exome run: `run model_type` WES in the run manifest, or a
/// capture in mosdepth's summary (`Coverage::on_target`).
pub const EXOME_MARK: &str = "partial: exome, limited to the capture targets";

/// `scope`: what part of the genome the run called, from the contigs of
/// the sample VCF's records (`chr20` and `20` alike) and the intervals the
/// run manifest records (`run intervals`). `None` (no `scope` key) without a
/// sample VCF read to its end: the scope is then not known, and only the
/// intervals the manifest records or the exome (`exome`) mark the run.
///
/// The run is partial when the sample VCF is a genotyping array's calls
/// (`array`), when it is an exome (`exome`), when the calls cover fewer than
/// the 22 autosomes, or when the run was limited to intervals. An array has probes on every autosome, so
/// its calls would otherwise read as a whole genome; so would an exome's,
/// which lie on every autosome but only inside the capture targets. chrX is recorded but
/// makes no run partial: the genome-wide sections read the autosomes.
fn scope(
    contigs: Option<&[String]>,
    intervals: Option<&str>,
    array: bool,
    exome: bool,
) -> Option<Value> {
    let names: Vec<&str> = contigs?
        .iter()
        .map(|c| c.strip_prefix("chr").unwrap_or(c))
        .collect();
    let autosomes: Vec<String> = (1..=22)
        .map(|i| i.to_string())
        .filter(|n| names.contains(&n.as_str()))
        .map(|n| format!("chr{n}"))
        .collect();
    let n = autosomes.len();
    let mark = if array {
        Some(ARRAY_MARK.to_owned())
    } else if exome {
        Some(EXOME_MARK.to_owned())
    } else if n < 22 {
        Some(format!("partial: covers {n} of 22 autosomes"))
    } else {
        intervals.map(interval_mark)
    };
    let mut out = indexmap::IndexMap::new();
    out.insert("autosomes_covered".to_owned(), Value::Int(n as i128));
    out.insert(
        "autosomes".to_owned(),
        Value::Array(autosomes.into_iter().map(Value::Str).collect()),
    );
    out.insert("chrx".to_owned(), Value::Bool(names.contains(&"X")));
    out.insert(
        "intervals".to_owned(),
        intervals.map_or(Value::Null, |i| Value::Str(i.to_owned())),
    );
    out.insert("partial".to_owned(), Value::Bool(mark.is_some()));
    out.insert("mark".to_owned(), mark.map_or(Value::Null, Value::Str));
    Some(Value::Object(out))
}

/// The mark of a run limited to the intervals `i`.
fn interval_mark(i: &str) -> String {
    format!("partial: limited to the run's intervals ({i})")
}

/// The mark of a stale genome-wide section: its result is from an earlier
/// run, and that run's scope was not recorded.
const STALE_MARK: &str = "partial: not known, from an earlier run";

/// Adds a `partial` mark to the genome-wide sections. A result of this run
/// (ok) takes the scope's mark when the run was partial. A stale result is
/// from an earlier run, whose scope this run's VCF does not tell: it takes
/// `STALE_MARK` whatever this run covered, so it never reads as complete.
/// Current site screens take the same mark. A stale screen is from an
/// earlier run whose scope this VCF cannot tell.
/// Without a `scope` (a sample VCF not read to its end, and no intervals in
/// the manifest) nothing is marked, except on array input: the array header
/// alone says what was typed. An exome is the same: the manifest or
/// mosdepth's summary alone says that only the capture targets were read.
fn mark_partial(
    summary: &mut indexmap::IndexMap<String, Value>,
    scope: Option<&Value>,
    array: bool,
    exome: bool,
) {
    if scope.is_none() && !array && !exome {
        return;
    }
    let mark = if array {
        Some(ARRAY_MARK.to_owned())
    } else if exome {
        Some(EXOME_MARK.to_owned())
    } else {
        match at(scope, "mark") {
            Some(Value::Str(m)) => Some(m.clone()),
            _ => None,
        }
    };
    // ROH reads an array's calls on every autosome, so the array mark alone
    // withholds nothing there: missing autosomes or intervals do.
    let limited = !matches!(at(scope, "intervals"), None | Some(Value::Null));
    let part = limited || matches!(at(scope, "autosomes_covered"), Some(Value::Int(n)) if *n < 22);
    let Some(Value::Object(sections)) = summary.get_mut("sections") else {
        return;
    };
    for key in GENOME_WIDE {
        let Some(Value::Object(sec)) = sections.get_mut(key) else {
            continue;
        };
        let text = if is(sec.get("state"), "stale") {
            Some(STALE_MARK.to_owned())
        } else if is(sec.get("state"), "ok") {
            mark.clone()
        } else {
            None
        };
        if let Some(text) = text {
            sec.insert("partial".into(), Value::Str(text));
        }
        if key == "roh" && is(sec.get("state"), "ok") && part {
            withhold_roh(sec, limited);
        }
    }
    // A complete set of autosomes licenses the genome-wide estimates above,
    // but does not establish that any sites on X were screened.
    let text = match mark.as_deref() {
        Some(mark) => mark,
        None if at(scope, "chrx") == Some(&Value::Bool(false)) => NO_CHRX_MARK,
        None => return,
    };
    for key in SITE_SCREENS {
        if let Some(Value::Object(sec)) = sections.get_mut(key)
            && is(sec.get("state"), "ok")
        {
            sec.insert("partial".into(), Value::Str(text.to_owned()));
        }
    }
}

/// ROH of a partial run of this run: the runs it saw stay, but a genome-wide
/// estimate does not. The relationship band and the UPD flag go; on a run
/// limited to intervals F_ROH goes too, as its denominator is the whole of
/// each autosome while the calls cover only the intervals, and so does the
/// sign of recent shared ancestry: its longest run can span unsampled gaps.
fn withhold_roh(sec: &mut indexmap::IndexMap<String, Value>, intervals: bool) {
    let Some(Value::Object(data)) = sec.get_mut("data") else {
        return;
    };
    data.insert("relationship".into(), Value::Null);
    data.insert("upd_flag".into(), Value::Null);
    if intervals {
        data.insert("f_roh".into(), Value::Null);
        data.insert("largest_recent".into(), Value::Null);
    }
    if let Some(Value::Object(scope)) = data.get_mut("scope") {
        scope.insert("partial".into(), Value::Bool(true));
        scope.insert(
            "note".into(),
            Value::Str(
                if intervals {
                    "Interval-restricted run: no genome-wide estimate (no F_ROH, relationship band or UPD flag). The runs are called from the markers inside the run's intervals, and a run can span gaps between them that were not sampled."
                } else {
                    "Partial run: no genome-wide estimate (no relationship band or UPD flag). F_ROH uses only the listed chromosomes, not callable bases."
                }
                .to_owned(),
            ),
        );
    }
}

/// What the post pass of group c needs from group b: the CPIC state,
/// pypgx's CYP2D6 call and Cyrius's genotype and Filter.
fn others(b: &[Section]) -> Others {
    let sec = |k: &str| b.iter().find(|s| s.spec.key == k);
    let live = |s: &Section| match s.state {
        State::Ok | State::Stale => true,
        State::Missing | State::Failed | State::Unreadable => false,
    };
    Others {
        cpic: sec("cpic").map(|s| s.state),
        cpic_ugt1a1: sec("cpic")
            .filter(|s| s.state == State::Ok)
            .and_then(|s| match &s.data {
                Some(Data::Cpic(c)) => c.verified_ugt1a1(),
                _ => None,
            }),
        traits: None,
        pypgx: sec("pypgx")
            .filter(|s| live(s))
            .and_then(|s| match &s.data {
                Some(Data::Pypgx(p)) => Some((s.state, p.cyp2d6.clone())),
                _ => None,
            }),
        cyrius: sec("cyrius")
            .filter(|s| live(s))
            .and_then(|s| match &s.data {
                Some(Data::Cyrius(c)) => {
                    Some((s.state, Some(c.genotype.clone()), c.filter.clone()))
                }
                _ => None,
            }),
    }
}

/// The sections in summary.json's order ([`ORDER`]).
fn in_order(mut sections: Vec<Section>) -> Vec<Section> {
    sections.sort_by_key(|s| ORDER.iter().position(|k| *k == s.spec.key));
    sections
}

/// What steps 09 and 10 write, in place of a result, when the BAM's read
/// groups say long reads; the line starts with [`LONG_READS`].
const LONG_READ_SKIPS: [(&str, &str); 2] = [
    ("expansions", "expansion_hunter/{s}_eh_not_run.txt"),
    ("telomere", "telomere/{s}/{s}_telomere_not_run.txt"),
];

/// The start of the line that says a step skipped a long-read BAM.
const LONG_READS: &str = "not run: long reads";

/// What the two steps write after the platforms.
const LONG_READ_REASONS: [&str; 2] = [
    "ExpansionHunter sizes repeats from short reads",
    "TelomereHunter measures telomere content on short reads",
];

/// The line of a step that skipped a long-read BAM, when all of it is what the
/// step writes about the long-read platforms; else only its start. The
/// platform is text from the BAM's header.
fn long_read_note(line: &str) -> &str {
    let known = line
        .strip_prefix(LONG_READS)
        .and_then(|l| l.strip_prefix(" ("))
        .and_then(|l| l.split_once("); "))
        .is_some_and(|(platforms, why)| {
            platforms
                .split(", ")
                .all(|p| matches!(p, "PL:PACBIO" | "PL:ONT"))
                && LONG_READ_REASONS.contains(&why)
        });
    if known { line } else { LONG_READS }
}

/// ExpansionHunter and TelomereHunter measure short reads, so steps 09 and
/// 10 skip a BAM whose read groups say PL:PACBIO or PL:ONT and write why
/// ([`LONG_READ_SKIPS`]). A section with no file and that line gets the
/// line as its note, and is no longer "selected, no result": its `not_run`
/// line gives the reason. A step that failed in the last run (`run`) and
/// ran again since, skipping, wrote the line after that run started: the
/// skip is the current result, and the failure is no longer reported.
fn long_read_skips(
    sections: &mut [Section],
    index: &scan::FolderIndex,
    input: &Input,
    run: Option<&super::model::RunStatus>,
    mut selected: Option<&mut Vec<&'static str>>,
) {
    let sample = pycompat::mtime::escape(&input.sample);
    let started = run.and_then(|r| r.started_epoch);
    for sec in sections.iter_mut().filter(|s| match s.state {
        State::Missing | State::Failed => true,
        State::Ok | State::Stale | State::Unreadable => false,
    }) {
        let Some((_, pattern)) = LONG_READ_SKIPS.iter().find(|(k, _)| *k == sec.spec.key) else {
            continue;
        };
        let Some(rel) = index.first(&[pattern.replace("{s}", &sample)]) else {
            continue;
        };
        let path = crate::join(&input.sample_dir, rel);
        // A line older than the failed run, or of a run with no start time,
        // is from before it: the failure stands.
        if sec.state == State::Failed
            && !started.is_some_and(|t| {
                pycompat::mtime::mtime(&path).is_ok_and(|m| !super::model::is_stale(m, t))
            })
        {
            continue;
        }
        let Ok(text) = std::fs::read_to_string(&path) else {
            continue;
        };
        let Some(line) = text
            .lines()
            .next()
            .map(str::trim)
            .filter(|l| l.starts_with(LONG_READS))
        else {
            continue;
        };
        sec.state = State::Missing;
        sec.note = Some(long_read_note(line).to_owned());
        if let Some(keys) = selected.as_deref_mut() {
            keys.retain(|k| *k != sec.spec.key);
        }
    }
}

/// The steps whose section has no result, each with why: " (step N failed)",
/// " (selected, no result)" for one the run selected (`selected`, section
/// keys), and " (skipped: why)" for one the last run skipped ([`skipped`]).
///
/// Unreadable results are gaps even on derived sections without a step.
/// Never copy the file diagnostic into the list (it can contain a path).
fn not_run(sections: &[Section], selected: &[&str], run: Option<&RunStatus>) -> Vec<String> {
    sections
        .iter()
        .filter_map(|s| {
            let title = s.spec.title;
            match s.state {
                State::Ok | State::Stale => None,
                State::Unreadable => Some(format!("{title} (unreadable)")),
                State::Missing | State::Failed if NOT_A_STEP.contains(&s.spec.key) => None,
                State::Failed => Some(format!("{title} (step {} failed)", s.spec.step)),
                State::Missing => Some(
                    if let Some(why) = s.note.as_deref().filter(|n| n.starts_with(LONG_READS)) {
                        format!("{title} ({why})")
                    } else if selected.contains(&s.spec.key) {
                        format!("{title} ({})", super::sections::SELECTED_NO_RESULT)
                    } else if let Some(why) = skipped(run, s.spec.step) {
                        format!("{title} ({why})")
                    } else {
                        title.to_owned()
                    },
                ),
            }
        })
        .collect()
}

/// How a skipped step reads in the list: "skipped", with its reason after it
/// ([`og_runlog::files::shown_result`]). `None` when the last run did not
/// skip `step`.
fn skipped(run: Option<&RunStatus>, step: &str) -> Option<String> {
    let result = og_runlog::files::shown_result(run?.steps.get(step)?);
    let why = result.strip_prefix("skipped")?;
    Some(
        match why.strip_prefix(" (").and_then(|w| w.strip_suffix(')')) {
            Some(why) => format!(
                "skipped: {}",
                why.strip_suffix(", old result kept").unwrap_or(why)
            ),
            None => "skipped".to_owned(),
        },
    )
}

/// What no step assessed for this sample; `array` when the sample VCF is a
/// genotyping array's calls.
fn not_assessed(sections: &[Section], array: bool) -> Vec<&'static str> {
    let sec = |k: &str| sections.iter().find(|s| s.spec.key == k);
    let state = |k: &str| sec(k).map_or(State::Missing, |s| s.state);
    // A section's data is there when it is ok or stale; else it reads {}.
    let field = |k: &str, key: &str| -> Option<&Value> {
        match sec(k).and_then(|s| s.data.as_ref()) {
            Some(Data::Json(Value::Object(m))) => m.get(key),
            _ => None,
        }
    };
    let mut out = NOT_ASSESSED.to_vec();
    if array {
        out.push(ARRAY_NOT_ASSESSED);
    }
    if !field("prs", "adjusted").is_some_and(truthy) {
        let withheld = match field("prs", "scores") {
            Some(Value::Array(rows)) => rows
                .iter()
                .any(|r| at(Some(r), "percentile_note").is_some_and(truthy)),
            _ => false,
        };
        let none_computed = match field("prs", "scores") {
            Some(Value::Array(rows)) => {
                !rows.is_empty() && rows.iter().all(|r| is(at(Some(r), "score"), "NA"))
            }
            _ => false,
        };
        out.push(if withheld {
            PRS_WITHHELD
        } else if none_computed {
            PRS_NOT_COMPUTED
        } else {
            PRS_NOT_ADJUSTED
        });
    }
    // The genes step 35b called in a region; a region subset
    // (--paraphase_regions) may leave a region out.
    let called = |region: &str| -> Vec<&str> {
        match field("paralogs", "genes") {
            Some(Value::Array(genes)) => genes
                .iter()
                .filter(|g| {
                    is(at(Some(g), "region"), region) && is(at(Some(g), "status"), "called")
                })
                .filter_map(|g| match at(Some(g), "gene") {
                    Some(Value::Str(x)) => Some(x.as_str()),
                    _ => None,
                })
                .collect(),
            _ => Vec::new(),
        }
    };
    let hba_genes = called("hba");
    let paraphase_hba = ["HBA1", "HBA2"].iter().all(|g| hba_genes.contains(g));
    if !(paraphase_hba || is(at(field("parascopy", "hba"), "status"), "called")) {
        out.push(HBA_NOT_ASSESSED);
    }
    let parascopy_smn1 = matches!(at(field("parascopy", "smn1"), "cn"), Some(Value::Int(_)));
    if !(parascopy_smn1 || called("smn1").contains(&"SMN1")) {
        out.push(SMN1_NOT_ASSESSED);
    }
    let parascopy_cyp = is(at(field("parascopy", "cyp21a2"), "status"), "called");
    // RCCX copies alone say nothing about the 30 kb deletion or a conversion:
    // step 35b must also have named the CYP21A2 alleles
    // (`og_steps::paraphase`, rccx_row).
    let paraphase_rccx = match field("paralogs", "genes") {
        Some(Value::Array(genes)) => genes.iter().any(|g| {
            is(at(Some(g), "region"), "rccx")
                && is(at(Some(g), "status"), "called")
                && matches!(at(Some(g), "detail"), Some(Value::Str(d)) if d.contains("CYP21A2 alleles: "))
        }),
        _ => false,
    };
    if !(parascopy_cyp || paraphase_rccx) {
        out.push(CYP21A2_NOT_ASSESSED);
    }
    if state("mei") == State::Missing {
        out.push(MEI_NOT_ASSESSED);
    }
    let vntyper_read = state("vntyper") == State::Ok
        && ["positive", "possible", "negative"]
            .iter()
            .any(|w| is(field("vntyper", "status"), w));
    if !vntyper_read {
        out.push(VNTYPER_NOT_ASSESSED);
    }
    if let Some(Data::Json(d)) = sec("annotsv").and_then(|s| s.data.as_ref())
        && super::no_result("annotsv", d).is_some()
    {
        out.push(ANNOTSV_NOT_ASSESSED);
    }
    if !is(field("mosaic", "status"), "assessed") {
        out.push(MCA_NOT_ASSESSED);
    }
    out
}

/// Adds AnnotSV's entry to a saved summary's `not_assessed` list, where
/// [`not_assessed`] puts it.
pub(super) fn add_annotsv_not_assessed(list: &mut Vec<Value>) {
    if !list.iter().any(|v| is(Some(v), ANNOTSV_NOT_ASSESSED)) {
        let at = list
            .iter()
            .position(|v| is(Some(v), MCA_NOT_ASSESSED))
            .unwrap_or(list.len());
        list.insert(at, Value::Str(ANNOTSV_NOT_ASSESSED.into()));
    }
}

/// True when `v` is the string `word`.
fn is(v: Option<&Value>, word: &str) -> bool {
    matches!(v, Some(Value::Str(x)) if x == word)
}

/// `v[key]` when `v` is an object that has it.
fn at<'a>(v: Option<&'a Value>, key: &str) -> Option<&'a Value> {
    match v {
        Some(Value::Object(m)) => m.get(key),
        _ => None,
    }
}

/// `{previous_utc, sections}`: what changed since the newest run kept in
/// `history/` that holds a summary.json (generate-report.sh keeps one per
/// run), or `None` without one. A previous run whose summary or manifest
/// cannot be read, or whose summary is not shaped as a summary, counts as
/// none.
fn new_since(dir: &Path, cur: &Value, index: &scan::FolderIndex) -> Option<Value> {
    let prev_dir = delta::newest_history_where(dir, |path| index.allows(path))?;
    let bytes = std::fs::read(prev_dir.join("summary.json")).ok()?;
    let prev = pycompat::json::loads(std::str::from_utf8(&bytes).ok()?).ok()?;
    if crate::secondary_findings::filtered(&prev) != crate::secondary_findings::filtered(cur) {
        return None;
    }
    let manifest_at = |dir: &Path| {
        let path = dir.join("run_manifest.tsv");
        files::read_manifest(index.allows(&path).then_some(path.as_path())).ok()
    };
    let prev_manifest = manifest_at(&prev_dir)?;
    let manifest = manifest_at(dir)?;
    let changes = delta::compare(&prev, &prev_manifest, cur, &manifest).ok()?;
    let previous = match &prev {
        Value::Object(m) => m.get("generated_utc").cloned().unwrap_or(Value::Null),
        _ => Value::Null,
    };
    let mut out = indexmap::IndexMap::new();
    out.insert("previous_utc".to_owned(), previous);
    out.insert(
        "sections".to_owned(),
        Value::Array(
            delta::changed_sections(&changes)
                .into_iter()
                .map(Value::Str)
                .collect(),
        ),
    );
    Some(Value::Object(out))
}

#[cfg(test)]
mod tests;
