//! `og couple screen`: step 39's couple carrier screen (`scripts/39-couple.sh`
//! and the Nextflow `COUPLE_CARRIER` process run the same command).
//!
//! ```text
//! og couple screen --pedigree P.tsv --genes assets/carrier_genes.tsv
//!                  --clinvar ID=HITS.vcf ... [--cdna ID=CDNA_CHECK.tsv ...]
//!                  [--delly ID=SV.vcf.gz ...]
//!                  [--eh ID=EH.vcf ...] [--smn ID=SMN.tsv ...]
//!                  [--exons EXONS.bed] [--benign-sv BENIGN_LOSS.bed]
//!                  [--cn-intervals ID=CN_INTERVALS.tsv ...] [--cnvpytor ID=CNVS.vcf.gz ...]
//!                  [--cyp21a2 ID=CYP21A2_PSV.tsv ...] [--smn1-marker ID=SMN1_MARKER.tsv ...]
//!                  [--par-bed PAR.bed]
//!                  [--sample-qc ID=SAMPLE_QC.tsv ...] [--sex-check ID=INDEXCOV.ped ...]
//!                  [--declared-sex ID={male,female,} ...]
//!                  [--relationships RELATIONSHIPS.tsv --members MEMBERS.tsv] --out-dir D
//! ```
//!
//! For every two samples the pedigree marks as partners, and that both have
//! a ClinVar screen (step 06's `<id>_clinvar_hits.vcf`), it writes
//! `D/couple_A_B.tsv` (one row per gene where either partner has a finding:
//! shared, x_linked, one_partner or unresolved), `D/couple_A_B.md` (the same in words,
//! what was not assessed, and the residual risk) and a copy of the table for
//! each partner's own report, `D/A_couple_carrier.tsv` and
//! `D/B_couple_carrier.tsv`.
//!
//! Without `--par-bed` the PARs are GRCh38's, the rows of `assets/par_grch38.bed`.
//!
//! The X-linked lines rest on each partner's sex in the pedigree. The sex the
//! reads show checks it: step 33's table (`--sample-qc`), else step 16's
//! indexcov sex check (`--sex-check`, a file of that sample alone). When the reads show another sex, no
//! XX or XY sex, or a karyotype other than 46,XX or 46,XY, that partner's
//! X-linked transmission is unresolved and the report and stdout say why;
//! the autosomal results stay. Without either table the report says the sex
//! was not checked.
//!
//! Partners the pedigree declares related, or whom somalier measures third
//! degree or closer, get a note at the top of their report: a shared
//! ancestor raises the chance that both carry the same recessive variant,
//! often one this screen cannot see. The measured value is from step 38's
//! `relationships.tsv` (`--relationships`). It counts only when the table is
//! of the run that wrote `--members` and that run did not refuse the family.
//!
//! A rerun discards prior outputs for the named pairs before checking the
//! screen inputs. Every couple is computed before any new report is written.
//! Exits 1 when no couple could be screened, 2 on an input problem.

use crate::args::{self, Kind, Spec};
use crate::cn::{self, Intervals};
use crate::findings::{self, Benign, DEPTH_MIN, Exons, Finding, Pars, SV_MIN_SIZE};
use crate::list::{CarrierList, GeneIndex};
use crate::prose::{self, Assessed, Outcome, Report};
use crate::related::{Relationships, declared_degree};
use og_pedigree::{Die, Kinship};
use og_summary::collect::group_c::ONE_PARTNER_NOT_ASSESSED;
use pycompat::num::py_strip;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fmt::Write as _;
use std::io::{self, BufRead, BufReader, Write};
use std::path::Path;

const USAGE: &str =
    "usage: og couple screen --pedigree PEDIGREE --genes GENES [--clinvar ID=VCF] [--cdna ID=TSV] [--delly ID=VCF]
                        [--eh ID=VCF] [--smn ID=TSV] [--cn-intervals ID=TSV] [--cyp21a2 ID=TSV]
                        [--smn1-marker ID=TSV]
                        [--cnvpytor ID=VCF] [--exons BED] [--benign-sv BED] [--par-bed BED]
                        [--sample-qc ID=TSV] [--sex-check ID=PED]
                        [--declared-sex ID={male,female,}]
                        [--relationships TSV --members TSV] --out-dir OUT_DIR
";

const SPEC: Spec = Spec {
    prog: "og couple screen",
    usage: USAGE,
    options: &[
        ("--pedigree", Kind::One),
        ("--genes", Kind::One),
        ("--clinvar", Kind::Append),
        ("--delly", Kind::Append),
        ("--eh", Kind::Append),
        ("--smn", Kind::Append),
        ("--cn-intervals", Kind::Append),
        ("--cyp21a2", Kind::Append),
        ("--smn1-marker", Kind::Append),
        ("--cdna", Kind::Append),
        ("--cnvpytor", Kind::Append),
        ("--sample-qc", Kind::Append),
        ("--sex-check", Kind::Append),
        ("--exons", Kind::One),
        ("--benign-sv", Kind::One),
        ("--par-bed", Kind::One),
        ("--declared-sex", Kind::Append),
        ("--relationships", Kind::One),
        ("--members", Kind::One),
        ("--out-dir", Kind::One),
    ],
    required: &["--pedigree", "--genes", "--out-dir"],
};

/// The per-sample inputs, in the order they are checked.
const INPUTS: [&str; 11] = [
    "clinvar",
    "cdna",
    "delly",
    "eh",
    "smn",
    "cn-intervals",
    "cnvpytor",
    "cyp21a2",
    "smn1-marker",
    "sample-qc",
    "sex-check",
];

/// `og couple screen ARGS`.
pub fn cli(argv: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let a = match args::parse(&SPEC, argv, out, err) {
        Ok(a) => a,
        Err(code) => return code,
    };
    let mut said = Vec::new();
    let result = run(&a, &mut said, err);
    // An empty line holds the place of a couple that was computed but, the
    // screen having stopped, never written: it says nothing.
    for line in said.iter().filter(|l| !l.is_empty()) {
        let _ = writeln!(out, "{line}");
    }
    match result {
        Ok(()) => 0,
        Err(die) => {
            let _ = out.flush();
            for line in &die.lines {
                let _ = writeln!(err, "ERROR: {line}");
            }
            die.code
        }
    }
}

/// `--KIND ID=PATH ...` as `[(ID, PATH)]` in order; a malformed or repeated
/// ID stops the screen.
fn kv(values: &[String], what: &str) -> Result<Vec<(String, String)>, Die> {
    let mut out: Vec<(String, String)> = Vec::new();
    for v in values {
        let (k, p) = v.split_once('=').unwrap_or((v, ""));
        if k.is_empty() || p.is_empty() || !v.contains('=') {
            return Err(Die::one(format!("--{what} takes ID=PATH, got '{v}'")));
        }
        if out.iter().any(|(o, _)| o == k) {
            return Err(Die::one(format!("--{what} names '{k}' twice")));
        }
        out.push((k.to_owned(), p.to_owned()));
    }
    Ok(out)
}

/// What the reads say of a partner's sex, against the pedigree's.
enum SexGate {
    /// Why it was not checked, no table or a BAM that is no whole genome: the
    /// label is taken on trust.
    Unchecked(String),
    /// The reads show the label's sex, and 46,XX or 46,XY.
    Agrees,
    /// Why X-linked transmission cannot be modelled for this partner.
    Unresolved(String),
}

/// The sample of every row of an indexcov ped: its `sample_id`, or `?` where
/// the file has no such column or cell. Lines end and count as empty as in
/// `SexCheck::read`, so both see the same rows.
fn ped_samples(path: &str) -> std::io::Result<Vec<String>> {
    let text = std::fs::read(path)?;
    let mut lines = og_io::Lines::new(&text[..], og_io::Utf8::Replace);
    let mut rows: Vec<String> = Vec::new();
    let mut line = String::new();
    while lines.read_line(&mut line)? {
        if !py_strip(&line).is_empty() {
            rows.push(line.trim_end_matches('\n').to_owned());
        }
    }
    let mut rows = rows.iter();
    let column = rows.next().and_then(|h| {
        h.split('\t')
            .position(|c| c.trim_start_matches('#') == "sample_id")
    });
    Ok(rows
        .map(|r| {
            column
                .and_then(|i| r.split('\t').nth(i))
                .map(py_strip)
                .filter(|n| !n.is_empty())
                .unwrap_or("?")
                .to_owned()
        })
        .collect())
}

/// Checks partner `s`'s pedigree sex `label` with step 33's table, else
/// step 16's indexcov ped. The karyotype is the one the report names from
/// the same table, by the same rule.
fn sex_gate(
    s: &str,
    label: Option<&str>,
    sample_qc: Option<&str>,
    sex_check: Option<&str>,
    said: &mut Vec<String>,
) -> Result<SexGate, Die> {
    use og_summary::collect::sections::{SampleQc, SexCheck, read_tsv};
    let Some(label) = label else {
        // No label: the X-linked lines already say transmission is unresolved.
        return Ok(SexGate::Agrees);
    };
    let (inferred, karyotype, source) = if let Some(p) = sample_qc {
        let qc = read_tsv(p)
            .and_then(|rows| SampleQc::read(p, &rows))
            .map_err(|e| Die::one(format!("--sample-qc {s}: {e}")))?;
        let inferred = qc
            .rows
            .get("inferred_sex")
            .and_then(|v| v.as_deref())
            .unwrap_or("unknown")
            .to_owned();
        (inferred, qc.karyotype, "step 33 (somalier)")
    } else if let Some(p) = sex_check {
        let c = SexCheck::read(p).map_err(|e| Die::one(format!("--sex-check {s}: {e}")))?;
        // The reader takes the last row, whatever its name (indexcov writes
        // the BAM's). With several samples that can be another person's sex.
        let names = ped_samples(p).map_err(|e| Die::one(format!("--sex-check {s}: {e}")))?;
        match names.as_slice() {
            [name] if name != s => said.push(format!(
                "WARNING: --sex-check {s}: {p} names its sample {name}, not {s}; check that it is \
                 the file of {s}"
            )),
            [_] => {}
            _ => {
                return Err(Die::one(format!(
                    "--sex-check {s}: {p} holds {} samples ({}); give a file of {s} alone",
                    names.len(),
                    names.join(", ")
                )));
            }
        }
        if !c.assessed {
            return Ok(SexGate::Unchecked(format!(
                "step 16 (indexcov) could not read it: {}",
                c.reason
            )));
        }
        (c.inferred_sex.to_owned(), c.karyotype, "step 16 (indexcov)")
    } else {
        return Ok(SexGate::Unchecked(
            "no step 33 sample QC table, --sample-qc, and no step 16 sex check, --sex-check"
                .to_owned(),
        ));
    };
    Ok(if let Some(k) = karyotype {
        SexGate::Unresolved(format!(
            "{source} reads {k} from {s}'s DNA, not 46,XX or 46,XY"
        ))
    } else if !matches!(inferred.as_str(), "male" | "female") {
        SexGate::Unresolved(format!(
            "{source} reads no XX or XY sex from {s}'s DNA ({inferred})"
        ))
    } else if inferred != label {
        SexGate::Unresolved(format!(
            "the pedigree says {label}, but {source} reads {inferred} from {s}'s DNA"
        ))
    } else {
        SexGate::Agrees
    })
}

/// The files of one couple, ready to write.
struct Written {
    base: String,
    table: String,
    partners: [String; 2],
    markdown: String,
}

fn run(a: &args::Args, said: &mut Vec<String>, err: &mut dyn Write) -> Result<(), Die> {
    let req = |k: &str| a.one(k).unwrap_or_default();
    let pedigree = req("--pedigree");
    let (rows, errors) = og_pedigree::read_pedigree(pedigree)?;
    let mut declared = HashMap::new();
    for v in a.many("--declared-sex") {
        let Some((k, s)) = v.split_once('=').filter(|(k, _)| !k.is_empty()) else {
            return Err(Die::one(format!("--declared-sex takes ID=SEX, got '{v}'")));
        };
        if !matches!(s, "male" | "female" | "") {
            return Err(Die::one(format!(
                "--declared-sex {v}: invalid choice: '{s}' (choose from 'male', 'female', '')"
            )));
        }
        if declared.insert(k.to_owned(), s.to_owned()).is_some() {
            return Err(Die::one(format!("--declared-sex names '{k}' twice")));
        }
    }
    let (members, more) = og_pedigree::build_members(&rows, &declared, pedigree, "the samplesheet");
    if !errors.is_empty() || !more.is_empty() {
        return Err(Die::new(errors.into_iter().chain(more).collect()));
    }
    let mut strangers: Vec<&String> = declared.keys().collect();
    strangers.retain(|k| !members.contains_key(*k));
    strangers.sort();
    for k in strangers {
        let family: Vec<&str> = members.keys().map(String::as_str).collect();
        let _ = writeln!(
            err,
            "WARNING: --declared-sex {k}: '{k}' is not in the pedigree, so its sex is not used; the family is {}",
            family.join(", ")
        );
    }
    let sexes: HashMap<String, Option<String>> = members
        .iter()
        .map(|(s, m)| (s.clone(), m.sex.clone()))
        .collect();
    let couples: BTreeSet<(String, String)> = members
        .iter()
        .filter_map(|(s, m)| {
            let p = m.partner.as_ref()?;
            Some(if s <= p {
                (s.clone(), p.clone())
            } else {
                (p.clone(), s.clone())
            })
        })
        .collect();
    if couples.is_empty() {
        return Err(Die {
            lines: vec![format!(
                "{pedigree} marks no two people as partners (the partner column): there is no couple to screen."
            )],
            code: 1,
        });
    }
    // couple_<x>_<y> must name one couple: with "_" in the ids, A and B_C
    // and A_B and C would write the same files.
    let mut names: HashMap<String, &(String, String)> = HashMap::new();
    for c in &couples {
        if let Some(o) = names.insert(format!("couple_{}_{}", c.0, c.1), c) {
            return Err(Die::one(format!(
                "{pedigree}: the couples {} + {} and {} + {} would both write couple_{}_{}.tsv: rename a sample",
                o.0, o.1, c.0, c.1, c.0, c.1
            )));
        }
    }
    for (a, b) in &couples {
        for sample in [a, b] {
            let name = format!("{sample}_couple_carrier");
            if names.contains_key(&name) {
                return Err(Die::one(format!(
                    "{pedigree}: a pair report and {sample}'s partner copy would both write {name}.tsv"
                )));
            }
        }
    }
    let out_dir = req("--out-dir");
    if discard_reports(Path::new(out_dir), &couples)? {
        said.push(format!(
            "Discarded previous couple carrier reports in {out_dir} before screening."
        ));
    }
    let list = CarrierList::read(req("--genes"))?;
    let index = GeneIndex::new(&list);
    let mut inputs: HashMap<&str, Vec<(String, String)>> = HashMap::new();
    for what in INPUTS {
        inputs.insert(what, kv(a.many(&format!("--{what}")), what)?);
    }
    for what in INPUTS {
        for (k, p) in &inputs[what] {
            if !members.contains_key(k) {
                return Err(Die::one(format!(
                    "--{what} {k}: '{k}' is not in the pedigree"
                )));
            }
            if what != "smn1-marker" && !Path::new(p).is_file() {
                return Err(Die::one(format!("--{what} {k}: no file {p}")));
            }
        }
    }
    let of = |what: &str, s: &str| -> Option<&str> {
        inputs[what]
            .iter()
            .find(|(k, _)| k == s)
            .map(|(_, p)| p.as_str())
    };
    let exons = a.one("--exons").map(Exons::read).transpose()?;
    let mut benign = None;
    let mut common = "not filtered, no benign SV set was given (AnnotSV's annotations, step 05): a deletion many \
                      people carry can show as a finding"
        .to_owned();
    if let Some(p) = a.one("--benign-sv") {
        if !Path::new(p).is_file() {
            return Err(Die::one(format!("--benign-sv: no file {p}")));
        }
        let b = Benign::read(p)?;
        if b.count > 0 {
            common = format!(
                "a deletion matching one of 1% or more in AnnotSV's benign set ({} record{}, {}% reciprocal \
                 overlap) is set aside",
                b.count,
                if b.count == 1 { "" } else { "s" },
                findings::COMMON_OVERLAP_PERCENT
            );
            benign = Some(b);
        } else {
            common = "not filtered, the benign SV set holds no deletion of 1% or more".to_owned();
        }
    }
    let par = Pars::read(a.one("--par-bed"))?;
    let relationships = match (a.one("--relationships"), a.one("--members")) {
        (Some(table), Some(of_run)) => {
            for (k, p) in [("--relationships", table), ("--members", of_run)] {
                if !Path::new(p).is_file() {
                    return Err(Die::one(format!("{k}: no file {p}")));
                }
            }
            Relationships::read(table, of_run)?
        }
        (None, None) => Relationships::none(),
        _ => {
            return Err(Die::one(
                "--relationships and --members go together: members.tsv says which run the table is of",
            ));
        }
    };
    let mut kinship = Kinship::new(&members);
    std::fs::create_dir_all(out_dir)
        .map_err(|e| Die::one(format!("cannot create {out_dir}: {e}")))?;
    let mut done: Vec<Written> = Vec::new();
    // What stdout says, line by line, for each couple once it is written.
    let mut lines_of: Vec<Vec<String>> = Vec::new();
    for (x, y) in &couples {
        let lack: Vec<&str> = [x, y]
            .into_iter()
            .filter(|s| of("clinvar", s).is_none())
            .map(String::as_str)
            .collect();
        if !lack.is_empty() {
            said.push(format!(
                "{x} and {y}: not screened, {} {} no ClinVar screen (step 06's <sample>_clinvar_hits.vcf)",
                lack.join(" and "),
                if lack.len() == 1 { "has" } else { "have" }
            ));
            continue;
        }
        let mut found: HashMap<String, Vec<Finding>> = HashMap::new();
        let mut assessed: HashMap<String, Assessed> = HashMap::new();
        let mut gaps: Vec<String> = Vec::new();
        let mut intermediate: Vec<(String, bool)> = Vec::new();
        let related = relationships.couple(x, y, declared_degree(&mut kinship, x, y));
        gaps.extend(related.gap);
        let mut fxn_gaps: HashMap<String, String> = HashMap::new();
        let mut cn_lines: Vec<String> = Vec::new();
        let mut ivs: HashMap<String, Intervals> = HashMap::new();
        // Partners whose ClinVar screen read genotyping array data.
        let mut array: HashSet<String> = HashSet::new();
        // The partners read at two SMN1 copies, with their g.27134T>G marker.
        let mut two_smn1: HashMap<String, String> = HashMap::new();
        let mut unresolved: HashMap<String, String> = HashMap::new();
        for s in [x, y] {
            let label = sexes.get(s).and_then(|v| v.as_deref());
            let sex = match sex_gate(s, label, of("sample-qc", s), of("sex-check", s), said)? {
                SexGate::Agrees => label,
                SexGate::Unchecked(why) => {
                    gaps.push(format!(
                        "Genetic sex of {s}: not checked ({why}): the X-linked lines take the pedigree's sex on trust."
                    ));
                    label
                }
                SexGate::Unresolved(why) => {
                    gaps.push(format!(
                        "X-linked transmission from {s}: unresolved, {why}. Check for a sample swap or a \
                         sex-chromosome difference before reading any X-linked line."
                    ));
                    unresolved.insert(s.clone(), why);
                    None
                }
            };
            if let Some(p) = of("cn-intervals", s) {
                let iv = cn::read_intervals(p)?;
                let dels = of("cnvpytor", s).map(cn::cnvpytor_deletions).transpose()?;
                let conflict = unresolved.get(s).map(String::as_str);
                cn_lines.extend(cn::lines(s, sex, conflict, &iv, dels.as_ref())?);
                if let Some(why) = conflict {
                    gaps.push(format!(
                        "AZF regions of {s}: not assessed, because the genetic sex is unresolved: {why}."
                    ));
                } else if !matches!(sex, Some("male" | "female")) {
                    gaps.push(format!(
                        "AZF regions of {s}: not assessed, because neither the pedigree nor the \
                         samplesheet gives a sex."
                    ));
                }
                ivs.insert(s.clone(), iv);
            } else if !inputs["cn-intervals"].is_empty() {
                gaps.push(format!(
                    "Carrier deletion alleles of {s}: no interval table (step 35)."
                ));
            }
            // Step 06's cDNA read check: a flagged hit stays a finding,
            // marked low-confidence and kept out of the transmission model. A
            // hit it did not check keeps its chance, worded as conditional.
            let checks = of("cdna", s).map_or_else(findings::CdnaCheck::missing, |p| {
                findings::CdnaCheck::read(p)
            });
            let cv = findings::clinvar(
                of("clinvar", s).unwrap_or_default(),
                s,
                &list,
                sex,
                &par,
                &checks,
            )?;
            let mut f = cv.findings;
            // Flagged hits among the findings and among those set aside.
            let cdna_marked = f
                .iter()
                .filter(|x| x.text.contains(findings::CDNA_FLAG))
                .count()
                + cv.aside
                    .iter()
                    .filter(|x| x.contains(findings::CDNA_FLAG))
                    .count();
            if cdna_marked > 0 {
                gaps.push(format!(
                    "ClinVar hits of {s}: {cdna_marked} flagged by step 06's cDNA read check (possible cDNA/transgene contamination); they are shown but not used for a chance for a child until their reads are checked."
                ));
            }
            let unchecked = prose::unchecked_hits(f.iter());
            if let Some((n, why)) = &unchecked {
                gaps.push(format!(
                    "ClinVar hits of {s}: {n} not checked by step 06's cDNA read check ({why}); a chance for a child from {} holds only if the variant is confirmed.",
                    if *n == 1 { "it" } else { "them" }
                ));
            }
            let low = f.iter().filter(|x| x.hypomorph.is_none() && x.low).count();
            let mut info = Assessed {
                clinvar: format!(
                    "{} / {}{}{}",
                    f.iter().filter(|x| x.hypomorph.is_none()).count(),
                    cv.total,
                    if low > 0 {
                        format!(" ({low} low-confidence)")
                    } else {
                        String::new()
                    },
                    unchecked
                        .as_ref()
                        .map_or_else(String::new, |(n, _)| format!(
                            " ({n} without a cDNA read check)"
                        ))
                ),
                ..Assessed::default()
            };
            if cv.array {
                // An array tests only its preselected sites, so a gene with
                // no hit is untested, not negative.
                info.clinvar += " (genotyping array: its preselected sites only)";
                gaps.push(format!(
                    "ClinVar screen of {s}: genotyping array data. Only the array's preselected sites were \
                     tested, so no finding in a gene is not a negative carrier result for {s}."
                ));
                array.insert(s.clone());
            }
            for note in &cv.aside {
                gaps.push(format!(
                    "Set aside for {s}, not a carrier finding on its own: {note}."
                ));
            }
            match (of("delly", s), &exons) {
                (None, _) => {
                    info.delly = "not assessed (no Delly calls, step 19)".to_owned();
                    gaps.push(format!("Deletions of {s}: no Delly calls (step 19)."));
                }
                (Some(_), None) => {
                    info.delly = "not assessed (no exon list)".to_owned();
                    gaps.push(format!(
                        "Deletions of {s}: Delly ran, but without the GENCODE exon list a deletion cannot be \
                         placed on exons."
                    ));
                }
                (Some(_), Some(exons)) if !exons.has_gene_names() => {
                    info.delly = "not assessed (exon BED lacks gene names)".to_owned();
                    gaps.push(format!("Deletions of {s}: supply a BED with coding-transcript exon gene names in column four."));
                }
                (Some(p), Some(exons)) => {
                    let (d, skip) =
                        findings::delly(p, s, &index, exons, sex, &par, benign.as_ref())?;
                    info.delly = if exons.has_unnamed {
                        gaps.push(format!(
                            "Deletions of {s}: exons with missing gene names are unassessed."
                        ));
                        format!(
                            "{} over named exons; exons with missing gene names are unassessed",
                            d.len()
                        )
                    } else {
                        format!("{} over exons of listed genes", d.len())
                    };
                    if skip.short > 0 {
                        info.delly +=
                            &format!("; {} shorter than {SV_MIN_SIZE} bp set aside", skip.short);
                    }
                    if skip.no_loss > 0 {
                        info.delly += &format!(
                            "; {} longer than {DEPTH_MIN} bp set aside, read depth does not confirm the loss",
                            skip.no_loss
                        );
                    }
                    if skip.common > 0 {
                        let genes: Vec<&str> =
                            skip.common_genes.iter().map(String::as_str).collect();
                        info.delly += &format!(
                            "; {} set aside as common deletions ({})",
                            skip.common,
                            genes.join(", ")
                        );
                    }
                    if skip.intron > 0 {
                        info.delly += &format!(
                            "; {} matching one intron exactly, flagged as a possible processed-pseudogene or cDNA artefact",
                            skip.intron
                        );
                    }
                    if benign.is_none() {
                        gaps.push(format!("Common deletions of {s}: {common}."));
                    }
                    f.extend(d);
                }
            }
            if let Some(p) = of("smn", s) {
                let (m, txt, two, smn_read) = findings::smn(p, &list)?;
                let marker_state =
                    of("smn1-marker", s).map(|mp| findings::check_smn1_marker(mp, p, &smn_read));
                match marker_state {
                    Some(findings::Smn1Marker::Mismatch(reason)) => {
                        let note = format!("SMN1 needs confirmation ({reason}; rerun step 35)");
                        gaps.push(format!(
                            "SMN1 copy number of {s}: needs confirmation ({reason}; rerun step 35)."
                        ));
                        info.smn = note;
                    }
                    Some(findings::Smn1Marker::Unreadable(reason)) => {
                        if m.is_empty()
                            && (txt.contains("not resolved")
                                || txt.contains("not assessed")
                                || txt.contains("no row"))
                        {
                            gaps.push(format!("SMN1 copy number of {s}: {txt}."));
                        }
                        let marker = format!(
                            "g.27134T>G marker not assessed (marker table could not be read: {reason})"
                        );
                        gaps.push(format!(
                            "SMN1 g.27134T>G marker of {s}: marker table could not be read ({reason})."
                        ));
                        info.smn = format!("{txt}; {marker}");
                        if two {
                            two_smn1.insert(s.clone(), marker);
                        }
                        f.extend(m);
                    }
                    other => {
                        if m.is_empty()
                            && (txt.contains("not resolved")
                                || txt.contains("not assessed")
                                || txt.contains("no row"))
                        {
                            gaps.push(format!("SMN1 copy number of {s}: {txt}."));
                        }
                        info.smn = txt;
                        if two {
                            let marker = match other {
                                Some(findings::Smn1Marker::Ok(mk)) => {
                                    format!("g.27134T>G marker {mk}")
                                }
                                _ => "g.27134T>G marker not assessed (step 35's marker table was not passed, \
                                      --smn1-marker)"
                                    .to_owned(),
                            };
                            info.smn = format!("{}; {marker}", info.smn);
                            two_smn1.insert(s.clone(), marker);
                        }
                        f.extend(m);
                    }
                }
            } else {
                info.smn = "not assessed (no Parascopy, step 35)".to_owned();
                gaps.push(format!("SMN1 copy number of {s}: no Parascopy (step 35)."));
            }
            if let Some(p) = of("cyp21a2", s) {
                let c = findings::cyp21a2(p, &list)?;
                f.extend(c.findings);
                if let Some(gap) = c.gap {
                    gaps.push(format!("CYP21A2 deletion and conversions of {s}: {gap}."));
                }
            } else {
                gaps.push(format!(
                    "CYP21A2 deletion and conversions of {s}: step 35's CYP21A2 table was not passed to the \
                     couple screen (--cyp21a2)."
                ));
            }
            if let Some(p) = of("eh", s) {
                let findings::Repeats {
                    findings: r,
                    intermediate: middle,
                    missing,
                } = findings::repeats(p, s, &list)?;
                // An allele the interval places in the expanded range on a
                // passing call counts also beside an unresolved copy; the
                // finding stays unresolved, unmodelled.
                let expanded = r.iter().filter(|f| f.repeat_expanded > 0).count();
                let unresolved = r.iter().filter(|f| f.low).count();
                if middle.is_empty() {
                    info.eh = if unresolved == 0 {
                        format!("{expanded} expanded")
                    } else {
                        format!("{expanded} expanded, {unresolved} unresolved")
                    };
                } else {
                    let fmr1_exp = r
                        .iter()
                        .filter(|f| f.gene == "FMR1" && f.repeat_expanded > 0)
                        .count();
                    let fxn_exp = r
                        .iter()
                        .filter(|f| f.gene == "FXN" && f.repeat_expanded > 0)
                        .count();
                    let exp = format!(
                        "{expanded} expanded ({fmr1_exp} FMR1 at 55 CGG or more, {fxn_exp} FXN at 66 GAA or more)"
                    );
                    let mid_note = if middle.iter().any(|m| m.confirmed) {
                        "FMR1 in the intermediate range (45–54 CGG), not counted"
                    } else {
                        "FMR1 possibly in the intermediate range (45–54 CGG), not counted"
                    };
                    info.eh = if unresolved == 0 {
                        format!("{exp}; {mid_note}")
                    } else {
                        format!("{exp}, {unresolved} unresolved; {mid_note}")
                    };
                }
                if missing.contains(&"FXN") {
                    fxn_gaps.insert(
                        s.clone(),
                        "no FXN record in the ExpansionHunter VCF (step 09)".to_owned(),
                    );
                }
                if !missing.is_empty() {
                    let why = |loci: &str| {
                        format!("no {loci} record in the ExpansionHunter VCF, step 09")
                    };
                    if missing.contains(&"FMR1") {
                        info.fmr1 = format!("not assessed ({})", why("FMR1"));
                    }
                    let listed = ["FMR1", "FXN"].iter().filter(|l| list.contains(l)).count();
                    let none_read = missing.len() == listed;
                    let record = why(&missing.join(" or "));
                    if none_read {
                        info.eh = format!("not assessed ({record})");
                    } else {
                        let _ = write!(info.eh, "; {} not assessed ({record})", missing[0]);
                    }
                    gaps.push(format!(
                        "{} repeats of {s}: no {} record in the ExpansionHunter VCF (step 09).",
                        missing.join(" and "),
                        missing.join(" or ")
                    ));
                }
                intermediate.extend(
                    middle
                        .iter()
                        .map(|m| (prose::fmr1_intermediate(s, sex, &m.text), m.confirmed)),
                );
                f.extend(r);
            } else {
                info.eh = "not assessed (no ExpansionHunter, step 09)".to_owned();
                info.fmr1.clone_from(&info.eh);
                fxn_gaps.insert(s.clone(), "no ExpansionHunter (step 09)".to_owned());
                gaps.push(format!(
                    "FMR1 and FXN repeats of {s}: no ExpansionHunter (step 09)."
                ));
            }
            found.insert(s.clone(), f);
            assessed.insert(s.clone(), info);
        }
        let mut rows = prose::screen_couple(x, y, &sexes, &unresolved, &found, &list);
        for r in &mut rows {
            if r.outcome != Outcome::OnePartner {
                continue;
            }
            let other = if r.findings_a == "." {
                &r.partner_a
            } else if r.findings_b == "." {
                &r.partner_b
            } else {
                continue;
            };
            if array.contains(other) {
                r.explanation = format!(
                    "{} {other}'s ClinVar screen read genotyping array data: only the array's preselected \
                     sites were tested, so {other}'s carrier status in this gene is unknown.",
                    r.explanation
                );
            }
        }
        // One partner with an SMN1 finding, the other read at two copies:
        // copy number alone cannot exclude a silent (2+0) carrier.
        for r in rows
            .iter_mut()
            .filter(|r| r.gene == "SMN1" && r.outcome == Outcome::OnePartner)
        {
            let other = if r.findings_a == "." { x } else { y };
            if let Some(marker) = two_smn1.get(other) {
                r.explanation.push_str(&format!(
                    " {other}'s two SMN1 copies were read by copy number only: a silent carrier (both copies on \
                     one chromosome, 2+0) is not excluded. {other}'s {marker}; step 35 reads that site on SMN1 and \
                     SMN2 together, so the marker neither proves nor rules out 2+0, and what it means depends on \
                     ancestry. A clinical SMN1 carrier test of {other} answers it."
                ));
            }
        }
        // A partner with no FXN estimate may carry an expansion this screen
        // did not see, so a one-partner FXN row says so in every partner's copy.
        let partial = prose::note_partner_gaps(&mut rows, "FXN", &fxn_gaps);
        let shared_cn = cn::shared(x, y, &ivs, &found, &list);
        let base = Path::new(out_dir)
            .join(format!("couple_{x}_{y}"))
            .to_string_lossy()
            .into_owned();
        let markdown = Report {
            a: x,
            b: y,
            sexes: &sexes,
            rows: &rows,
            assessed: &assessed,
            gaps: &gaps,
            genes: list.len(),
            common: &common,
            cn: &cn_lines,
            shared_cn: &shared_cn,
            fmr1_intermediate: &intermediate,
            ancestry: related.note.as_deref(),
            relatedness: related.measured.as_ref(),
        }
        .markdown();
        let count = |k: Outcome| rows.iter().filter(|r| r.outcome == k).count();
        let shared = count(Outcome::Shared);
        // A one-partner row whose other partner was not fully assessed is not
        // a "one partner only" result: it is counted and named on its own.
        let partial_one = rows
            .iter()
            .filter(|r| {
                r.outcome == Outcome::OnePartner && r.risk.ends_with(ONE_PARTNER_NOT_ASSESSED)
            })
            .count();
        let only = count(Outcome::OnePartner) - partial_one;
        let mut head = format!(
            "{x} and {y}: {shared} shared gene{}, {} X-linked, {only} with one partner only",
            if shared == 1 { "" } else { "s" },
            count(Outcome::XLinked),
        );
        if partial_one > 0 {
            head += &format!(", {partial_one} with one partner and the other not fully assessed");
        }
        match count(Outcome::Unresolved) {
            0 => {}
            n => head += &format!(", {n} unresolved"),
        }
        let mut lines = vec![format!("{head} ({base}.tsv)")];
        lines.extend([x, y].into_iter().filter_map(|s| {
            unresolved
                .get(s)
                .map(|why| format!("  WARNING: X-linked transmission from {s} unresolved: {why}"))
        }));
        // Each unresolved gene by name, and each gap by gene and partner.
        lines.extend(
            rows.iter()
                .filter(|r| r.outcome == Outcome::Unresolved)
                .map(|r| {
                    format!(
                        "  unresolved, not counted as a change: {} ({})",
                        r.gene, r.condition
                    )
                }),
        );
        lines.extend(
            partial
                .iter()
                .map(|l| format!("  the other partner not fully assessed: {l}")),
        );
        lines.extend(
            rows.iter()
                .filter(|r| r.outcome == Outcome::Shared)
                .map(|r| format!("  shared: {} ({}): {}", r.gene, r.condition, r.risk)),
        );
        lines.extend(shared_cn.iter().map(|x| {
            let what = if x.held {
                "for clinical review"
            } else {
                "possibly shared"
            };
            format!("  {what}, from read depth: {}", x.label)
        }));
        // A placeholder keeps "not screened" lines in their place.
        said.push(String::new());
        lines_of.push(lines);
        done.push(Written {
            base,
            table: prose::table(&rows),
            partners: [x.clone(), y.clone()],
            markdown,
        });
    }
    if done.is_empty() {
        return Err(Die {
            lines: vec![
                "no couple of the pedigree has a ClinVar screen for both partners: run step 06 for each".to_owned(),
            ],
            code: 1,
        });
    }
    // Every couple is computed: now write them all, then say so.
    for w in &done {
        write(&format!("{}.tsv", w.base), &w.table)?;
        for s in &w.partners {
            let p = Path::new(out_dir).join(format!("{s}_couple_carrier.tsv"));
            write(&p.to_string_lossy(), &w.table)?;
        }
        write(&format!("{}.md", w.base), &w.markdown)?;
    }
    let mut each = lines_of.into_iter();
    let mut full = Vec::new();
    for line in said.drain(..) {
        if line.is_empty() {
            full.extend(each.next().unwrap_or_default());
        } else {
            full.push(line);
        }
    }
    *said = full;
    Ok(())
}

/// An input failure must leave no previous report that a reader could use
/// as the result of this screen.
fn discard_reports(out_dir: &Path, couples: &BTreeSet<(String, String)>) -> Result<bool, Die> {
    let mut removed = false;
    let mut errors = Vec::new();
    for (a, b) in couples {
        let tsv = out_dir.join(format!("couple_{a}_{b}.tsv"));
        let md = tsv.with_extension("md");
        let prior_errors = errors.len();
        let mut saved_pair = false;
        let mut discard = Vec::new();
        let mut discard_md = !a.contains('_') && !b.contains('_');
        // Either underscore can make the same filename name another pair.
        // Resolve both outputs together, including a header-only TSV.
        if discard_md {
            discard.push(tsv);
        } else {
            match previous_pair(&tsv, &md) {
                Ok(Some((left, right))) if &left == a && &right == b => {
                    saved_pair = true;
                    discard_md = true;
                    discard.push(tsv);
                }
                Ok(Some(_)) => errors.push(format!("{} belongs to another couple", tsv.display())),
                Ok(None) => {}
                Err(e) => errors.push(format!(
                    "cannot verify previous report {}: {e}",
                    tsv.display()
                )),
            }
        }
        for sample in [a, b] {
            let path = out_dir.join(format!("{sample}_couple_carrier.tsv"));
            if !sample.starts_with("couple_") {
                discard.push(path);
                continue;
            }
            match owns_partner_copy(&path, sample, saved_pair) {
                Ok(true) => discard.push(path),
                Ok(false) => errors.push(format!("{} belongs to another couple", path.display())),
                Err(e) => errors.push(format!(
                    "cannot verify previous report {}: {e}",
                    path.display()
                )),
            }
        }
        for path in discard.iter().chain(discard_md.then_some(&md)) {
            // Keep the pair heading for ownership verification on retry.
            if path == &md && saved_pair && errors.len() != prior_errors {
                continue;
            }
            match std::fs::remove_file(path) {
                Ok(()) => removed = true,
                Err(e) if e.kind() == io::ErrorKind::NotFound => {}
                Err(e) => errors.push(format!(
                    "cannot discard previous report {}: {e}",
                    path.display()
                )),
            }
        }
    }
    if errors.is_empty() {
        Ok(removed)
    } else {
        Err(Die::new(errors))
    }
}

/// A pair's Markdown heading identifies it even if the TSV has no findings.
fn previous_pair(tsv: &Path, md: &Path) -> io::Result<Option<(String, String)>> {
    let table = if tsv.try_exists()? {
        report_partners(tsv)?
    } else {
        None
    };
    let heading = if md.try_exists()? {
        let heading = BufReader::new(std::fs::File::open(md)?)
            .lines()
            .next()
            .transpose()?
            .and_then(|line| {
                let (a, b) = line
                    .strip_prefix("# Couple carrier screen: ")?
                    .split_once(" and ")?;
                (!a.is_empty() && !b.is_empty()).then(|| (a.to_owned(), b.to_owned()))
            });
        if heading.is_none() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "missing couple report heading",
            ));
        }
        heading
    } else {
        None
    };
    if table.is_some() && heading.is_some() && table != heading {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "pair reports disagree about ownership",
        ));
    }
    let owner = heading.or(table);
    if owner.is_none() && tsv.try_exists()? {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "header-only TSV has no pair report heading",
        ));
    }
    Ok(owner)
}

fn owns_partner_copy(path: &Path, sample: &str, saved_pair: bool) -> io::Result<bool> {
    if !path.try_exists()? {
        return Ok(true);
    }
    // A Markdown report at this basename makes the TSV a pair report,
    // even when the pair has no findings.
    if path.with_extension("md").try_exists()? {
        return Ok(false);
    }
    match report_partners(path)? {
        Some((left, right)) => Ok(sample == left || sample == right),
        None if saved_pair => Ok(true),
        None => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "header-only TSV has no pair report heading",
        )),
    }
}

/// Pair reports and partner copies share a TSV layout. A data row, if
/// present, identifies who the report covers.
fn report_partners(path: &Path) -> io::Result<Option<(String, String)>> {
    let invalid = || io::Error::new(io::ErrorKind::InvalidData, "missing report partner columns");
    let mut lines = BufReader::new(std::fs::File::open(path)?).lines();
    let header = lines.next().transpose()?.ok_or_else(invalid)?;
    let column = |name| header.split('\t').position(|column| column == name);
    let (Some(a), Some(b)) = (column("partner_a"), column("partner_b")) else {
        return Err(invalid());
    };
    let Some(row) = lines.next().transpose()? else {
        return Ok(None);
    };
    let fields: Vec<_> = row.split('\t').collect();
    let (left, right) = fields
        .get(a)
        .zip(fields.get(b))
        .filter(|(left, right)| !left.is_empty() && !right.is_empty())
        .ok_or_else(invalid)?;
    Ok(Some(((*left).to_owned(), (*right).to_owned())))
}

/// Writes `text` to `path` through a temporary file renamed into place.
fn write(path: &str, text: &str) -> Result<(), Die> {
    og_io::write_atomic(path, text.as_bytes())
        .map_err(|e| Die::one(format!("cannot write {path}: {e}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Step 16's `unknown` has two meanings. A whole genome that fits neither
    /// sex leaves the X-linked lines unresolved. A slice was not checked, so
    /// the pedigree's sex stands, whatever goleft's own sex column says.
    #[test]
    fn a_slice_is_not_checked_and_a_whole_genome_of_neither_sex_is_unresolved() {
        const WGS: &str = "312\t205\t174820";
        const SLICE: &str = "10\t5\t900";
        let dir = std::env::temp_dir().join(format!("og-couple-sex-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let ped = dir.join("S.ped");
        let gate = |code: &str, cn: &str, bins: &str, label: &str| {
            std::fs::write(
                &ped,
                format!(
                    "#family_id\tsample_id\tsex\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.in\nF\tS\t{code}\t{cn}\t{bins}\n"
                ),
            )
            .unwrap();
            match sex_gate("S", Some(label), None, ped.to_str(), &mut Vec::new()) {
                Ok(SexGate::Agrees) => "agrees".to_owned(),
                Ok(SexGate::Unchecked(why)) => format!("unchecked: {why}"),
                Ok(SexGate::Unresolved(why)) => format!("unresolved: {why}"),
                Err(_) => panic!("{code} {cn} {bins}"),
            }
        };
        for (code, cn, label) in [("1", "1.0\t1.0", "male"), ("2", "2.0\t0.0", "female")] {
            assert_eq!(gate(code, cn, WGS, label), "agrees");
        }
        for (code, label) in [("1", "male"), ("1", "female"), ("2", "female")] {
            let said = gate(code, "1.0\t1.0", SLICE, label);
            assert!(
                said.starts_with(
                    "unchecked: step 16 (indexcov) could not read it: the BAM is not a whole genome"
                ),
                "{said}"
            );
        }
        for (code, cn, label, part) in [
            ("1", "1.0\t0.0", "male", "45,X"),
            ("2", "2.0\t1.0", "female", "47,XXY"),
            ("2", "1.5\t0.0", "female", "no XX or XY sex"),
            ("2", "2.0\t0.0", "male", "unresolved"),
        ] {
            let said = gate(code, cn, WGS, label);
            assert!(
                said.starts_with("unresolved: ") && said.contains(part),
                "{said}"
            );
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
