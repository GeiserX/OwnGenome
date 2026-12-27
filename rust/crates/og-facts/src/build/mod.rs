//! The facts document of one finished sample folder, from its stable
//! contract files (docs/output-contract.md): `summary.json`, the ClinVar hits
//! table, PharmCAT's report, and the calls VCF, gVCF and chip site list it
//! lists by hash. The run's samplesheet gives the paths of the files it
//! started from (`inputs`).
//!
//! What goes in, and how each field is decided, is in docs/ownhealth.md. In
//! short: the ClinVar P/LP hits (as `acmg_sf`, `carrier` or
//! `monogenic_pathogenic`), the structural and copy-number findings of the
//! same genes (`structural_facts`), the PGx calls with their CPIC and DPWG guidance,
//! the drug-relevant HLA alleles, the polygenic scores, APOE and Lp(a). A
//! section the run did not produce adds no fact; the coverage map says
//! `not_assessed` for what it would have covered.

use std::collections::HashSet;
use std::io::Read;
use std::path::Path;

use og_summary::callability::load_summary;
pub use og_summary::collect::model::State;
pub use og_summary::collect::post::NOT_ASSESSED;
use pycompat::json::{self, Value};

use crate::panels::{Panels, Site};
use crate::rules::{clean_text, hex};
use crate::vrs::{self, Bases};
use og_summary::secondary_findings;

mod apoe_lpa;
mod clinvar;
mod coverage;
mod hla;
mod inputs;
mod pgx;
mod prs;
mod structural;

use apoe_lpa::{apoe_fact, lpa_fact};
use clinvar::clinvar_facts;
pub use coverage::{
    Basis, CalledScope, GapReason, GeneAssessment, GeneScreen, UnreadExon, gene_assessment,
    unread_exon,
};
use coverage::{clinvar_scope_note, coverage};
use hla::hla_facts;
pub use inputs::Source;
pub use pgx::pgx_call_state;
use pgx::pgx_facts;
use prs::prs_facts;
use structural::{SvCoverage, structural_facts};

/// The genome the calls were made on, read for VRS normalisation.
pub trait Genome {
    /// The bases `[beg, end)` of `chrom`, 0-based.
    fn get(&mut self, chrom: &str, beg: u64, end: u64) -> Result<Vec<u8>, String>;
}

/// One chromosome of a [`Genome`] as VRS reads it.
struct On<'a> {
    genome: &'a mut dyn Genome,
    chrom: &'a str,
    len: u64,
}

impl Bases for On<'_> {
    fn chrom_len(&self) -> u64 {
        self.len
    }
    fn get(&mut self, beg: u64, end: u64) -> Result<Vec<u8>, String> {
        let mut b = self.genome.get(self.chrom, beg, end)?;
        b.make_ascii_uppercase();
        Ok(b)
    }
}

/// The document and what was left out of it, one line each.
pub struct Built {
    pub doc: Value,
    pub warnings: Vec<String>,
}

/// The ACMG SF version the rules of `assets/acmg_sf.tsv` follow.
pub const ACMG_SF: &str = "acmg_sf_v3.3";

fn s(text: &str) -> Value {
    Value::Str(text.to_owned())
}

fn obj<const N: usize>(pairs: [(&str, Value); N]) -> Value {
    Value::Object(pairs.into_iter().map(|(k, v)| (k.to_owned(), v)).collect())
}

/// Sets `key` on an object.
fn put(o: &mut Value, key: &str, v: Value) {
    if let Value::Object(m) = o {
        m.insert(key.to_owned(), v);
    }
}

fn get<'a>(v: &'a Value, path: &[&str]) -> Option<&'a Value> {
    path.iter().try_fold(v, |v, k| match v {
        Value::Object(m) => m.get(*k),
        _ => None,
    })
}

fn text<'a>(v: &'a Value, path: &[&str]) -> Option<&'a str> {
    match get(v, path) {
        Some(Value::Str(t)) => Some(t),
        _ => None,
    }
}

/// A number, also from a string ("76.9" in the PRS table).
fn number(v: Option<&Value>) -> Option<f64> {
    match v {
        Some(Value::Int(n)) => Some(*n as f64),
        Some(Value::Float(x)) if x.is_finite() => Some(*x),
        Some(Value::Str(t)) => t.trim().parse().ok().filter(|x: &f64| x.is_finite()),
        _ => None,
    }
}

fn int(v: Option<&Value>) -> Option<i128> {
    match v {
        Some(Value::Int(n)) => Some(*n),
        Some(Value::Str(t)) => t.trim().parse().ok(),
        _ => None,
    }
}

fn list<'a>(v: &'a Value, path: &[&str]) -> &'a [Value] {
    match get(v, path) {
        Some(Value::Array(a)) => a,
        _ => &[],
    }
}

/// Unknown states from a newer writer cannot license a finding.
pub fn state(summary: &Value, name: &str) -> State {
    match text(summary, &["sections", name, "state"]) {
        Some("ok") => State::Ok,
        Some("stale") => State::Stale,
        Some("failed") => State::Failed,
        Some("missing") | None => State::Missing,
        Some(_) => State::Unreadable,
    }
}

fn section<'a>(summary: &'a Value, name: &str) -> Option<&'a Value> {
    match state(summary, name) {
        State::Ok => {
            get(summary, &["sections", name, "data"]).filter(|v| matches!(v, Value::Object(_)))
        }
        State::Stale | State::Failed | State::Missing | State::Unreadable => None,
    }
}

/// v1 has a closed reason vocabulary. Preserve the specific gap in the note.
fn missing(summary: &Value, key: &str, fallback: &str) -> (&'static str, String) {
    match state(summary, key) {
        State::Unreadable => (
            "other",
            format!(
                "unreadable: the {key} result could not be read. See the {key} section of the report for the file and error."
            ),
        ),
        State::Stale | State::Failed | State::Missing | State::Ok => {
            ("not_run", fallback.to_owned())
        }
    }
}

/// Whether an `ok` section read a file of an earlier run whose name ends in
/// `end`. Such a file never raises the trust in a fact and gives none of its
/// values; a warning it holds stays.
fn has_older(summary: &Value, name: &str, end: &str) -> bool {
    list(summary, &["sections", name, "older_files"])
        .iter()
        .any(|f| text(f, &["file"]).is_some_and(|file| file.ends_with(end)))
}

/// Why no PharmCAT result is exported, when its report is from an earlier run.
/// Step 27 can have read that report again since, so its own table is new.
fn old_report(summary: &Value) -> Option<&'static str> {
    (get(summary, &["sections", "pharmcat"]).and_then(|p| text(p, &["state"])) == Some("stale"))
        .then_some("the PharmCAT report (step 07) is from an earlier run, so no call or drug guidance that rests on it is exported; run steps 07 and 27 again")
}

/// The mean depth, unless an exome's rests on the target lengths of an
/// earlier run.
fn mean_depth(summary: &Value) -> Option<f64> {
    section(summary, "coverage")
        .filter(|_| !has_older(summary, "coverage", ".regions.bed.gz"))
        .and_then(|c| number(get(c, &["mean_depth"])))
}

/// `2026-11-16 04:19 UTC` (summary.json) as `2026-11-16T04:19:00Z`.
pub fn iso_utc(t: &str) -> Option<String> {
    let t = t.trim().strip_suffix("UTC")?.trim();
    let (date, time) = t.split_once(' ')?;
    let ok = |p: &str, n: usize| p.len() == n && p.bytes().all(|b| b.is_ascii_digit());
    let d: Vec<&str> = date.split('-').collect();
    let h: Vec<&str> = time.split(':').collect();
    let date_ok = d.len() == 3 && ok(d[0], 4) && ok(d[1], 2) && ok(d[2], 2);
    let time_ok = (2..=3).contains(&h.len()) && h.iter().all(|p| ok(p, 2));
    (date_ok && time_ok).then(|| {
        let sec = h.get(2).copied().unwrap_or("00");
        format!("{date}T{}:{}:{sec}Z", h[0], h[1])
    })
}

/// sha256 and size of a file, read in 1 MiB pieces.
fn file_sha256(path: &Path) -> Result<(String, u64), String> {
    use sha2::{Digest, Sha256};
    let mut f = std::fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    let mut n = 0u64;
    loop {
        let k = f
            .read(&mut buf)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        if k == 0 {
            break;
        }
        h.update(&buf[..k]);
        n += k as u64;
    }
    Ok((hex(&h.finalize()), n))
}

/// What the build needs to know as it goes.
struct Ctx<'a> {
    panels: &'a Panels,
    genome: &'a mut dyn Genome,
    facts: Vec<Value>,
    /// The structural and copy-number findings, kept apart from `facts`; an
    /// id is unique across both.
    structural: Vec<Value>,
    sv: SvCoverage,
    ids: HashSet<String>,
    warnings: Vec<String>,
    /// vcf_only: the run started from a VCF, so no read-level checks.
    vcf_only: bool,
    /// What a finding the build left out does to the coverage map: the
    /// gene (or `chrom:pos` locus) and a note naming the call.
    left_out: Vec<(String, String)>,
}

/// Adds to each fact the note of every section `of` names for it that rests
/// on a file of an earlier run.
fn limit_older(
    facts: &mut [Value],
    summary: &Value,
    of: impl Fn(&Value) -> &'static [&'static str],
) {
    for fact in facts {
        let mut limits = list(fact, &["limitations"]).to_vec();
        let before = limits.len();
        for name in of(fact) {
            if !list(summary, &["sections", name, "older_files"]).is_empty()
                && let Some(note) = text(summary, &["sections", name, "note"])
            {
                let note = s(&crate::rules::clean_text(&format!("{note}.")));
                if !limits.contains(&note) {
                    limits.push(note);
                }
            }
        }
        if limits.len() > before {
            put(fact, "limitations", Value::Array(limits));
        }
    }
}

impl Ctx<'_> {
    fn push(&mut self, fact: Value) -> bool {
        let id = text(&fact, &["id"]).unwrap_or_default().to_owned();
        if !self.ids.insert(id) {
            return false;
        }
        self.facts.push(fact);
        true
    }

    /// Names the files of an earlier run on the facts from `first` on that
    /// rest on a section with one.
    fn limit_older(
        &mut self,
        first: usize,
        summary: &Value,
        of: fn(&Value) -> &'static [&'static str],
    ) {
        limit_older(&mut self.facts[first..], summary, of);
    }

    fn warn(&mut self, w: String) {
        self.warnings.push(w);
    }

    /// A finding the file cannot hold: a warning, and its gene (or locus)
    /// is `partial` in the coverage map, so "no finding" never stands for
    /// a call that was made and left out.
    fn leave_out(&mut self, id: &str, call: &str, why: &str) {
        self.warn(format!("{call}: left out, {why}"));
        self.left_out.push((
            id.to_owned(),
            format!("{call} was left out of this file: {why}"),
        ));
    }

    /// The VRS identifier of `chrom:pos ref>alt` on GRCh38.
    fn vrs_id(&mut self, chrom: &str, pos: u64, ref_: &str, alt: &str) -> Result<String, String> {
        let Some((refget, len)) = self.panels.refget.get(chrom).cloned() else {
            return Err(format!("{chrom} is not in the reference"));
        };
        let mut on = On {
            genome: &mut *self.genome,
            chrom,
            len,
        };
        let allele = vrs::normalize(&mut on, pos, ref_, alt)?;
        Ok(vrs::allele_id(&refget, &allele))
    }
}

/// `{step, file}`: the step and the file a section of summary.json read.
fn origin(summary: &Value, name: &str, step: &str) -> Value {
    let file = get(summary, &["sections", name])
        .and_then(|sec| text(sec, &["source"]))
        .unwrap_or_default();
    obj([("step", s(step)), ("file", s(file))])
}

/// `called` with genotype `G/A` at a site of `ref>alt` as a VCF genotype.
fn site_genotype(site: &Site, status: &str, genotype: &str) -> Value {
    let state = match status {
        "called" => {
            let copies = genotype
                .split(['/', '|'])
                .filter(|b| *b == site.alt)
                .count();
            if copies == 0 { "ref" } else { "alt" }
        }
        "not_covered" | "not covered" => "not_covered",
        _ => "no_call",
    };
    let mut g = obj([("call_state", s(state))]);
    if status == "called" {
        let alleles: Vec<&str> = genotype.split(['/', '|']).collect();
        let copies = alleles.iter().filter(|b| **b == site.alt).count();
        let gt: Vec<&str> = alleles
            .iter()
            .map(|b| if *b == site.alt { "1" } else { "0" })
            .collect();
        put(&mut g, "gt", s(&gt.join("/")));
        let zyg = match (alleles.len(), copies) {
            (1, 0) | (2, 0) => "ref",
            (1, _) => "hemi",
            (_, 1) => "het",
            _ => "hom",
        };
        put(&mut g, "zygosity", s(zyg));
    }
    g
}

/// Two diplotypes name the same pair of alleles, in either order.
fn same_diplotype(a: &str, b: &str) -> bool {
    fn pair(d: &str) -> Vec<&str> {
        let mut v: Vec<&str> = d.split('/').map(str::trim).collect();
        v.sort_unstable();
        v
    }
    pair(a) == pair(b)
}

fn site_variant(
    ctx: &mut Ctx<'_>,
    site: &Site,
    status: &str,
    genotype: &str,
) -> Result<Value, String> {
    let vrs_id = ctx.vrs_id(&site.chrom, site.pos, &site.ref_, &site.alt)?;
    Ok(obj([
        ("chrom", s(&site.chrom)),
        ("pos", Value::Int(i128::from(site.pos))),
        ("ref", s(&site.ref_)),
        ("alt", s(&site.alt)),
        ("rsid", s(&site.rsid)),
        ("vrs_id", s(&vrs_id)),
        ("genotype", site_genotype(site, status, genotype)),
    ]))
}

/// A locus the run did not assess, as a coverage row.
fn locus(summary: &Value, key: &str, id: &str, why: &str) -> Value {
    let unreadable;
    let why = if state(summary, key) == State::Unreadable {
        unreadable = missing(summary, key, "").1;
        &unreadable
    } else {
        why
    };
    let reason = if why.contains("did not run") {
        "not_run"
    } else {
        "other"
    };
    obj([
        ("scope", s("locus")),
        ("id", s(id)),
        ("panel", s("other")),
        ("state", s("not_assessed")),
        ("reason", s(reason)),
        ("note", s(why)),
    ])
}

/// Lowers a fact of a genotyping-array run to the confidence OwnHealth takes
/// from assay type `chip`: it refuses the whole file for one fact above it
/// (its docs/design/genomics.md 2.2, rules 2 and 6, for genome-facts/v1). Its
/// caps for PGx hold already: an array run has no reads, so `pgx_facts` gives
/// CYP2D6 `low` and every other gene `medium` at most.
fn cap_for_chip(fact: &mut Value) {
    let (cap, why) = match text(fact, &["category"]) {
        Some("monogenic_pathogenic" | "acmg_sf" | "carrier") => (
            "unconfirmed",
            "a genotyping chip is often wrong about rare variants, so a clinical test must confirm the finding",
        ),
        Some("hla") if text(fact, &["confidence", "level"]) != Some("unconfirmed") => (
            "low",
            "a genotyping chip does not sequence the HLA genes, so a clinical HLA test must confirm the type",
        ),
        _ => return,
    };
    let basis = text(fact, &["confidence", "basis"]).unwrap_or_default();
    let basis = s(&clean_text(&format!("{basis}; {why}")));
    put(
        fact,
        "confidence",
        obj([("level", s(cap)), ("basis", basis)]),
    );
}

/// The database versions of the run: the manifest's `data` rows, PharmCAT's
/// version and data version, and the ACMG SF list.
/// A run whose input is a genotyping array, as og summary tells one for its
/// CPSR card: the `##` header of the sample VCF (`vcf/<sample>.vcf.gz`, which
/// chip-to-vcf.sh writes with `##source=OwnGenome-chip-to-vcf`), else of step
/// 06's hits VCF, which keeps the sample VCF's header (a Nextflow run does
/// not publish its input VCF). Neither file there reads as not an array.
/// Gives that header, or `None` when the input is not an array.
fn array_input(sample: &str, dir: &Path) -> Option<Vec<String>> {
    let vcf = [format!("vcf/{sample}.vcf.gz"), format!("vcf/{sample}.vcf")]
        .into_iter()
        .map(|f| dir.join(f))
        .find(|p| p.is_file());
    let lines =
        header(&vcf.unwrap_or_else(|| dir.join(format!("clinvar/{sample}_clinvar_hits.vcf"))));
    lines
        .iter()
        .any(|l| og_summary::collect::clinvar::array_source(l))
        .then_some(lines)
}

/// The `##` lines of a VCF; none when it cannot be read.
fn header(vcf: &Path) -> Vec<String> {
    use std::io::BufRead;
    og_io::open(vcf).map_or_else(
        |_| Vec::new(),
        |r| {
            r.lines()
                .map_while(Result::ok)
                .take_while(|l| l.starts_with("##"))
                .collect()
        },
    )
}

/// The line `chip-to-vcf.sh` writes in the calls and in the site list of one
/// conversion: `<id> <raw file it read>`. A header with two of them (two chips
/// merged) says nothing about one conversion.
fn conversion(header: &[String]) -> Option<&str> {
    let mut found = header
        .iter()
        .filter_map(|l| l.strip_prefix("##OwnGenome_chip_conversion="));
    found.next().filter(|_| found.next().is_none())
}

fn db_versions(summary: &Value, dir: &Path) -> Value {
    let mut m = obj([]);
    for row in list(summary, &["manifest"]) {
        if let Value::Array(c) = row
            && let [Value::Str(kind), Value::Str(key), Value::Str(val)] = c.as_slice()
            && kind == "data"
        {
            put(&mut m, key, s(val));
        }
    }
    if let Some(Value::Str(c)) = get(&m, &["clinvar_file_date"]).cloned() {
        put(
            &mut m,
            "clinvar",
            s(c.split_whitespace().next().unwrap_or_default()),
        );
    }
    if let Some(v) = section(summary, "pharmcat").and_then(|d| text(d, &["version"])) {
        put(&mut m, "pharmcat", s(v));
    }
    let report = get(summary, &["sections", "pharmcat", "source"])
        .filter(|_| old_report(summary).is_none())
        .and_then(|p| match p {
            Value::Str(p) => std::fs::read_to_string(dir.join(p)).ok(),
            _ => None,
        })
        .and_then(|t| json::loads(&t).ok());
    if let Some(dv) = report.as_ref().and_then(|r| text(r, &["dataVersion"])) {
        put(&mut m, "pharmcat_data", s(dv));
        // PharmCAT's data release carries the CPIC tables it quotes.
        put(&mut m, "cpic", s(dv.get(..10).unwrap_or(dv)));
    }
    put(&mut m, "acmg_sf", s("v3.3"));
    m
}

fn other_conversion(rel: &str) -> String {
    format!(
        "files: {rel} left out, nothing shows that it and the calls come from the same conversion; run chip-to-vcf.sh again to write both"
    )
}

/// The calls VCF and gVCF with their tabix indexes, by hash. For a `chip` run
/// also the site list `chip-to-vcf.sh` keeps beside the calls: every GRCh38
/// position the array probes. A folder whose calls are now a sequenced
/// sample's can still hold the list of an earlier chip, so no other run gets
/// it, and a chip run only a list of the same conversion as its calls.
fn files(
    sample: &str,
    dir: &Path,
    chip: bool,
    converted: Option<&str>,
    warnings: &mut Vec<String>,
) -> Result<Vec<Value>, String> {
    let mut out = Vec::new();
    let mut listed = vec![
        ("calls_vcf", format!("vcf/{sample}.vcf.gz")),
        ("gvcf", format!("vcf/{sample}.g.vcf.gz")),
    ];
    if chip {
        listed.push(("chip_sites", format!("vcf/{sample}_chip_sites.vcf.gz")));
    }
    for (role, rel) in listed {
        let (path, index) = (dir.join(&rel), dir.join(format!("{rel}.tbi")));
        if !path.is_file() || !index.is_file() {
            continue;
        }
        let same = || conversion(&header(&path)) == converted;
        // A site list of another conversion is left out before its index is
        // read: the index can be one that this run cannot open.
        if role == "chip_sites" && (converted.is_none() || !same()) {
            warnings.push(other_conversion(&rel));
            continue;
        }
        let (sha, bytes) = file_sha256(&path)?;
        let (isha, _) = file_sha256(&index)?;
        // Read after the hashes: a conversion can replace these files while
        // the export runs, and the findings above are of the calls read first.
        let same = same();
        if chip && role == "calls_vcf" && !same {
            return Err(format!(
                "{rel} was converted again while the facts file was being made; run this step again"
            ));
        }
        if role == "chip_sites" && !same {
            warnings.push(other_conversion(&rel));
            continue;
        }
        out.push(obj([
            ("role", s(role)),
            ("path", s(&rel)),
            ("sha256", s(&sha)),
            ("index_path", s(&format!("{rel}.tbi"))),
            ("index_sha256", s(&isha)),
            ("bytes", Value::Int(i128::from(bytes))),
        ]));
    }
    Ok(out)
}

/// The facts document of the sample folder `dir`, read on the machine that
/// ran OwnGenome and with the folder's own samplesheet.
pub fn build(
    sample: &str,
    dir: &Path,
    panels: &Panels,
    genome: &mut dyn Genome,
) -> Result<Built, String> {
    let source = Source {
        host_dir: std::path::absolute(dir).map_err(|e| format!("{}: {e}", dir.display()))?,
        samplesheet: None,
    };
    build_from(sample, dir, &source, panels, genome)
}

/// [`build`], with `source` naming where the run's inputs are.
pub fn build_from(
    sample: &str,
    dir: &Path,
    source: &Source,
    panels: &Panels,
    genome: &mut dyn Genome,
) -> Result<Built, String> {
    let path = dir.join("summary.json");
    let raw = std::fs::read_to_string(&path)
        .map_err(|e| format!("{}: {e} (step 24 writes it)", path.display()))?;
    let summary = load_summary(&raw).map_err(|e| format!("{}: {e}", path.display()))?;
    let hide = secondary_findings::filtered(&summary);
    if !secondary_findings::enabled(dir).map_err(|e| e.to_string())? && !hide {
        return Err("secondary findings are off. Generate a filtered summary first.".into());
    }
    // The folder's own sample, or the file would carry one person's
    // findings under another's name.
    if let Some(named) = text(&summary, &["sample"]).filter(|n| *n != sample) {
        return Err(format!(
            "{}: the summary of sample {named}, not {sample}",
            path.display()
        ));
    }
    // OwnHealth's schema holds a sample id of at most 64 characters, and
    // the file must carry the folder's own name, never a shortened one.
    if sample.chars().count() > 64 {
        return Err(format!(
            "the sample name {sample} has {} characters; the OwnHealth file holds at most 64",
            sample.chars().count()
        ));
    }
    let declared = match text(&summary, &["run", "declared_sex"]) {
        Some("female") => "female",
        Some("male") => "male",
        _ => "unknown",
    };
    // Reads were there when a section that needs the BAM is: the read
    // count (alignment), the depth (mosdepth) or the callability catalogue.
    // A run that starts from a BAM has no read count but has the other two.
    let reads = ["read_count", "coverage", "callability"]
        .iter()
        .any(|k| section(&summary, k).is_some());
    let mut ctx = Ctx {
        panels,
        genome,
        facts: Vec::new(),
        structural: Vec::new(),
        sv: SvCoverage::default(),
        ids: HashSet::new(),
        warnings: Vec::new(),
        vcf_only: !reads,
        left_out: Vec::new(),
    };
    let manifest = |key: &str| -> Option<String> {
        list(&summary, &["manifest"]).iter().find_map(|r| match r {
            Value::Array(c) => match c.as_slice() {
                [Value::Str(k), Value::Str(n), Value::Str(v)] if k == "run" && n == key => {
                    Some(v.clone())
                }
                _ => None,
            },
            _ => None,
        })
    };
    // An exome by og summary's Coverage::read rule: the run manifest says WES
    // first, else og summary read the mean depth over the capture regions
    // (`on_target`: mosdepth's regions are a capture). The manifest row alone
    // counts when no coverage section is ok (mosdepth not in --tools).
    let exome = manifest("model_type").as_deref() == Some("WES")
        || section(&summary, "coverage")
            .is_some_and(|c| matches!(get(c, &["on_target"]), Some(Value::Bool(true))));
    let array = if reads {
        None
    } else {
        array_input(sample, dir)
    };
    let (chip, converted) = (array.is_some(), array.as_deref().and_then(conversion));
    for key in og_summary::collect::post::ORDER {
        if state(&summary, key) == State::Unreadable {
            ctx.warnings.push(format!(
                "{key}: unreadable result, see this section of the report for the file and error"
            ));
        }
    }
    let first_clinvar = ctx.facts.len();
    clinvar_facts(&mut ctx, sample, dir, &summary);
    if let Some(note) = clinvar_scope_note(&summary) {
        for fact in &mut ctx.facts[first_clinvar..] {
            let mut limits = list(fact, &["limitations"]).to_vec();
            limits.push(s(&note));
            put(fact, "limitations", Value::Array(limits));
        }
    }
    ctx.limit_older(first_clinvar, &summary, |fact| {
        match text(fact, &["category"]) {
            Some("acmg_sf") => &["clinvar", "clinical", "acmg_sf"],
            _ => &["clinvar", "carrier"],
        }
    });
    structural_facts(&mut ctx, dir, &summary, chip, reads && exome);
    let first = ctx.facts.len();
    pgx_facts(&mut ctx, sample, dir, &summary);
    ctx.limit_older(first, &summary, |fact| match text(fact, &["gene"]) {
        Some("CYP2D6") => &["cpic", "pypgx", "cyrius"],
        _ => &["cpic"],
    });
    let first = ctx.facts.len();
    hla_facts(&mut ctx, sample, dir, &summary);
    ctx.limit_older(first, &summary, |_| &["hla"]);
    let first = ctx.facts.len();
    prs_facts(&mut ctx, &summary);
    let prs_emitted = ctx.facts.len() - first;
    ctx.limit_older(first, &summary, |_| &["prs"]);
    let first = ctx.facts.len();
    let apoe = apoe_fact(&mut ctx, &summary);
    ctx.limit_older(first, &summary, |_| &["traits"]);
    let first = ctx.facts.len();
    let lpa = lpa_fact(&mut ctx, &summary);
    ctx.limit_older(first, &summary, |_| &["lpa"]);
    let (mut cover, outside) = coverage(&ctx, &summary);
    if outside > 0 {
        ctx.warnings.push(format!(
            "outside_scope: {outside} genes fall outside the called chromosomes or intervals"
        ));
    }
    // After the coverage map: a lower confidence does not change which genes
    // the run read.
    if chip {
        ctx.facts.iter_mut().for_each(cap_for_chip);
    }
    if !apoe {
        cover.push(locus(
            &summary,
            "traits",
            "APOE",
            "the traits panel (step 42) did not read both APOE sites",
        ));
    }
    if let Some(why) = lpa {
        cover.push(locus(&summary, "lpa", "LPA", why));
    }
    if let Some(row) = prs::prs_not_assessed_coverage(&summary, prs_emitted) {
        cover.push(row);
    } else if section(&summary, "prs").is_none() {
        let (reason, note) = missing(&summary, "prs", "polygenic scores (step 25) did not run");
        cover.push(obj([
            ("scope", s("panel")),
            ("id", s("prs")),
            ("panel", s("other")),
            ("state", s("not_assessed")),
            ("reason", s(reason)),
            ("note", s(&note)),
        ]));
    }
    let generated = text(&summary, &["generated_utc"])
        .and_then(iso_utc)
        .ok_or_else(|| {
            format!(
                "{}: generated_utc is not 'YYYY-MM-DD HH:MM UTC'",
                path.display()
            )
        })?;
    let mut provenance = obj([
        ("pipeline", s("OwnGenome")),
        (
            "version",
            s(&manifest("pipeline_version").unwrap_or_else(|| "unknown".to_owned())),
        ),
    ]);
    if let Some(c) = manifest("git_commit") {
        put(&mut provenance, "commit", s(&c));
    }
    put(&mut provenance, "generated_utc", s(&generated));
    put(&mut provenance, "db_versions", db_versions(&summary, dir));
    let mut assay = obj([
        (
            "type",
            s(match (reads, exome) {
                (false, _) if chip => "chip",
                (false, _) => "vcf_only",
                (true, true) => "wes",
                (true, false) => "wgs",
            }),
        ),
        ("build", s("GRCh38")),
    ]);
    if let Some(d) = mean_depth(&summary) {
        put(&mut assay, "mean_depth", Value::Float(d));
    }
    // With secondary findings off the file points at no raw data, as `files`.
    let (inputs, unnamed) = if hide {
        (Vec::new(), Vec::new())
    } else {
        inputs::inputs(sample, dir, source, chip, converted)?
    };
    ctx.warnings.extend(unnamed);
    let mut doc = obj([
        ("schema", s("ownhealth.genome-facts/v1")),
        (
            "subject",
            obj([("sample_id", s(sample)), ("declared_sex", s(declared))]),
        ),
        ("assay", assay),
        ("provenance", provenance),
        (
            "files",
            Value::Array(if hide {
                Vec::new()
            } else {
                files(sample, dir, chip, converted, &mut ctx.warnings)?
            }),
        ),
        ("coverage", Value::Array(cover)),
        ("facts", Value::Array(std::mem::take(&mut ctx.facts))),
    ]);
    if !ctx.structural.is_empty() {
        put(
            &mut doc,
            "structural_facts",
            Value::Array(std::mem::take(&mut ctx.structural)),
        );
    }
    if !inputs.is_empty() {
        put(&mut doc, "inputs", Value::Array(inputs));
    }
    Ok(Built {
        doc,
        warnings: ctx.warnings,
    })
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::os::unix::fs::PermissionsExt;

    /// A site list of another chip whose index cannot be opened is left out
    /// with a warning; it does not stop the export.
    #[test]
    fn a_foreign_site_list_is_left_out_before_its_index_is_read() {
        let dir = og_io::scratch::ScratchDir::new("og-facts-foreign-sites");
        std::fs::create_dir(dir.join("vcf")).unwrap();
        let write = |file: &str, id: &str| {
            let vcf = dir.join(format!("vcf/S{file}.vcf.gz"));
            let record = format!("##OwnGenome_chip_conversion={id} raw/S_raw.txt\n#CHROM\n");
            std::fs::write(&vcf, record).unwrap();
            let index = vcf.with_extension("gz.tbi"); // index-gate: not-an-open
            std::fs::write(&index, "index").unwrap();
            index
        };
        write("", "a1");
        let index = write("_chip_sites", "b2");
        std::fs::set_permissions(&index, std::fs::Permissions::from_mode(0o0)).unwrap();
        if std::fs::read(&index).is_ok() {
            println!("[SKIP] this user (root) reads a file of mode 000");
            return;
        }
        let mut warnings = Vec::new();
        let listed = files("S", &dir, true, Some("a1 raw/S_raw.txt"), &mut warnings)
            .expect("the calls are listed");
        assert_eq!(listed.len(), 1);
        assert_eq!(text(&listed[0], &["role"]), Some("calls_vcf"));
        assert!(warnings[0].contains("same conversion"), "{warnings:?}");
        // Control: a list of the same conversion is read, and that fails.
        std::fs::write(
            dir.join("vcf/S_chip_sites.vcf.gz"),
            "##OwnGenome_chip_conversion=a1 raw/S_raw.txt\n#CHROM\n",
        )
        .unwrap();
        assert!(files("S", &dir, true, Some("a1 raw/S_raw.txt"), &mut warnings).is_err());
    }
}
