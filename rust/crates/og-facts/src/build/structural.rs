//! The structural-variant and copy-number findings of a carrier or ACMG SF
//! gene, for the file's `structural_facts` (OwnHealth's genomics.md rule 10
//! and docs/ownhealth.md). Three sources, each with the rules the HTML
//! report holds it to:
//!
//! - step 05's checked AnnotSV table: a class 4 or 5 deletion that cuts the
//!   gene, passed its caller's filter and has no common look-alike;
//! - step 35's (and 35b's) copy counts of SMN1 and CYP21A2, which an SV
//!   caller cannot tell from their near-identical copies;
//! - step 35's read depth over the named carrier deletions and the
//!   recurrent regions.
//!
//! A call that is there but cannot be stated as a finding is left out by
//! name, and its gene is partial with reason `sv_not_callable`. So is a gene
//! whose structural variants the run did not read.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::path::Path;

use og_summary::collect::genes::OneCopy;
use og_summary::collect::two_hits::{SvRow, read_annotsv};
use og_summary::secondary_findings;
use pycompat::json::Value;

use super::clinvar::{inheritance, male_by_every_source};
use super::{Ctx, get, has_older, int, limit_older, list, obj, origin, put, s, section, text};
use crate::rules::{clean_text, fact_id};
use crate::vrs;

/// SMN1 exon 7 (c.835 to c.888), GRCh38 0-based: where step 35 counts the
/// copies of SMN1.
const SMN1_EXON7: (&str, u64, u64) = ("chr5", 70_951_940, 70_951_994);

/// The genes whose copies step 35 counts with a method of their own. An SV
/// call there can belong to the gene's near-identical copy, so step 05's
/// rows are not read for them.
const COUNTED: [&str; 2] = ["SMN1", "CYP21A2"];

/// The named carrier deletions of step 35's interval table and the gene of
/// each (og couple's `CN_ALLELE_GENES`). GJB6-D13S1830 is filed under GJB6,
/// the gene it cuts.
const NAMED_DELETIONS: [(&str, &str); 5] = [
    ("GJB6_D13S1830", "GJB6"),
    ("CFTR_dele2_3", "CFTR"),
    ("HBB_exon3_del", "HBB"),
    ("HBB_619bp_del", "HBB"),
    ("HBD_HBB_Sicilian_del", "HBB"),
];

/// What the coverage map says of the structural variants of the panel genes.
#[derive(Default)]
pub(super) struct SvCoverage {
    /// gene, note, and whether a call was made there (else nothing was read).
    pub notes: Vec<(String, String, bool)>,
    /// gene and what its usual copy count does not rule out; the gene's
    /// state stays.
    pub limits: Vec<(String, String)>,
    /// Why no gene's structural variants were read, when none were.
    pub unread: Option<String>,
    /// The genes step 35 counts on its own, which `unread` says nothing of.
    pub counted: HashSet<String>,
    /// The genes with a ClinVar P/LP call, and whether one of those calls can
    /// stand as the second change beside a deletion: not one that has to be
    /// confirmed first, that is put together from separate calls, that short
    /// reads cannot place on a gene copy, or that ClinVar lists for another
    /// condition.
    sequence: BTreeMap<String, bool>,
}

impl SvCoverage {
    pub(super) fn add_sequence_call(&mut self, gene: &str, stands: bool) {
        *self.sequence.entry(gene.to_owned()).or_default() |= stands;
    }
}

/// Another disease-causing change in the gene of a deletion.
#[derive(Clone, Copy, PartialEq)]
enum Second {
    None,
    /// Only a ClinVar call that cannot stand as one yet.
    Unsettled,
    Found,
}

/// A row of step 35's copy-number catalog (`bin/cn_loci.tsv`), as built in.
pub(super) fn cn_locus(id: &str) -> og_cn::catalog::Locus {
    let row = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../bin/cn_loci.tsv"
    ))
    .lines()
    .find(|row| row.split('\t').next() == Some(id))
    .expect("the bundled copy-number catalog contains the locus");
    og_cn::catalog::parse_row(&row.split('\t').collect::<Vec<_>>())
        .expect("the bundled copy-number catalog row is valid")
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Zygosity {
    Het,
    Hom,
    Hemi,
}

impl Zygosity {
    /// The copies left, the VCF genotype and the word for it.
    fn parts(self) -> (u64, &'static str, &'static str) {
        match self {
            Zygosity::Het => (1, "0/1", "het"),
            Zygosity::Hom => (0, "1/1", "hom"),
            Zygosity::Hemi => (0, "1", "hemi"),
        }
    }

    /// From the copies counted and the copies expected.
    fn of_copies(copies: i128, expected: i128) -> Option<Self> {
        match (copies, expected) {
            (1, 2) => Some(Zygosity::Het),
            (0, 2) => Some(Zygosity::Hom),
            (0, 1) => Some(Zygosity::Hemi),
            _ => None,
        }
    }
}

/// How a deletion was seen, best first: one gene's overlapping events are
/// one finding, stated from the best of them.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Source {
    /// Breakpoints from an SV caller (step 05).
    Breakpoints,
    /// Copies counted at the gene (step 35 or 35b).
    Counted,
    /// Read depth over a region (step 35).
    Depth,
}

/// One deletion of one gene.
#[derive(Debug, Clone)]
struct Event {
    chrom: String,
    /// The deleted bases, 0-based and half-open.
    start: u64,
    end: u64,
    zygosity: Zygosity,
    source: Source,
    support: i128,
    /// What was seen, as the start of the finding's summary.
    seen: String,
    evidence: (&'static str, String),
    confidence: (&'static str, String),
    limitations: Vec<String>,
    origin: Value,
}

impl Event {
    fn width(&self) -> u64 {
        self.end - self.start
    }

    fn overlaps(&self, o: &Event) -> bool {
        self.chrom == o.chrom && self.start < o.end && o.start < self.end
    }

    fn at(&self) -> String {
        format!("{}:{}-{}", self.chrom, self.start + 1, self.end)
    }
}

type Events = BTreeMap<String, Vec<Event>>;

/// A VCF genotype of one ALT: the copies that carry it, and all copies.
/// `None` when an allele is missing or the genotype cannot be read.
fn alt_copies(gt: &str) -> Option<(usize, usize)> {
    let alleles = gt
        .split(['/', '|'])
        .map(|a| a.parse::<u32>().ok())
        .collect::<Option<Vec<_>>>()?;
    Some((alleles.iter().filter(|a| **a > 0).count(), alleles.len()))
}

/// `chrom:a-b` with the chromosome as GRCh38 names it.
fn span(sv: &str) -> Option<(String, u64, u64)> {
    let (chrom, range) = sv.rsplit_once(':')?;
    let (a, b) = range.split_once('-')?;
    let chrom = if chrom.starts_with("chr") {
        chrom.to_owned()
    } else {
        format!("chr{chrom}")
    };
    Some((chrom, a.parse().ok()?, b.parse().ok()?))
}

impl Ctx<'_> {
    /// Whether the file may name a structural finding of `gene`: it is on
    /// the carrier or the ACMG SF list, and secondary findings are not off
    /// for it.
    fn sv_gene(&self, gene: &str, hide: bool) -> bool {
        (self.panels.carrier_gene(gene).is_some()
            || self.panels.acmg.iter().any(|(g, _)| g == gene))
            && !(hide && secondary_findings::hides(gene))
    }

    /// A structural call the file cannot state as a finding.
    fn leave_out_sv(&mut self, gene: &str, call: &str, why: &str) {
        self.warn(format!("{call}: left out, {why}"));
        self.sv.notes.push((
            gene.to_owned(),
            format!("{call} was left out of this file: {why}"),
            true,
        ));
    }

    /// The structural variants of `gene` were not read.
    fn sv_unread(&mut self, gene: &str, why: &str) {
        self.sv.notes.push((gene.to_owned(), why.to_owned(), false));
    }
}

/// Step 05's checked table with the summary's reading of each row: `Err`
/// with the reason when the run cannot say which structural variants the
/// genome has.
fn annotsv_rows(dir: &Path, summary: &Value) -> Result<Vec<SvRow>, String> {
    let data = section(summary, "annotsv").ok_or(
        "structural variants were not read: the AnnotSV classification (step 05) has no result",
    )?;
    let file = text(summary, &["sections", "annotsv", "source"]).unwrap_or_default();
    let at = |rel: &str| dir.join(rel).to_string_lossy().into_owned();
    let table = dir
        .join(file)
        .is_file()
        .then(|| (at(file), file.to_owned()));
    let rows = read_annotsv(table, text(data, &["consensus"]).map(at))
        .map_err(|e| {
            // The reason can name the file, and the export holds no path.
            let e = e.replace(&at(""), "");
            format!("structural variants were not read: step 05's table is not usable ({e})")
        })?
        .ok_or("structural variants were not read: step 05's table is not in the folder")?;
    // The report's rule: without these columns no row can be judged.
    if rows.iter().any(|x| !x.common && x.filter_passed.is_none()) {
        return Err("structural variants were not judged: step 05's table predates its source filter and gene disruption columns, so rerun step 05".to_owned());
    }
    Ok(rows)
}

/// Step 05's class 4 and 5 calls, by the report's own rule for them.
fn annotsv_events(
    ctx: &mut Ctx<'_>,
    dir: &Path,
    summary: &Value,
    (hide, male): (bool, bool),
    out: &mut Events,
) {
    let rows = match annotsv_rows(dir, summary) {
        Ok(rows) => rows,
        Err(why) => {
            ctx.sv.unread = Some(why);
            return;
        }
    };
    // The summary's row of each call says which base SV_start is, and with
    // secondary findings off it holds only the calls that may be shown.
    let saved: HashMap<(&str, &str), &Value> =
        list(summary, &["sections", "annotsv", "data", "rows"])
            .iter()
            .filter_map(|r| Some(((text(r, &["sv"])?, text(r, &["type"])?), r)))
            .collect();
    for x in &rows {
        let kind = x.sv_type.as_deref().unwrap_or("SV");
        let Some(row) = saved.get(&(x.sv.as_str(), kind)) else {
            if !hide {
                ctx.sv.unread = Some("structural variants were not judged: step 05's table and the summary hold different calls, so rerun step 24".to_owned());
                out.clear();
                return;
            }
            continue;
        };
        let copies = x.gt.as_deref().and_then(alt_copies);
        // Set aside as common at the same breakpoints, or no copy has it.
        if x.common || copies.is_some_and(|(alt, _)| alt == 0) {
            continue;
        }
        // Step 05 names a gene as disrupted only when a deletion takes coding
        // bases or a breakpoint of another type lies inside it. A gene that
        // is duplicated whole is not named, but its call is still left out.
        let genes: BTreeSet<String> = x
            .genes
            .iter()
            .filter(|g| kind != "DEL" || x.disrupted_genes.contains(g))
            .filter(|g| !COUNTED.contains(&g.as_str()) && ctx.sv_gene(g, hide))
            .cloned()
            .collect();
        for gene in genes {
            let call = format!("class {} {kind} {gene} {}", x.class(), x.sv);
            match annotsv_event(ctx, summary, &gene, (x, row), copies, male) {
                Ok(e) => out.entry(gene).or_default().push(e),
                Err(why) => ctx.leave_out_sv(&gene, &call, &why),
            }
        }
    }
    if has_older(summary, "annotsv", "") {
        ctx.sv.unread = Some("structural variants rest on a file from an earlier run (step 05), so what this run would find is not known".to_owned());
    }
    // MSH2's rule also counts a deletion of the end of EPCAM, next to it.
    // OwnHealth holds a finding to its gene's own span, so it has no place.
    if !hide {
        for card in list(
            summary,
            &["sections", "clinical", "data", "acmg_sf", "structural"],
        ) {
            if let (Some(gene), Some(variant), Some(via)) = (
                text(card, &["gene"]),
                text(card, &["variant"]),
                text(card, &["via"]),
            ) && !out.contains_key(gene)
            {
                ctx.leave_out_sv(
                    gene,
                    &format!("{variant} ({via})"),
                    &format!("the report counts it for {gene}, but it lies outside that gene"),
                );
            }
        }
    }
}

fn annotsv_event(
    ctx: &Ctx<'_>,
    summary: &Value,
    gene: &str,
    (x, row): (&SvRow, &Value),
    copies: Option<(usize, usize)>,
    male: bool,
) -> Result<Event, String> {
    let kind = x.sv_type.as_deref().unwrap_or("SV");
    if x.filter_passed != Some(true) {
        return Err("it did not pass its caller's own filter".to_owned());
    }
    if kind != "DEL" {
        return Err(format!(
            "what this {kind} does to {gene} is not established from the call"
        ));
    }
    match x.clinical_common.as_deref() {
        Some("no") => {}
        Some("yes") => {
            return Err("a similar deletion is common in the population".to_owned());
        }
        _ => {
            return Err(
                "the population evidence for a comparable deletion is incomplete".to_owned(),
            );
        }
    }
    let (chrom, a, end) = span(&x.sv).ok_or("its coordinates cannot be read")?;
    // SV_start is the base before the deletion (the VCF's POS), except on a
    // row step 05 projected, where it is the first deleted base.
    let projected = get(row, &["projected_deletion"]) == Some(&Value::Bool(true));
    let start = if projected { a.saturating_sub(1) } else { a };
    if start >= end {
        return Err("it has no length".to_owned());
    }
    let haploid = ctx.panels.haploid_in_male(&chrom, start + 1);
    let zygosity = match copies {
        Some((1, 2)) if male && haploid => {
            return Err("a call on one of two copies where a male has a single copy".to_owned());
        }
        Some((1, 2)) => Zygosity::Het,
        Some((2, 2)) if male && haploid => Zygosity::Hemi,
        Some((2, 2)) => Zygosity::Hom,
        Some((1, 1)) if matches!(chrom.as_str(), "chrX" | "chrY") => Zygosity::Hemi,
        _ => return Err("its genotype is missing or partial".to_owned()),
    };
    let caller = x.caller.as_deref().unwrap_or("one caller");
    let support = x.support.unwrap_or(1);
    let confidence = if support >= 2 && !ctx.vcf_only {
        (
            "medium",
            format!("{support} structural-variant callers support the call ({caller} and others)"),
        )
    } else {
        (
            "low",
            format!("one structural-variant caller supports the call ({caller})"),
        )
    };
    let class = x.class();
    let mut limitations = vec![
        "Short reads place the ends of a deletion approximately, and the copies left are taken from the caller's genotype.".to_owned(),
    ];
    if text(row, &["rule"]).is_some_and(|r| r.split(';').any(|rule| rule == "duphold_small")) {
        limitations.push(
            "Duphold depth is uncalibrated up to 300 bp and cannot confirm this call.".to_owned(),
        );
    }
    Ok(Event {
        seen: format!(
            "A deletion of {} bases (chr{}:{}-{end}) removes part or all of {gene}",
            end - start,
            chrom.trim_start_matches("chr"),
            start + 1,
        ),
        chrom,
        start,
        end,
        zygosity,
        source: Source::Breakpoints,
        support,
        evidence: (
            if class == "5" { "E2" } else { "E3" },
            format!(
                "AnnotSV class {class} ({}) by the ACMG/ClinGen copy-number standard",
                if class == "5" {
                    "pathogenic"
                } else {
                    "likely pathogenic"
                }
            ),
        ),
        confidence,
        limitations,
        origin: origin(summary, "annotsv", "05"),
    })
}

/// Paraphase's called copy number of a gene (step 35b, long reads).
fn paraphase(summary: &Value, gene: &str) -> Option<i128> {
    list(section(summary, "paralogs")?, &["genes"])
        .iter()
        .find(|g| text(g, &["gene"]) == Some(gene) && text(g, &["status"]) == Some("called"))
        .and_then(|g| int(get(g, &["copy_number"])))
}

/// Whether this file's own reading of the gene rests on a count of Paraphase
/// (step 35b) in this run: SMN1 ([`smn1_event`]), and the alpha-globin genes,
/// which count only together ([`counted_events`]).
pub(super) fn paraphase_counted(summary: &Value, gene: &str) -> bool {
    let genes: &[&str] = match gene {
        "HBA1" | "HBA2" => &["HBA1", "HBA2"],
        "SMN1" => &["SMN1"],
        _ => return false,
    };
    genes.iter().all(|g| paraphase(summary, g).is_some()) && !has_older(summary, "paralogs", "")
}

fn older_count(of: &str) -> String {
    format!(
        "the copy count of {of} rests on a file from an earlier run (step 35), so what this run would count is not known"
    )
}

/// SMN1 from Parascopy (step 35) and Paraphase (step 35b).
fn smn1_event(ctx: &mut Ctx<'_>, summary: &Value, out: &mut Events) {
    let short = section(summary, "parascopy").and_then(|d| int(get(d, &["smn1", "cn"])));
    let long = paraphase(summary, "SMN1");
    let short_old = short.is_some() && has_older(summary, "parascopy", "_smn_copy_number.tsv");
    let long_old = long.is_some() && has_older(summary, "paralogs", "");
    // One current count is enough, and a count of an earlier run neither
    // confirms nor contradicts it.
    let (short, long) = match (short, long) {
        (Some(_), Some(_)) if short_old != long_old => {
            let (old, step) = if short_old {
                ("Parascopy", "35")
            } else {
                ("Paraphase", "35b")
            };
            ctx.sv.limits.push((
                "SMN1".to_owned(),
                format!(
                    "{old}'s count of SMN1 (step {step}) is from an earlier run and was not used"
                ),
            ));
            (short.filter(|_| !short_old), long.filter(|_| !long_old))
        }
        counts => {
            if short_old || long_old {
                ctx.sv_unread("SMN1", &older_count("SMN1"));
            }
            counts
        }
    };
    let (copies, name, step, confidence) = match (short, long) {
        (Some(a), Some(b)) if a != b => {
            ctx.leave_out_sv(
                "SMN1",
                "the SMN1 copy count",
                &format!("Parascopy counts {a} and Paraphase {b}"),
            );
            return;
        }
        (Some(a), Some(_)) => (
            a,
            "parascopy",
            "35",
            (
                "high",
                "Parascopy and Paraphase count the same number of copies".to_owned(),
            ),
        ),
        (Some(a), None) => (
            a,
            "parascopy",
            "35",
            (
                "medium",
                "Parascopy's count passed its filter; short reads only".to_owned(),
            ),
        ),
        (None, Some(b)) => (
            b,
            "paralogs",
            "35b",
            (
                "medium",
                "Paraphase's count from long reads only".to_owned(),
            ),
        ),
        (None, None) => {
            ctx.sv_unread(
                "SMN1",
                "the copies of SMN1 were not counted (step 35), so a deletion of SMN1 is not ruled out",
            );
            return;
        }
    };
    let Some(zygosity) = Zygosity::of_copies(copies, 2) else {
        ctx.sv.limits.push((
            "SMN1".to_owned(),
            format!(
                "{copies} SMN1 copies were counted. That does not rule out a carrier whose copies all sit on one chromosome (2+0), or a small variant inside SMN1"
            ),
        ));
        return;
    };
    let mut limitations = vec![
        "The position is that of exon 7, where the copies are counted, not the ends of the deletion. A gene conversion to SMN2 reads the same.".to_owned(),
    ];
    if copies == 1 {
        limitations.push("Small variants in the SMN1 copy that remains are not assessed here. One there can cause spinal muscular atrophy, so a clinical test has to check that copy too.".to_owned());
    }
    let (chrom, start, end) = SMN1_EXON7;
    out.entry("SMN1".to_owned()).or_default().push(Event {
        chrom: chrom.to_owned(),
        start,
        end,
        zygosity,
        source: Source::Counted,
        support: 1,
        seen: format!(
            "The copy count at SMN1 exon 7 is {copies}, where most people have 2 or more"
        ),
        evidence: (
            "E1",
            "Loss of SMN1 exon 7 is the established cause of spinal muscular atrophy".to_owned(),
        ),
        confidence,
        limitations,
        origin: origin(summary, name, step),
    });
}

/// CYP21A2 and the alpha-globin genes from step 35's own tables.
fn counted_events(ctx: &mut Ctx<'_>, summary: &Value, hide: bool, out: &mut Events) {
    let data = section(summary, "parascopy");
    let called = |key: &str| {
        data.and_then(|d| get(d, &[key]))
            .filter(|t| text(t, &["status"]) == Some("called"))
    };
    if ctx.sv_gene("CYP21A2", hide) {
        if has_older(summary, "parascopy", "_cyp21a2_psv.tsv") {
            ctx.sv_unread("CYP21A2", &older_count("CYP21A2"));
        }
        let table = called("cyp21a2");
        let copies = table.and_then(|t| int(get(t, &["cyp21a2_copies"])));
        match table.and_then(|t| text(t, &["finding"])) {
            Some("deletion") => {
                if let Some(zygosity) = copies.and_then(|n| Zygosity::of_copies(n, 2)) {
                    let locus = cn_locus("CYP21A2");
                    let body = locus
                        .targets
                        .iter()
                        .find(|t| t.name == "CYP21A2_BODY")
                        .expect("the CYP21A2 row counts the gene's body");
                    out.entry("CYP21A2".to_owned()).or_default().push(Event {
                        chrom: locus.chrom.clone(),
                        start: body.start.unsigned_abs(),
                        end: body.end.unsigned_abs(),
                        zygosity,
                        source: Source::Counted,
                        support: 1,
                        seen: format!(
                            "The copy count of CYP21A2 is {}, where 2 are usual: the pattern of the 30 kb deletion that joins CYP21A2 to its inactive copy",
                            zygosity.parts().0
                        ),
                        evidence: (
                            "E1",
                            "The 30 kb CYP21A1P/CYP21A2 deletion is an established cause of 21-hydroxylase deficiency".to_owned(),
                        ),
                        confidence: (
                            "unconfirmed",
                            "read depth and the bases that differ between the copies (step 35); no breakpoint was read".to_owned(),
                        ),
                        limitations: vec![
                            "The position is the part of CYP21A2 where the copies are counted, not the ends of the deletion.".to_owned(),
                        ],
                        origin: origin(summary, "parascopy", "35"),
                    });
                } else {
                    ctx.leave_out_sv(
                        "CYP21A2",
                        "a CYP21A2 deletion pattern",
                        "the number of copies left is not one or none",
                    );
                }
            }
            Some("conversion") => ctx.leave_out_sv(
                "CYP21A2",
                "a CYP21A2 gene conversion",
                "the copy count does not say which changes it carried over or on which copy",
            ),
            // No deletion and no conversion: the screen is clear only with
            // a count of the usual two copies beside it. The saved summary
            // is a copy of step 35's table, and one made before step 35
            // refused such a result can hold fewer copies beside this
            // finding, or none. Neither rules a deletion out.
            Some(finding) => match copies {
                Some(n) if n < 2 => {
                    let why = og_summary::collect::group_c::cyp21a2_contradiction(
                        &n.to_string(),
                        finding,
                    )
                    .unwrap_or_else(|| {
                        format!(
                            "the saved result gives {n} CYP21A2 cop{} beside the finding {finding}, which contradict each other: run step 35 again",
                            if n == 1 { "y" } else { "ies" }
                        )
                    });
                    ctx.sv_unread(
                        "CYP21A2",
                        &format!("{why}, so a deletion of CYP21A2 is not ruled out"),
                    );
                }
                Some(n) if n > 2 => ctx.leave_out_sv(
                    "CYP21A2",
                    &format!("a count of {n} CYP21A2 copies, where 2 are usual,"),
                    "the count does not say where the extra copy lies or whether it works",
                ),
                Some(_) => {}
                None => ctx.sv_unread(
                    "CYP21A2",
                    "the saved result of step 35 gives no count of CYP21A2 copies beside its finding, so a deletion of CYP21A2 is not ruled out: run step 35 again",
                ),
            },
            None => ctx.sv_unread(
                "CYP21A2",
                "the copies of CYP21A2 were not counted (step 35), so a deletion of CYP21A2 is not ruled out",
            ),
        }
    }
    // Paraphase counts the two genes apart; without step 35, their sum.
    let short = called("hba").and_then(|t| int(get(t, &["alpha_globin_genes"])));
    let older = match short {
        Some(_) => has_older(summary, "parascopy", "_hba_copy_number.tsv"),
        None => has_older(summary, "paralogs", ""),
    };
    let genes = short.or_else(|| Some(paraphase(summary, "HBA1")? + paraphase(summary, "HBA2")?));
    for gene in ["HBA1", "HBA2"] {
        if older && genes.is_some() {
            ctx.sv_unread(gene, &older_count("the alpha-globin genes"));
        }
        match genes {
            // One count for both genes: it cannot name the gene that is gone.
            Some(n) if n < 4 => ctx.leave_out_sv(
                gene,
                &format!("a count of {n} alpha-globin genes, where 4 are usual,"),
                "the count is for HBA1 and HBA2 together and does not say which gene is missing or on which copy; a clinical alpha-thalassemia test does",
            ),
            Some(n) if n > 4 => ctx.leave_out_sv(
                gene,
                &format!("a count of {n} alpha-globin genes, where 4 are usual,"),
                "the count is for HBA1 and HBA2 together and does not say which gene has the extra copy",
            ),
            Some(_) => {}
            None => ctx.sv_unread(
                gene,
                "the alpha-globin genes were not counted (step 35), so a deletion of this gene is not ruled out",
            ),
        }
    }
}

/// Step 35's read depth over the named deletions and recurrent regions.
fn interval_events(ctx: &mut Ctx<'_>, summary: &Value, hide: bool, out: &mut Events) {
    let changes = section(summary, "parascopy")
        .map(|d| list(d, &["cn_intervals", "changes"]))
        .unwrap_or_default();
    for c in changes {
        let (Some(locus), Some(chrom), Some(start), Some(end)) = (
            text(c, &["locus"]),
            text(c, &["chrom"]),
            int(get(c, &["start"])).and_then(|n| u64::try_from(n).ok()),
            int(get(c, &["end"])).and_then(|n| u64::try_from(n).ok()),
        ) else {
            continue;
        };
        let name = text(c, &["name"]).unwrap_or(locus);
        let named = NAMED_DELETIONS.iter().find(|(l, _)| *l == locus);
        let genes: Vec<String> = match named {
            Some((_, gene)) => vec![(*gene).to_owned()],
            // A region counts for the genes that lie whole inside it.
            None => ctx
                .panels
                .carrier
                .iter()
                .map(|g| &g.span)
                .chain(ctx.panels.sensitive.iter().map(|(g, _)| g))
                .filter(|g| g.chrom == chrom && g.start > start && g.end <= end)
                .map(|g| g.gene.clone())
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect(),
        };
        let zygosity = int(get(c, &["copies"]))
            .zip(int(get(c, &["expected"])))
            .and_then(|(n, e)| Zygosity::of_copies(n, e));
        for gene in genes {
            if COUNTED.contains(&gene.as_str()) || !ctx.sv_gene(&gene, hide) {
                continue;
            }
            if text(c, &["change"]) != Some("deletion") {
                ctx.leave_out_sv(
                    &gene,
                    &format!("a gain of read depth over {name}"),
                    &format!(
                        "read depth does not say where the extra copy lies or what it does to {gene}"
                    ),
                );
                continue;
            }
            let Some(zygosity) = zygosity.filter(|_| start < end) else {
                ctx.leave_out_sv(
                    &gene,
                    &format!("a loss of read depth over {name}"),
                    "the number of copies left is not one or none",
                );
                continue;
            };
            out.entry(gene.clone()).or_default().push(Event {
                chrom: chrom.to_owned(),
                start,
                end,
                zygosity,
                source: Source::Depth,
                support: 1,
                seen: match named {
                    Some(_) => format!("Read depth fits a known deletion of {gene} ({name})"),
                    None => format!(
                        "Read depth fits a deletion of a whole region that holds {gene} ({name})"
                    ),
                },
                evidence: match named {
                    Some(_) => ("E1", format!("A known carrier deletion: {name}")),
                    None => ("E3", format!("Loss of the whole gene in the region {name}")),
                },
                confidence: (
                    "unconfirmed",
                    "read depth alone (step 35); no breakpoint was read".to_owned(),
                ),
                limitations: vec![
                    "The position is the interval where read depth was measured, not the ends of the deletion. Read depth cannot tell apart deletions that cover the same interval.".to_owned(),
                ],
                origin: origin(summary, "parascopy", "35"),
            });
        }
    }
}

/// Overlapping events of a gene are one deletion: the best source states
/// it, and its limitations name what else was seen there.
fn merge(mut events: Vec<Event>) -> Vec<Event> {
    events.sort_by_key(|e| {
        (
            e.source,
            std::cmp::Reverse(e.support),
            std::cmp::Reverse(e.width()),
            e.start,
        )
    });
    let mut out: Vec<Event> = Vec::new();
    for e in events {
        match out.iter_mut().find(|o| o.overlaps(&e)) {
            Some(o) => o.limitations.push(format!(
                "Another reading of the same stretch: {} ({}).",
                e.seen,
                e.zygosity.parts().2
            )),
            None => out.push(e),
        }
    }
    out
}

/// A symbolic variant as OwnHealth's rule 10 wants it: `pos` is the base
/// before the deletion, `end` its last base.
fn variant(ctx: &Ctx<'_>, e: &Event) -> Result<Value, String> {
    let (refget, len) = ctx
        .panels
        .refget
        .get(&e.chrom)
        .ok_or_else(|| format!("{} is not a GRCh38 chromosome", e.chrom))?;
    if e.end > *len {
        return Err(format!("it ends past the end of {}", e.chrom));
    }
    let (copies, gt, zygosity) = e.zygosity.parts();
    let alt = match e.source {
        Source::Breakpoints => "<DEL>".to_owned(),
        Source::Counted | Source::Depth => format!("<CN{copies}>"),
    };
    Ok(obj([
        ("chrom", s(&e.chrom)),
        ("pos", Value::Int(i128::from(e.start.max(1)))),
        ("ref", s("N")),
        ("alt", s(&alt)),
        (
            "vrs_id",
            s(&vrs::copy_number_id(refget, e.start, e.end, copies)),
        ),
        ("end", Value::Int(i128::from(e.end))),
        ("copy_number", Value::Int(i128::from(copies))),
        ("sv_type", s("DEL")),
        (
            "genotype",
            obj([
                ("call_state", s("alt")),
                ("gt", s(gt)),
                ("zygosity", s(zygosity)),
            ]),
        ),
    ]))
}

/// One deletion as a fact. `second`: what else the file holds in the gene.
/// `Err`: why it is not a finding the file can state.
fn fact(ctx: &Ctx<'_>, gene: &str, e: &Event, second: Second, hide: bool) -> Result<Value, String> {
    let variant = variant(ctx, e)?;
    let carrier = ctx
        .panels
        .carrier_gene(gene)
        .filter(|c| c.span.overlaps(&e.chrom, e.start.max(1), e.end));
    let acmg = ctx.panels.acmg.iter().find(|(g, _)| g == gene);
    // The ACMG list says for which genes a structural variant counts.
    let reported = e.source == Source::Breakpoints && ctx.panels.acmg_sv.contains(gene);
    let mode = carrier.and_then(|c| inheritance(&c.inheritance));
    let recessive_het = mode == Some("AR") && e.zygosity == Zygosity::Het;
    let alone = recessive_het && second == Second::None;
    // One deleted copy of a gene in which one changed copy can matter by
    // itself is not a carrier result.
    let one_copy = carrier
        .filter(|_| recessive_het && second != Second::Found)
        .and_then(|c| OneCopy::of_row(gene, &c.inheritance, c.dominant.as_deref()));
    let category = match (reported, carrier) {
        (true, _) if !hide => "acmg_sf",
        (true, _) => "monogenic_pathogenic",
        (false, Some(_)) if alone && one_copy.is_none() => "carrier",
        (false, Some(_)) => "monogenic_pathogenic",
        (false, None) => {
            return Err(format!(
                "the ACMG list's rule for {gene} does not count a deletion on its own"
            ));
        }
    };
    let group = ctx.panels.sensitive_group(gene);
    if group.is_some()
        && !ctx
            .panels
            .overlaps_sensitive_span(&e.chrom, e.start.max(1), e.end)
    {
        return Err(format!(
            "outside OwnHealth's span of {gene}, which gates its lookups"
        ));
    }
    let disease = carrier
        .filter(|_| !reported)
        .map(|c| c.condition.split("; and ").next().unwrap_or_default());
    let whose = disease.unwrap_or("the condition");
    let on = match e.zygosity {
        Zygosity::Het => "one of the two copies",
        Zygosity::Hom => "both copies",
        Zygosity::Hemi => "the only copy",
    };
    let meaning = match (category, mode, e.zygosity) {
        ("acmg_sf", ..) => format!(
            "{gene} is on the ACMG secondary-findings list v3.3, so the result can matter for your own health."
        ),
        ("carrier", ..) => format!(
            "One changed copy of a recessive gene makes a carrier of {whose}, who usually does not have it. Ask a genetic counsellor about reproductive risk and whether testing a partner would help."
        ),
        (_, Some("AR"), Zygosity::Het) if !reported && one_copy.is_some() => format!(
            "One changed copy of {gene} {}, so this is not exported as a carrier finding. The gene is listed for a recessive condition too ({whose}): ask a genetic counsellor which one a deletion is known for, and whether testing a partner would help.{}",
            one_copy.map_or("can matter by itself", OneCopy::effect),
            if second == Second::Unsettled {
                format!(" The run also has a ClinVar match in {gene} that needs review first.")
            } else {
                String::new()
            }
        ),
        (_, Some("AR"), Zygosity::Het) if !reported && second == Second::Unsettled => format!(
            "The run also has a ClinVar match in {gene} that needs review first: its call, or the gene copy it sits on, has to be confirmed, or ClinVar lists it for another condition. Until then the file cannot say whether this deletion is the only disease-causing change in {gene}, so it is not exported as a carrier finding. Ask a clinician about both, because two changes on separate copies are the pattern seen in people who have {whose}."
        ),
        (_, Some("AR"), Zygosity::Het) if !reported => format!(
            "The file holds another disease-causing change in {gene}. If the two are on separate copies, this is the pattern seen in people who have {whose}. The run does not say which copies they are on, so ask a clinician about it."
        ),
        (_, Some("AR"), _) if !reported => format!(
            "In a recessive condition this is the pattern seen in people who have {whose}, so it can matter for your own health, not only for your children."
        ),
        (_, Some("XL"), Zygosity::Het) => format!(
            "{gene} is on the X chromosome and is listed for {whose}. People with one changed copy of an X-linked gene can have signs. Ask a clinician about health implications and how the change can be passed on."
        ),
        (_, Some("XL"), _) => format!(
            "{gene} is on the X chromosome and is listed for {whose}. With no working copy left, it can matter for your own health."
        ),
        _ => "It can matter for your own health.".to_owned(),
    };
    let summary = format!(
        "{}. It affects {on}. {meaning} This is a research result: confirm it with a clinical test that measures copy number, such as MLPA, before any decision.",
        e.seen
    );
    let mut limitations = e.limitations.clone();
    if !reported && !hide && acmg.is_some_and(|(_, i)| matches!(i.as_str(), "AD" | "SD")) {
        limitations.push(format!(
            "{gene} is also on the ACMG secondary-findings list for a condition that one changed copy can cause. That list's rule does not count a deletion on its own, so ask a clinician about it too."
        ));
    }
    let vrs_id = text(&variant, &["vrs_id"]).unwrap_or_default().to_owned();
    let mut fact = obj([
        ("id", s(&fact_id(category, gene, &vrs_id))),
        ("category", s(category)),
        ("gene", s(gene)),
        ("variants", Value::Array(vec![variant])),
        ("summary", s(&clean_text(&summary))),
    ]);
    let mode = if reported {
        acmg.and_then(|(_, i)| inheritance(i))
    } else {
        mode
    };
    let mut condition = obj([]);
    if let Some(name) = disease {
        put(&mut condition, "name", s(&clean_text(name)));
    }
    if let Some(mode) = mode {
        put(&mut condition, "inheritance", s(mode));
    }
    if condition != obj([]) {
        put(&mut fact, "condition", condition);
    }
    put(
        &mut fact,
        "evidence",
        obj([
            ("level", s(e.evidence.0)),
            ("native", s(&clean_text(&e.evidence.1))),
        ]),
    );
    put(
        &mut fact,
        "confidence",
        obj([
            ("level", s(e.confidence.0)),
            ("basis", s(&clean_text(&e.confidence.1))),
        ]),
    );
    put(
        &mut fact,
        "limitations",
        Value::Array(limitations.iter().map(|l| s(&clean_text(l))).collect()),
    );
    put(
        &mut fact,
        "sensitivity",
        super::clinvar::sensitivity(group, hide),
    );
    put(&mut fact, "confirm_clinically", Value::Bool(true));
    put(&mut fact, "origin", e.origin.clone());
    Ok(fact)
}

/// The structural facts, and what the coverage map says of the rest. Runs
/// after the ClinVar facts, which tell a second change in the same gene.
/// `chip`: a genotyping array, which reads no structural variant and for
/// which OwnHealth refuses one.
pub(super) fn structural_facts(
    ctx: &mut Ctx<'_>,
    dir: &Path,
    summary: &Value,
    chip: bool,
    exome: bool,
) {
    if chip {
        ctx.sv.unread = Some("a genotyping array does not read structural variants".to_owned());
        return;
    }
    let hide = secondary_findings::filtered(summary);
    let male = male_by_every_source(summary);
    ctx.sv.counted = COUNTED
        .iter()
        .chain(&["HBA1", "HBA2"])
        .map(|g| (*g).to_owned())
        .collect();
    let mut events = Events::new();
    annotsv_events(ctx, dir, summary, (hide, male), &mut events);
    if exome && ctx.sv.unread.is_none() {
        ctx.sv.unread = Some(
            "an exome reads few of the breakpoints of a structural variant, so one can be missed"
                .to_owned(),
        );
    }
    smn1_event(ctx, summary, &mut events);
    counted_events(ctx, summary, hide, &mut events);
    interval_events(ctx, summary, hide, &mut events);
    for (gene, events) in events {
        let events = merge(events);
        let second = match ctx.sv.sequence.get(&gene) {
            _ if events.len() > 1 => Second::Found,
            Some(true) => Second::Found,
            Some(false) => Second::Unsettled,
            None => Second::None,
        };
        for e in events {
            match fact(ctx, &gene, &e, second, hide) {
                Ok(f) => {
                    let id = text(&f, &["id"]).unwrap_or_default().to_owned();
                    if ctx.ids.insert(id) {
                        ctx.structural.push(f);
                    }
                }
                Err(why) => {
                    ctx.leave_out_sv(&gene, &format!("a deletion of {gene} ({})", e.at()), &why);
                }
            }
        }
    }
    limit_older(&mut ctx.structural, summary, |f| {
        match (text(f, &["origin", "step"]), text(f, &["gene"])) {
            (Some("05"), _) => &["annotsv"],
            (_, Some("SMN1")) => &["parascopy", "paralogs"],
            _ => &["parascopy"],
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn genotypes_count_the_copies_with_the_deletion() {
        assert_eq!(alt_copies("0/1"), Some((1, 2)));
        assert_eq!(alt_copies("1|1"), Some((2, 2)));
        assert_eq!(alt_copies("1"), Some((1, 1)));
        assert_eq!(alt_copies("0/0"), Some((0, 2)));
        assert_eq!(alt_copies("./1"), None);
        assert_eq!(alt_copies(""), None);
    }

    /// The map of the named deletions stays in step with the catalog.
    #[test]
    fn every_named_deletion_is_a_row_of_the_catalog() {
        for (locus, _) in NAMED_DELETIONS {
            assert_eq!(cn_locus(locus).id, locus);
        }
    }
}
