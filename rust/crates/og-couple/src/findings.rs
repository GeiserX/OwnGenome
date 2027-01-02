//! Each partner's carrier findings, one reader per step output: step 06's
//! ClinVar hits, step 19's Delly deletions, step 09's repeats, step 35's
//! SMN1 copy number and CYP21A2 table.

use crate::files::{each_line, info_get, int, is_digits, sample_vcf};
use crate::list::{CarrierList, GeneIndex, Inheritance};
use og_io::Utf8;
use og_pedigree::{Die, Par};
use og_steps::sv::{
    DEPTH_MIN_SIZE, Rdcn, Sex, SvKind, contig_lengths, delly_par, depth_contradicts,
    sample_call_holds,
};
use og_summary::collect::carrier::{gjb2_arg75trp, matches_condition};
use og_summary::collect::clinvar::{Condition, Floor, Hit, floor_values, names_dominant_condition};
use og_summary::collect::group_c::in_repeat_allele;
use og_summary::gene_place::Verdict;
use pycompat::json::Value;
use std::cell::Cell;
use std::collections::{BTreeSet, HashMap, HashSet};
use std::sync::LazyLock;

/// A structural variant is 50 bp or longer. A shorter Delly deletion is
/// left to the small-variant caller and counts only through ClinVar.
pub const SV_MIN_SIZE: i64 = 50;
/// A benign loss record of 1% or more (AnnotSV's own `-benignAF` default)
/// is a common deletion.
pub const COMMON_AF: f64 = 0.01;
/// A Delly deletion matches a common one when each covers at least half
/// of the other.
pub const COMMON_OVERLAP_PERCENT: i64 = 50;
/// Genes whose deletions are never set aside as common: the -a3.7 deletion is
/// common (gnomAD-SV v4.1 DEL_chr16_e447ef44, 5.47%) and causes HbH disease
/// in a child who also has a copy with both genes deleted (GeneReviews
/// NBK1435).
const COMMON_KEPT: [&str; 2] = ["HBA1", "HBA2"];
/// A Delly deletion longer than this needs read depth to show the loss
/// (`og_steps::sv::depth_contradicts`).
pub const DEPTH_MIN: i64 = DEPTH_MIN_SIZE;

/// How far, in bases, a short deletion's ends may sit from an exon end and
/// the next exon start and still match that intron: the exon BED's padding
/// and a few bases of breakpoint uncertainty.
pub const INTRON_SLACK: i64 = 10;
/// The repeat loci of the list: the smallest repeat count counted as a
/// carrier finding, and the repeat unit.
const REPEATS: [(&str, i64, &str); 2] = [("FMR1", 55, "CGG"), ("FXN", 66, "GAA")];
/// GRCh38's pseudoautosomal regions as a BED (0-based start, end), the rows
/// of `assets/par_grch38.bed`: the screen's PARs when no `--par-bed` is
/// given, so a male's call in PAR1 is never read as hemizygous.
pub const GRCH38_PAR: [(&str, i64, i64); 4] = [
    ("chrX", 10000, 2781479),
    ("chrX", 155701382, 156030895),
    ("chrY", 10000, 2781479),
    ("chrY", 56887902, 57217415),
];

/// The pseudoautosomal regions the screen reads: the `--par-bed` file, or
/// GRCh38's when none is given.
pub enum Pars {
    File(Par),
    Grch38,
}

impl Pars {
    pub fn read(path: Option<&str>) -> Result<Pars, Die> {
        Ok(match path {
            Some(p) => Pars::File(Par::read(Some(p))?),
            None => Pars::Grch38,
        })
    }

    /// Whether the 1-based `pos` on `chrom` is in a PAR.
    pub fn contains(&self, chrom: &str, pos: i64) -> bool {
        match self {
            Pars::File(p) => p.contains(chrom, pos),
            Pars::Grch38 => GRCH38_PAR
                .iter()
                .any(|&(c, s, e)| c == chrom && s < pos && pos <= e),
        }
    }
}

/// One carrier finding of one person in one gene.
#[derive(Debug, Clone, PartialEq)]
pub struct Finding {
    pub gene: String,
    pub text: String,
    /// On how many of the person's copies: 1 or 2.
    pub copies: u8,
    /// The name of a low-function allele of the list's severity column: it
    /// counts only beside a full loss of function in the partner.
    pub hypomorph: Option<String>,
    /// A call below step 06's floor (GQ or DP): it still counts, marked.
    pub low: bool,
    /// A single condition from an unambiguous P/LP ClinVar record.
    pub condition: Option<Condition>,
    /// An allele that always needs a condition-specific review (GJB2
    /// p.Arg75Trp), whatever conditions ClinVar names for it. It never
    /// supports a transmission model and has no `condition`.
    pub review_allele: bool,
    /// FMR1 CGG evidence has its own transmission rules.
    pub fmr1_repeat: Option<usize>,
    /// Expanded FMR1 alleles whose interval lies in the premutation band.
    pub fmr1_premutations: u8,
    /// Sample call passed filter and quality eligibility (before the
    /// complete-genotype check).
    pub call_eligible: bool,
    /// A complete genotype eligible for a transmission model.
    pub modelable_gt: bool,
    /// Provenance of a half of a split 1/2 call (`1/.` or `./1`), from
    /// step 06's `PGP_SPLIT_FROM` (`CHR|POS|REF|ALT|USED_ALT_IDX`):
    /// `(origin_record, used_alt_idx, alt_is_first_in_gt)`. Two halves
    /// prove separate copies only when they share the same multiallelic
    /// `origin_record`, carry different `used_alt_idx` values, and place
    /// the alt allele in opposite halves of the GT (`1/.` vs `./1`).
    pub split_half: Option<(String, String, bool)>,
    /// Step 06's cDNA read check of a ClinVar hit; `None` for any other
    /// finding.
    pub cdna: Option<Cdna>,
    /// FMR1 or FXN alleles whose whole interval lies at the expanded
    /// threshold or more on a call with FILTER PASS or `.`: an expansion the
    /// evidence supports, also when another allele of the call is unresolved.
    pub repeat_expanded: u8,
    /// Evidence with no change it supports (an FXN call that is only
    /// unresolved): shown for review, never counted as carrying a change.
    pub unconfirmed: bool,
}

impl Finding {
    pub fn new(gene: &str, text: String, copies: u8) -> Finding {
        Finding {
            gene: gene.to_owned(),
            text,
            copies,
            hypomorph: None,
            low: false,
            condition: None,
            review_allele: false,
            fmr1_repeat: None,
            fmr1_premutations: 0,
            call_eligible: false,
            modelable_gt: false,
            split_half: None,
            cdna: None,
            repeat_expanded: 0,
            unconfirmed: false,
        }
    }
}

/// How many copies a call carries, as the reports word it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Zygosity {
    Het,
    Hom,
    Hemizygous,
    /// A call with a reference allele and an alt one on a male's chrX or
    /// chrY outside the PARs, where he has one copy: mismapping from a
    /// homologous segment, mosaicism, an extra sex chromosome or a sex
    /// mix-up, never evidence of a hemizygous change. Never modeled.
    MaleSexChromHet,
}

impl Zygosity {
    pub fn word(self) -> &'static str {
        match self {
            Zygosity::Het => "het",
            Zygosity::Hom => "hom",
            Zygosity::Hemizygous => "hemizygous",
            Zygosity::MaleSexChromHet => {
                "heterozygous call on a male X or Y outside the PARs (unexpected for one copy: \
                 check the call or the sex chromosomes)"
            }
        }
    }

    /// The copies a finding of this zygosity is on. A male's mixed call on
    /// his one X or Y is one alt allele seen, not two copies.
    pub fn copies(self) -> u8 {
        match self {
            Zygosity::Het | Zygosity::MaleSexChromHet => 1,
            Zygosity::Hom | Zygosity::Hemizygous => 2,
        }
    }
}

fn sex_chrom(chrom: &str) -> bool {
    matches!(chrom, "chrX" | "chrY")
}

/// The zygosity of a GT, or `None` when it carries no alt allele. A `.`
/// allele still counts in the ploidy: step 06 splits a GT 1/2 record into
/// `./1` halves, and each half is one copy, never hom. A haploid call on an
/// autosome (GT `1`) is one copy too: nothing shows that the other copy
/// carries the change. So is a haploid call in a PAR, where a male has two
/// copies as on an autosome.
pub fn zygosity(gt: &str, chrom: &str, sex: Option<&str>, in_par: bool) -> Option<Zygosity> {
    let alleles: Vec<&str> = gt.split(['/', '|']).filter(|a| !a.is_empty()).collect();
    let alt = alleles.iter().filter(|a| !matches!(**a, "0" | ".")).count();
    if alt == 0 {
        return None;
    }
    if sex_chrom(chrom) && sex == Some("male") && !in_par {
        // Hemizygous only when every called allele is alt; a reference
        // allele beside an alt one is not what one copy can give.
        return Some(if alleles.contains(&"0") {
            Zygosity::MaleSexChromHet
        } else {
            Zygosity::Hemizygous
        });
    }
    if alleles.len() == 1 {
        return Some(if sex_chrom(chrom) && !in_par {
            Zygosity::Hemizygous
        } else {
            Zygosity::Het
        });
    }
    Some(if alt == alleles.len() {
        Zygosity::Hom
    } else {
        Zygosity::Het
    })
}

/// One alt allele and one missing one: `1/.`, `./1`, `1|.`.
/// Original multiallelic record provenance written by step 06's
/// `bcftools norm --old-rec-tag PGP_SPLIT_FROM` (`CHR|POS|REF|ALT|USED_ALT_IDX`).
/// Returns `(origin_record, used_alt_idx)` only when the original record was
/// multiallelic (`ALT` contains `,`), `POS` and `USED_ALT_IDX` are positive
/// whole numbers, and all five fields are non-empty.
fn split_origin(info: &str) -> Option<(String, String)> {
    og_clinvar::parse_split_origin(info_get(info, "PGP_SPLIT_FROM")?)
}

fn half_call(gt: &str) -> bool {
    let b = gt.as_bytes();
    if b.len() != 3 || !matches!(b[1], b'/' | b'|') {
        return false;
    }
    let alt = |c: u8| (b'1'..=b'9').contains(&c);
    (alt(b[0]) && b[2] == b'.') || (b[0] == b'.' && alt(b[2]))
}

/// A haploid call: one allele, as `1`.
fn haploid(gt: &str) -> bool {
    !gt.is_empty() && !gt.contains(['/', '|'])
}

/// Step 06 gets aggregate VCV classification. Require one named or identified
/// condition before treating it as evidence for an explicit gene–disease pair.
fn single_condition(hit: &Hit) -> Option<Condition> {
    if !matches!(
        hit.significance.as_str(),
        "Pathogenic" | "Likely pathogenic" | "Pathogenic/Likely pathogenic"
    ) {
        return None;
    }
    let mut conditions = hit
        .conditions
        .as_deref()?
        .iter()
        .filter(|c| !c.placeholder() || (c.name.is_empty() && !c.ids.is_empty()));
    let condition = conditions.next()?;
    conditions.next().is_none().then(|| condition.clone())
}

/// The mark of a call below step 06's floor, or one its filter or its reads
/// put in doubt, as the reports word it.
fn low_text(h: &Hit) -> String {
    let vals: Vec<String> = [("GQ", h.gq), ("DP", h.dp)]
        .iter()
        .filter_map(|(k, v)| v.map(|v| format!("{k} {v}")))
        // A part's place in a gene that a sample can have withheld is not
        // another gene's to give.
        .chain(h.call_doubt.as_deref().map(|why| {
            og_summary::collect::clinvar::part_doubt_where(why, |chrom, first, last| {
                !og_summary::secondary_findings::hides_region(chrom, first, last)
            })
        }))
        .collect();
    format!("low-confidence call ({}): check the reads", vals.join(", "))
}

/// `1 star`, `2 stars`.
fn stars_text(n: u8) -> String {
    format!("{n} star{}", if n == 1 { "" } else { "s" })
}

/// V281L (p.Val282Leu) keeps part of the enzyme's activity. The milder of
/// a child's two CYP21A2 alleles sets the form of the disease (Speiser et
/// al. 2018, doi:10.1210/jc.2018-01865), so V281L points to non-classic CAH.
const V281L_NOTE: &str = "V281L (p.Val282Leu) is a non-classic (mild) CYP21A2 allele: a child with V281L and another CYP21A2 disease allele usually has non-classic (mild) CAH, not classic CAH";

/// Qualified note when V281L appears alongside other CYP21A2 conversion sites.
const V281L_MIXED_NOTE: &str = "V281L (p.Val282Leu) alone is a non-classic (mild) CYP21A2 allele, but other conversion sites are also listed and short reads do not resolve whether they share one allele; if V281L sits on the same allele as a severe site, the mild-form interpretation does not apply";

/// A ClinVar hit at step 35's V281L site with the pseudogene base.
fn cyp21a2_v281l(hit: &Hit) -> bool {
    static SITE: LazyLock<(String, og_cn::catalog::PsvSite)> =
        LazyLock::new(|| cyp21a2_site("PSV_V281L"));
    at_site(hit, &SITE)
}

/// Step 35's CYP21A2 site `name`, with the gene's chromosome.
fn cyp21a2_site(name: &str) -> (String, og_cn::catalog::PsvSite) {
    let row = include_str!(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../bin/cn_loci.tsv"
    ))
    .lines()
    .find(|row| row.starts_with("CYP21A2\t"))
    .expect("the bundled copy-number catalog contains CYP21A2");
    let locus = og_cn::catalog::parse_row(&row.split('\t').collect::<Vec<_>>())
        .expect("the bundled CYP21A2 catalog row is valid");
    let site = locus
        .psv
        .into_iter()
        .find(|site| site.name == name)
        .expect("CYP21A2 defines the PSV");
    (locus.chrom, site)
}

fn at_site(hit: &Hit, (chrom, site): &(String, og_cn::catalog::PsvSite)) -> bool {
    plain_chrom(&hit.chrom) == plain_chrom(chrom)
        && i64::try_from(hit.pos).ok() == Some(site.gene_pos + 1)
        && hit.reference.as_bytes().eq_ignore_ascii_case(&site.gene)
        && hit.alt.as_bytes().eq_ignore_ascii_case(&site.pseudo)
}

/// Q318X as defined by step 35's GRCh38 CYP21A2 PSV catalog.
fn cyp21a2_q318x(hit: &Hit) -> bool {
    static SITE: LazyLock<(String, og_cn::catalog::PsvSite)> =
        LazyLock::new(|| cyp21a2_site("PSV_Q318X"));
    at_site(hit, &SITE)
}

/// How near a gene that a sample can have withheld a hit gets no estimate.
/// Step 06 names calls up to 10 bases from a hit, and a call this long can
/// reach such a gene from there. A longer one is not used at all: the hit
/// reads as it does without that call.
const WITHHELD_MARGIN_BP: u64 = 2_000;
/// Said of every hit that near, whatever was called beside it: what is not
/// shown there must not be told from the estimate.
const NEAR_WITHHELD: &str = "; no genotype estimate: the hit lies beside a gene that a sample can have withheld, and this screen does not say what was called there";
/// Said of a hit of such a gene itself, for a called neighbour whose place is
/// not given. The gene's own rows leave a report that withholds it.
const PLACE_NOT_GIVEN: &str = "; another called variant lies nearby and may affect how the ClinVar result is interpreted (see this person's own ClinVar results)";

/// Whether the INFO tag names an allele. Without `all`, one whose REF touches a
/// gene that a sample can have withheld does not count.
fn names_allele(info: &str, tag: &str, all: bool) -> bool {
    info_get(info, tag).is_some_and(|value| {
        value.split('|').any(|key| {
            let mut f = key.split(':');
            let (Some(chrom), Some(pos), Some(reference)) = (f.next(), f.next(), f.next()) else {
                return true;
            };
            all || pos.parse().map_or(true, |first: u64| {
                let last = first.saturating_add((reference.len() as u64).saturating_sub(1));
                !og_summary::secondary_findings::hides_region(chrom, first, last)
            })
        })
    })
}

/// Whether the hit is near a gene that a sample can have withheld.
fn near_withheld(h: &Hit) -> bool {
    u64::try_from(h.pos).is_ok_and(|first| {
        let last = first + (h.reference.len() as u64).saturating_sub(1);
        og_summary::secondary_findings::hides_region(
            &h.chrom,
            first.saturating_sub(WITHHELD_MARGIN_BP),
            last + WITHHELD_MARGIN_BP,
        )
    })
}

/// Step 06's hits of one person.
pub struct Clinvar {
    pub findings: Vec<Finding>,
    /// Every hit, in a listed gene or not.
    pub total: usize,
    /// Evidence that cannot establish carrier status on its own, including
    /// low-function alleles, pseudodeficiency alleles, and unassigned Q318X.
    pub aside: Vec<String>,
    /// The file declares genotyping array data (chip-to-vcf): only the
    /// array's preselected sites were tested, hit or no hit.
    pub array: bool,
}

/// The words a finding the cDNA read check flagged carries.
pub const CDNA_FLAG: &str = ", flagged by step 06's cDNA read check: possible cDNA/transgene contamination, check the reads";

pub use og_summary::collect::cdna_check::{Cdna, CdnaCheck};

/// Step 06's hits in listed genes. Preserve uncertain and low-function
/// alleles for review without using them in a transmission model. A hit
/// the cDNA read check flagged stays a finding, marked low-confidence and
/// not modelled: its reads may come from contaminating cDNA or vector DNA,
/// not from the genome. A hit it did not check stays a finding, marked.
pub fn clinvar(
    path: &str,
    sample: &str,
    list: &CarrierList,
    sex: Option<&str>,
    par: &Pars,
    checks: &CdnaCheck,
) -> Result<Clinvar, Die> {
    let mut out = Clinvar {
        findings: Vec::new(),
        total: 0,
        aside: Vec::new(),
        array: false,
    };
    let mut held_genes = HashSet::new();
    let floor = Cell::new(Floor::default());
    let array = Cell::new(false);
    let leading_phase = Cell::new(false);
    let metadata = |line: &str| {
        if let Some(version) = line.strip_prefix("##fileformat=VCFv4.") {
            leading_phase.set(version.parse::<u32>().is_ok_and(|minor| minor >= 4));
        }
        if og_summary::collect::clinvar::array_source(line) {
            array.set(true);
        }
        if line.starts_with("##PGP_CALL_FLOOR=") {
            let mut values = floor.get();
            floor_values(line, false, &mut values);
            floor.set(values);
        }
    };
    let record = |r: &[&str], column: usize| {
        let selected = r[..9].iter().copied().chain([r[column]]);
        let owned: Vec<String> = selected.map(str::to_owned).collect();
        let h = Hit::parse_with_source(&owned, floor.get(), array.get())
            .map_err(|e| Die::one(format!("{path}: {e}")))?;
        let sample_field = |field: &str| {
            r[8].split(':')
                .zip(r[column].split(':'))
                .find_map(|(key, value)| (key == field).then_some(value))
        };
        let gt = sample_field("GT").ok_or_else(|| {
            Die::one(format!(
                "{path}: ClinVar VCF for {sample} not assessed: missing GT"
            ))
        })?;
        // VCF 4.4 added a phasing indicator before the first allele. Strip
        // just that indicator so malformed internal separators still fail.
        let gt = if leading_phase.get() {
            gt.strip_prefix(['/', '|']).unwrap_or(gt)
        } else {
            gt
        };
        let allele_count = r[4].split(',').count();
        if !gt.split(['/', '|']).all(|a| {
            a == "."
                || a.parse::<usize>()
                    .is_ok_and(|n| n <= allele_count && n.to_string() == a)
        }) {
            return Err(Die::one(format!(
                "{path}: ClinVar VCF for {sample} not assessed: invalid GT"
            )));
        }
        let has_alt = gt.split(['/', '|']).any(|a| !matches!(a, "." | "0"));
        if !has_alt {
            return Ok(());
        }
        out.total += 1;
        let pos = i64::try_from(h.pos)
            .map_err(|_| Die::one(format!("{path}: POS {} is out of range", h.pos)))?;
        let Some(z) = zygosity(gt, &h.chrom, sex, par.contains(&h.chrom, pos)) else {
            return Ok(());
        };
        let modelable_gt = allele_count == 1
            && match z {
                Zygosity::Het => matches!(gt, "0/1" | "1/0" | "0|1" | "1|0"),
                Zygosity::Hom => matches!(gt, "1/1" | "1|1"),
                Zygosity::Hemizygous => sex == Some("male") && matches!(gt, "1" | "1/1" | "1|1"),
                Zygosity::MaleSexChromHet => false,
            };
        let variant = format!("{}:{} {}>{}", h.chrom, h.pos, h.reference, h.alt);
        let check = checks.of(&(h.chrom.clone(), h.pos, h.reference.clone(), h.alt.clone()));
        let flagged = check == Cdna::Flagged;
        let mut low = if h.low_confidence {
            format!(", {}", low_text(&h))
        } else {
            String::new()
        };
        match &check {
            Cdna::Clear => {}
            Cdna::Flagged => low.push_str(CDNA_FLAG),
            Cdna::NotChecked(why) => {
                low.push_str(&format!(
                    ", not checked by step 06's cDNA read check ({why})"
                ));
            }
        }
        // A hit set aside for another reason keeps the cDNA flag too.
        let cdna = if flagged { CDNA_FLAG } else { "" };
        for g in h.gene.split(',') {
            let Some(gene) = list.get(g) else { continue };
            // GENEINFO can name genes that only overlap the one the variant
            // changes (FBXO11 variants also carry MSH6): as in the carrier
            // list of the reports, no risk is drawn from it for this gene.
            let dominant = gene.inheritance == Inheritance::Ar
                && h.conditions
                    .iter()
                    .flatten()
                    .any(|c| names_dominant_condition(&c.name));
            let verdict = h.verdict(g, |c| {
                !dominant && matches_condition(g, &gene.condition, &c.name)
            });
            if h.call_evidence.is_some() && !matches!(verdict, Verdict::Held(_)) {
                held_genes.insert(gene.name.as_str());
            }
            // Step 06's PGP_NEIGHBOUR scoped to this gene: build before any
            // early return so Q318X, held calls, hypomorphs and known alleles
            // keep the note and never fit a genotype model.
            let near_note = h.neighbour_for_gene(g);
            // The screen lists this gene for everyone, but a place in a gene
            // that a sample can have withheld is not given here, not even
            // for a hit of that gene: no partner's choice is known.
            let shown = near_note
                .as_deref()
                .and_then(og_summary::secondary_findings::shown_neighbour);
            let own_withheld = og_summary::secondary_findings::hides(g);
            let mut near = shown
                .as_ref()
                .map_or_else(String::new, |n| format!("; {n}"));
            if own_withheld && shown != near_note {
                near.push_str(PLACE_NOT_GIVEN);
            }
            // The place of the hit alone decides: a call in such a gene changes
            // neither the words nor the estimate, however long it is.
            let held = !own_withheld && near_withheld(&h);
            let linked = if own_withheld { &near_note } else { &shown }.is_some()
                || ["PGP_PART_OF", "PGP_ONE_ALLELE"]
                    .iter()
                    .any(|tag| names_allele(r[7], tag, own_withheld));
            // A ClinVar classification describes the sequence change. Short
            // reads cannot place it on the sole CYP21A2 copy of a chromosome.
            if g == "CYP21A2" && cyp21a2_q318x(&h) {
                let mut note = format!(
                    "{variant} in CYP21A2 (Q318X), {}. Carrier status requires CYP21A2 copy assignment",
                    h.significance
                );
                if let Some(reason) = h.call_evidence {
                    note.push_str(". ");
                    note.push_str(reason);
                }
                note.push_str(cdna);
                note.push_str(&near);
                out.aside.push(note);
                continue;
            }
            if let Some(reason) = h.call_evidence {
                let place = match &verdict {
                    Verdict::Held(note) => format!("{note}. "),
                    Verdict::Counts(_) => String::new(),
                };
                out.aside.push(format!(
                    "{variant} {} in {g}: {place}{reason}{cdna}{near}",
                    z.word()
                ));
                continue;
            }
            if let Some(sev) = gene.alleles.get(&h.key()) {
                let kind = sev.kind.as_deref().unwrap_or("");
                // A hypomorph's finding below carries the flag itself. The
                // neighbour note stays here too: a gene with no second hit
                // prints only this line.
                out.aside.push(format!(
                    "{variant} {} in {g}: {}, a {kind} allele{}{}",
                    z.word(),
                    sev.name,
                    if kind == "hypomorph" { "" } else { cdna },
                    near
                ));
                if kind == "hypomorph" {
                    let mut text = format!(
                        "{variant} {}, {}, a hypomorph allele{low}{near}",
                        z.word(),
                        sev.name
                    );
                    if g == "CYP21A2" && cyp21a2_v281l(&h) {
                        text.push_str("; ");
                        text.push_str(V281L_NOTE);
                    }
                    let mut f = Finding::new(g, text, z.copies());
                    f.hypomorph = Some(sev.name.clone());
                    f.low = h.low_confidence || flagged;
                    f.cdna = Some(check.clone());
                    out.findings.push(f);
                }
                continue;
            }
            let shared = match verdict {
                Verdict::Counts(note) => note,
                Verdict::Held(note) => {
                    out.aside
                        .push(format!("{variant} {} in {g}: {note}{cdna}{near}", z.word()));
                    continue;
                }
            };
            let ident = match r[2] {
                "." | "" => String::new(),
                id => format!(", ClinVar {id}"),
            };
            // A split half call counts as het (one copy) but reads as the
            // other reports word it.
            let words = if z == Zygosity::Het && half_call(gt) {
                format!("one copy, other copy not called ref ({gt})")
            } else if z == Zygosity::Het && haploid(gt) {
                format!("one copy, a haploid call ({gt})")
            } else {
                z.word().to_owned()
            };
            let names = h
                .conditions
                .iter()
                .flatten()
                .filter(|c| !c.placeholder())
                .map(|c| c.name.as_str())
                .collect::<Vec<_>>()
                .join(" / ");
            let cond = if names.is_empty() {
                String::new()
            } else {
                format!(", {names}")
            };
            let mut text = format!(
                "{variant} {words}, {}, {}{ident}{cond}{low}{near}",
                h.significance,
                stars_text(h.stars)
            );
            if g == "CYP21A2" && cyp21a2_v281l(&h) {
                text.push_str("; ");
                text.push_str(V281L_NOTE);
            }
            if let Some(note) = shared {
                text.push_str("; ");
                text.push_str(&note);
            }
            if held {
                text.push_str(NEAR_WITHHELD);
            }
            let mut f = Finding::new(g, text, z.copies());
            f.low = h.low_confidence || flagged;
            f.cdna = Some(check.clone());
            if z == Zygosity::Het
                && half_call(gt)
                && let Some((origin, alt_idx)) = split_origin(r[7])
            {
                f.split_half = Some((origin, alt_idx, !gt.starts_with('.')));
            }
            let call_eligible = h.gq.is_some()
                && h.dp.is_some()
                && matches!(r[6], "PASS" | ".")
                && sample_field("FT").is_none_or(|ft| matches!(ft, "" | "PASS" | "."))
                // A linked or neighbouring call may change the allele the
                // record classifies.
                && !linked
                && !held
                // The joined row does not verify that its parts are in cis.
                && info_get(r[7], "PGP_JOINED_FROM").is_none();
            f.call_eligible = call_eligible;
            // A hit the cDNA read check flagged is shown but never modelled.
            f.modelable_gt = modelable_gt && call_eligible && !flagged;
            // No transmission is modelled for p.Arg75Trp from its names.
            f.review_allele = h.gene.split(',').any(|gene| {
                gjb2_arg75trp(gene, &[r[2], r[7]], &h.chrom, h.pos, &h.reference, &h.alt)
            });
            if !f.review_allele && !h.gene.contains(',') {
                f.condition = single_condition(&h);
            }
            out.findings.push(f);
        }
        Ok(())
    };
    sample_vcf(path, sample, false, metadata, record)?;
    out.array = array.get();
    // A held alternate can leave the supported genotype insufficient for
    // a transmission model, even though the supported finding still counts.
    for finding in &mut out.findings {
        if held_genes.contains(finding.gene.as_str()) {
            finding.modelable_gt = false;
            finding.call_eligible = false;
        }
    }
    Ok(out)
}

/// Coding-transcript exons grouped by chromosome and gene, in BED coordinates.
type ExonSpans = (Vec<i64>, Vec<i64>);
pub struct Exons {
    spans: HashMap<String, HashMap<String, ExonSpans>>,
    pub has_unnamed: bool,
}

impl Exons {
    pub fn read(path: &str) -> Result<Exons, Die> {
        let mut by: HashMap<(String, String), Vec<(i64, i64)>> = HashMap::new();
        let mut has_unnamed = false;
        each_line(path, Utf8::Replace, |line| {
            if line.trim().is_empty()
                || line.starts_with('#')
                || line.starts_with("track ")
                || line.starts_with("browser ")
            {
                return Ok(());
            }
            let c: Vec<&str> = line.split('\t').collect();
            if c.len() < 3 {
                has_unnamed = true;
                return Ok(());
            }
            let s = int(c[1].trim(), path)?;
            let e = int(c[2].trim(), path)?;
            if s < 0 || e <= s {
                return Err(Die::one(format!("{path}: invalid exon span {s}-{e}")));
            }
            // The setup BED keeps these coordinates for the cDNA reader.
            // They are outside the coding-transcript coverage assessment.
            if c.get(3).is_some_and(|name| name.trim() == "noncoding") {
                return Ok(());
            }
            let Some(gene) = c
                .get(3)
                .map(|name| name.trim())
                .filter(|name| !matches!(*name, "." | ""))
            else {
                has_unnamed = true;
                return Ok(());
            };
            by.entry((plain_chrom(c[0]).to_owned(), gene.to_owned()))
                .or_default()
                .push((s, e));
            Ok(())
        })?;
        let mut merged = HashMap::<String, HashMap<String, ExonSpans>>::new();
        for ((chrom, gene), mut iv) in by {
            iv.sort_unstable();
            let mut m: Vec<(i64, i64)> = Vec::new();
            for (s, e) in iv {
                match m.last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => m.push((s, e)),
                }
            }
            merged
                .entry(chrom)
                .or_default()
                .insert(gene, m.into_iter().unzip());
        }
        Ok(Exons {
            spans: merged,
            has_unnamed,
        })
    }

    pub fn has_gene_names(&self) -> bool {
        !self.spans.is_empty()
    }

    /// Whether the half-open [s0, e0) is one intron of this gene: it starts
    /// within `slack` bases of the end of one merged exon and ends within
    /// `slack` bases of the start of the next.
    pub fn intron_match(&self, chrom: &str, gene: &str, s0: i64, e0: i64, slack: i64) -> bool {
        let Some((starts, ends)) = self
            .spans
            .get(plain_chrom(chrom))
            .and_then(|by| by.get(gene))
        else {
            return false;
        };
        ends.iter()
            .zip(starts.iter().skip(1))
            .any(|(&e, &s)| (s0 - e).abs() <= slack && (e0 - s).abs() <= slack)
    }

    /// How many merged exons for this gene overlap the half-open [s0, e0).
    pub fn hit(&self, chrom: &str, gene: &str, s0: i64, e0: i64) -> usize {
        let Some((starts, ends)) = self
            .spans
            .get(plain_chrom(chrom))
            .and_then(|by| by.get(gene))
        else {
            return 0;
        };
        let i = ends.partition_point(|&e| e <= s0);
        starts[i..].iter().take_while(|&&s| s < e0).count()
    }
}

fn plain_chrom(c: &str) -> &str {
    c.strip_prefix("chr").unwrap_or(c)
}

/// AnnotSV's benign loss set: per chromosome (without `chr`), the records
/// of [`COMMON_AF`] or more, sorted.
pub struct Benign {
    by: HashMap<String, Vec<(i64, i64)>>,
    /// How many records are common.
    pub count: usize,
}

impl Benign {
    /// Reads the BED (chrom, start, end, source, coordinates, AF). A record
    /// without a numeric frequency is not taken as common. Nor is a dbVar
    /// record: AnnotSV gives each one the frequency 0.01 because dbVar gives
    /// none (AnnotSV-benignsv.tcl, checkdbVar_benignFile), a placeholder
    /// and not a measured frequency.
    pub fn read(path: &str) -> Result<Benign, Die> {
        let mut by: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
        let mut count = 0;
        each_line(path, Utf8::Replace, |line| {
            let c: Vec<&str> = line.split('\t').collect();
            if c.len() < 6
                || line.starts_with('#')
                || line.starts_with("track")
                || !is_digits(c[1])
                || !is_digits(c[2])
            {
                return Ok(());
            }
            if c[3] == "dbVar" {
                return Ok(());
            }
            let Ok(af) = pycompat::num::parse_float(c[5]) else {
                return Ok(());
            };
            if af >= COMMON_AF {
                by.entry(plain_chrom(c[0]).to_owned())
                    .or_default()
                    .push((int(c[1], path)?, int(c[2], path)?));
                count += 1;
            }
            Ok(())
        })?;
        for v in by.values_mut() {
            v.sort_unstable();
        }
        Ok(Benign { by, count })
    }

    /// Whether the 0-based half-open `[s0, e0)` and a common deletion each
    /// cover at least half of the other.
    pub fn matches(&self, chrom: &str, s0: i64, e0: i64) -> bool {
        let Some(rows) = self.by.get(plain_chrom(chrom)) else {
            return false;
        };
        let size = e0 - s0;
        // A match is at most twice as long, so it starts no earlier than that.
        let from = rows.partition_point(|r| r.0 < s0 - size * 100 / COMMON_OVERLAP_PERCENT - 1);
        rows[from..]
            .iter()
            .take_while(|r| r.0 < e0)
            .any(|&(bs, be)| {
                let ov = e0.min(be) - s0.max(bs);
                ov > 0
                    && ov * 100 >= COMMON_OVERLAP_PERCENT * size
                    && ov * 100 >= COMMON_OVERLAP_PERCENT * (be - bs)
            })
    }
}

/// The Delly deletions set aside over an exon of a listed gene.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct DellySkips {
    /// Shorter than [`SV_MIN_SIZE`].
    pub short: usize,
    /// Longer than [`DEPTH_MIN_SIZE`], and read depth does not show the loss.
    pub no_loss: usize,
    /// Matching a common deletion of the benign set.
    pub common: usize,
    /// The listed genes with an exon in one of the `common` deletions.
    pub common_genes: BTreeSet<String>,
    /// Counted but flagged: a short deletion that matches one intron of the
    /// gene, the signature of a processed pseudogene or cDNA.
    pub intron: usize,
}

/// `re.search(r"(?:^|;)KEY=(VALUE)", info)`: the first `KEY=` segment
/// whose value has a match for `value` (the matched part).
fn info_first<'a>(info: &'a str, key: &str, value: fn(&str) -> &str) -> Option<&'a str> {
    info.split(';').find_map(|kv| {
        let v = kv.strip_prefix(key)?.strip_prefix('=')?;
        let m = &v[..value(v).len()];
        (!m.is_empty()).then_some(m)
    })
}

/// `[^;]+`: a segment's value is all of it.
fn whole(v: &str) -> &str {
    v
}

/// `\d+`: the leading digits.
fn digits(v: &str) -> &str {
    &v[..v.bytes().take_while(u8::is_ascii_digit).count()]
}

fn sv_sex(sex: Option<&str>) -> Sex {
    match sex {
        Some("male") => Sex::Male,
        Some("female") => Sex::Female,
        _ => Sex::Unknown,
    }
}

/// PASS Delly deletions overlapping a named coding-transcript exon, and
/// the counts of calls set aside. Overlap alone is candidate evidence.
pub fn delly(
    path: &str,
    sample: &str,
    index: &GeneIndex,
    exons: &Exons,
    sex: Option<&str>,
    par: &Pars,
    benign: Option<&Benign>,
) -> Result<(Vec<Finding>, DellySkips), Die> {
    let mut out = Vec::new();
    let mut skip = DellySkips::default();
    // Contig lengths from the header: a call near a chromosome end or with
    // reference gaps in its windows needs read-bearing length correction
    // (`Rdcn::from_format_corrected`).
    let contigs = std::cell::RefCell::new(std::collections::HashMap::<String, i64>::new());
    let genes_hit = |chrom: &str, pos: i64, end: i64| -> Vec<&str> {
        let mut genes = index.overlapping(chrom, pos + 1, end);
        genes.retain(|&(gs, ge, g)| exons.hit(chrom, g, pos.max(gs - 1), end.min(ge)) > 0);
        genes.into_iter().map(|(_, _, g)| g).collect()
    };
    let over_exon = |chrom: &str, pos: i64, end: i64| !genes_hit(chrom, pos, end).is_empty();
    let record = |r: &[&str], column: usize| {
        if r[6] != "PASS" {
            return Ok(());
        }
        let svtype = info_first(r[7], "SVTYPE", whole);
        let end = info_first(r[7], "END", digits);
        let (Some("DEL"), Some(end)) = (svtype, end) else {
            return Ok(());
        };
        let fmt: Vec<&str> = r[8].split(':').collect();
        let vals: Vec<&str> = r[column].split(':').collect();
        let call_field = |key| {
            fmt.iter()
                .position(|&name| name == key)
                .and_then(|i| vals.get(i).copied())
                .unwrap_or_default()
        };
        let gt = call_field("GT");
        if !sample_call_holds(gt, call_field("FT")) {
            return Ok(());
        }
        let chrom = r[0];
        let pos = int(r[1], path)?;
        let end = int(end, path)?;
        let depth_in_par = delly_par(chrom, pos, end, |chr, offset| par.contains(chr, offset));
        let size = end - pos;
        if size < SV_MIN_SIZE {
            skip.short += usize::from(over_exon(chrom, pos, end));
            return Ok(());
        }
        // Read depth must show the loss of a long deletion: RDCN below the
        // copies a normal region has (og_steps::sv::depth_contradicts).
        if depth_contradicts(
            SvKind::Del,
            chrom,
            size,
            Rdcn::from_format_corrected(
                &fmt,
                &vals,
                chrom,
                pos,
                end,
                contigs.borrow().get(chrom).copied(),
            ),
            sv_sex(sex),
            depth_in_par,
        ) {
            skip.no_loss += usize::from(over_exon(chrom, pos, end));
            return Ok(());
        }
        // The deleted bases POS+1 to END are the 0-based [POS, END).
        if benign.is_some_and(|b| b.matches(chrom, pos, end)) {
            let genes = genes_hit(chrom, pos, end);
            if !genes.iter().any(|g| COMMON_KEPT.contains(g)) {
                skip.common += usize::from(!genes.is_empty());
                skip.common_genes
                    .extend(genes.into_iter().map(str::to_owned));
                return Ok(());
            }
        }
        for (gs, ge, g) in index.overlapping(chrom, pos + 1, end) {
            let from = pos.max(gs - 1);
            let to = end.min(ge);
            let n = exons.hit(chrom, g, from, to);
            if n == 0 {
                continue;
            }
            let gene_in_par = par.contains(chrom, from + 1) && par.contains(chrom, to);
            let Some(z) = zygosity(gt, chrom, sex, gene_in_par) else {
                continue;
            };
            let span = if size >= 1000 {
                format!("{} kb", pycompat::fmt::fixed(size as f64 / 1000.0, 1))
            } else {
                format!("{size} bp")
            };
            // Reads of an intronless copy of the gene (a processed
            // pseudogene, or cDNA) split at each exon junction, and Delly
            // calls the intron they skip a deletion (ten Berk de Boer 2023).
            // Read depth does not check one this short. Kept, but flagged
            // and never modeled.
            let intron =
                size <= DEPTH_MIN_SIZE && exons.intron_match(chrom, g, pos, end, INTRON_SLACK);
            let text = format!(
                "deletion {chrom}:{}-{end} ({span}) {}, {n} exon{} of the gene (Delly candidate){}",
                pos + 1,
                z.word(),
                if n == 1 { "" } else { "s" },
                if intron {
                    "; it matches one intron of the gene exactly: possible processed-pseudogene \
                     or cDNA artefact, review"
                } else {
                    ""
                }
            );
            let mut f = Finding::new(g, text, z.copies());
            if intron {
                f.low = true;
                skip.intron += 1;
            }
            out.push(f);
        }
        Ok(())
    };
    sample_vcf(
        path,
        sample,
        false,
        |h| contigs.borrow_mut().extend(contig_lengths([h])),
        record,
    )?;
    Ok((out, skip))
}

/// Why the band of an FMR1 allele not sized from spanning reads is not
/// established, by the catalog step 09 ran on; `None` when that catalog sizes
/// FMR1 past the sequencing fragment. Step 09 copies its catalog beside the VCF
/// (`<id>_eh_catalog.json`; the Nextflow couple task stages it beside
/// `<id>_eh.vcf`) and writes no copy for the catalog inside the image, which
/// sizes FMR1 past the fragment. A VCF of any other name says nothing about
/// its catalog, and neither does a copy that cannot be read or lacks FMR1.
fn fmr1_unspanned_note(vcf: &str) -> Option<&'static str> {
    const PLAIN: &str = ", not sized from reads that span it, on a catalog that sizes FMR1 \
        only up to the sequencing fragment: a larger expansion cannot be excluded";
    const UNKNOWN: &str = ", not sized from reads that span it, and the repeat catalog of this \
        call is not known: a larger expansion cannot be excluded";
    let Some(stem) = vcf.strip_suffix("_eh.vcf") else {
        return Some(UNKNOWN);
    };
    let copy = std::path::PathBuf::from(format!("{stem}_eh_catalog.json"));
    if std::fs::symlink_metadata(&copy).is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound) {
        return None;
    }
    let catalog = og_summary::collect::group_c::catalog_entries(&copy);
    let fmr1 = |e: &Value| matches!(e, Value::Object(m) if m.get("LocusId") == Some(&Value::Str("FMR1".to_owned())));
    if !catalog.iter().any(fmr1) {
        return Some(UNKNOWN);
    }
    og_summary::collect::group_c::fragment_limited(&catalog)
        .iter()
        .any(|l| l == "FMR1")
        .then_some(PLAIN)
}

/// What [`repeats`] read from one ExpansionHunter VCF.
pub struct Repeats {
    pub findings: Vec<Finding>,
    pub intermediate: Vec<Fmr1Intermediate>,
    /// The listed loci the VCF has no record of: the catalog step 09 ran on
    /// lacks them, so they were not looked at.
    pub missing: Vec<&'static str>,
}

/// FMR1 and FXN alleles in their expanded range (ExpansionHunter), calls of
/// them that settle nothing (no size, an interval that reaches the expanded
/// range, or a FILTER other than PASS), and the text of an FMR1 record that
/// reaches only the intermediate range (45–54 CGG): no finding, and no risk
/// model, but shown to the couple.
pub fn repeats(path: &str, sample: &str, list: &CarrierList) -> Result<Repeats, Die> {
    let mut out = Vec::new();
    let mut seen = Vec::new();
    let mut intermediate = Vec::new();
    let note = fmr1_unspanned_note(path);
    let record = |r: &[&str], column: usize| {
        let locus = info_get(r[7], "VARID")
            .filter(|v| !v.is_empty())
            .or_else(|| info_get(r[7], "REPID"))
            .unwrap_or("");
        let Some(&(_, least, unit)) = REPEATS.iter().find(|(l, _, _)| *l == locus) else {
            return Ok(());
        };
        if !list.contains(locus) {
            return Ok(());
        }
        seen.push(locus.to_owned());
        let fmt: Vec<&str> = r[8].split(':').collect();
        let vals: Vec<&str> = r[column].split(':').collect();
        let cn = fmt
            .iter()
            .position(|k| *k == "REPCN")
            .and_then(|i| vals.get(i));
        let passed = matches!(r[6], "PASS" | ".");
        if locus == "FMR1" {
            let ci = fmt
                .iter()
                .position(|k| *k == "REPCI")
                .and_then(|i| vals.get(i));
            let cn = cn.copied().unwrap_or(".");
            // Of each allele not sized from spanning reads, why that matters.
            let unspanned: Vec<Option<&str>> = fmt
                .iter()
                .position(|k| *k == "SO")
                .and_then(|i| vals.get(i))
                .map(|so| {
                    so.split('/')
                        .map(|x| note.filter(|_| matches!(x, "INREPEAT" | "FLANKING")))
                        .collect()
                })
                .unwrap_or_default();
            if let Some(finding) = fmr1(cn, ci.copied(), r[6], &unspanned) {
                out.push(finding);
            }
            // An allele that can hide a larger expansion is in the finding
            // above, and so is a call that did not pass its filter.
            if passed
                && unspanned.iter().all(Option::is_none)
                && let Some(mid) = fmr1_intermediate(cn, ci.copied(), r[6])
            {
                intermediate.push(mid);
            }
            return Ok(());
        }
        let cn = cn.copied().unwrap_or(".");
        let ci = fmt
            .iter()
            .position(|k| *k == "REPCI")
            .and_then(|i| vals.get(i));
        // Both copies sized from in-repeat reads alone: those reads are
        // pooled, and neither estimate is its copy's own.
        let n = cn.split('/').count();
        let per = |k: &str| -> Vec<&str> {
            let v = fmt
                .iter()
                .position(|x| *x == k)
                .and_then(|i| vals.get(i))
                .copied()
                .unwrap_or("");
            let p: Vec<&str> = v.split('/').collect();
            match p.len() {
                l if l == n => p,
                1 => vec![p[0]; n],
                _ => vec![""; n],
            }
        };
        let (so, sp, fl, ir) = (per("SO"), per("ADSP"), per("ADFL"), per("ADIR"));
        let pooled = n == 2 && (0..2).all(|i| in_repeat_allele(so[i], sp[i], fl[i], ir[i]));
        let gt = fmt
            .iter()
            .position(|k| *k == "GT")
            .and_then(|i| vals.get(i))
            .copied()
            .unwrap_or("");
        if let Some(finding) = fxn(cn, ci.copied(), r[6], least, unit, pooled, gt) {
            out.push(finding);
        }
        Ok(())
    };
    sample_vcf(path, sample, true, |_| {}, record)?;
    let missing = REPEATS
        .iter()
        .map(|&(locus, ..)| locus)
        .filter(|l| list.contains(l) && !seen.iter().any(|s| s == l))
        .collect();
    Ok(Repeats {
        findings: out,
        intermediate,
        missing,
    })
}

/// The FMR1 intermediate range (gray zone): not a premutation, so no
/// finding, but ACMG has laboratories report it.
const FMR1_INTERMEDIATE: std::ops::RangeInclusive<i64> = 45..=54;

/// An FMR1 record with a non-expanded allele reaching the intermediate range
/// (45–54 CGG), outside the expanded-finding risk model.
pub struct Fmr1Intermediate {
    pub text: String,
    /// True when at least one non-expanded allele is confirmed inside 45–54 CGG
    /// on a PASS (or `.`) record with the estimate inside its interval.
    pub confirmed: bool,
}

/// Non-expanded FMR1 alleles in a record where at least one reaches 45–54 CGG.
/// Expanded alleles (55 CGG or more by estimate or interval) are handled by
/// [`fmr1`] and skipped here.
fn fmr1_intermediate(cn: &str, ci: Option<&str>, filter: &str) -> Option<Fmr1Intermediate> {
    let estimates: Vec<_> = cn.split('/').collect();
    let intervals: Vec<_> = ci
        .unwrap_or("")
        .split('/')
        .map(|r| {
            let (lo, hi) = r.split_once('-')?;
            let (lo, hi) = (lo.parse::<i64>().ok()?, hi.parse::<i64>().ok()?);
            (0 <= lo && lo <= hi).then_some((lo, hi))
        })
        .collect();
    let pass = matches!(filter, "PASS" | ".") && intervals.len() == estimates.len();
    let mut reached = false;
    let mut confirmed = false;
    let mut alleles = Vec::new();
    for (i, estimate) in estimates.iter().enumerate() {
        let size = estimate.parse::<i64>().ok().filter(|&n| n >= 0);
        let reported_interval = intervals.get(i).copied().flatten();
        if size.is_some_and(|n| n >= 55) || reported_interval.is_some_and(|(_, hi)| hi >= 55) {
            continue;
        }
        let hi = reported_interval.map_or(-1, |(_, hi)| hi);
        reached |= size.is_some_and(|n| n >= 45) || hi >= 45;
        let Some(n) = size else {
            let label = reported_interval.map_or_else(
                || "unresolved repeat estimate".to_owned(),
                |(lo, hi)| format!("unresolved repeat estimate ({lo}–{hi} interval)"),
            );
            alleles.push(label);
            continue;
        };
        let interval = reported_interval.filter(|&(lo, hi)| lo <= n && n <= hi);
        let label = if let Some((lo, hi)) = interval {
            if FMR1_INTERMEDIATE.contains(&lo) && hi <= 54 {
                confirmed |= pass;
                format!("{n} CGG ({lo}–{hi}, intermediate range)")
            } else if hi >= 45 {
                format!("{n} CGG ({lo}–{hi}, normal or intermediate range)")
            } else {
                format!("{n} CGG ({lo}–{hi}, normal range)")
            }
        } else if let Some((lo, hi)) = reported_interval {
            let band = if n >= 45 {
                "intermediate range"
            } else {
                "normal range"
            };
            format!(
                "{n} CGG ({band}, reported interval {lo}–{hi} conflicts with the estimate; unresolved)"
            )
        } else if n >= 45 {
            format!("{n} CGG (intermediate range, no usable interval)")
        } else {
            format!("{n} CGG (normal range, no usable interval)")
        };
        alleles.push(label);
    }
    for (lo, hi) in intervals.into_iter().skip(estimates.len()).flatten() {
        if (45..55).contains(&hi) {
            reached = true;
            alleles.push(format!(
                "unresolved repeat interval without an estimate ({lo}–{hi})"
            ));
        }
    }
    reached.then(|| Fmr1Intermediate {
        text: format!(
            "FMR1 {} (ExpansionHunter estimate, FILTER {filter})",
            alleles.join(" / ")
        ),
        confirmed,
    })
}

/// Each FXN repeat estimate with its own interval, as `fmr1` reads FMR1:
/// an allele is expanded when its interval lies at `least` (66 GAA) or more;
/// an estimate or an interval upper bound that reaches 66 with an interval
/// that crosses it, a FILTER other than PASS or `.`, an unread estimate or
/// no usable interval makes the finding unresolved (`low`), not expanded,
/// also when no estimate reaches 66. FXN is autosomal, so a negative also
/// needs two called genotypes with usable estimates. An allele
/// whose interval lies at 66 or more on a passing call stays expanded beside
/// an unresolved one (`repeat_expanded`); the finding stays `low`, so no
/// transmission is modelled. A call whose two copies were both sized from
/// the same pooled in-repeat reads (`pooled`) is unresolved, and no allele
/// of it counts as expanded: the reads do not say how the repeat splits
/// between the copies.
fn fxn(
    cn: &str,
    ci: Option<&str>,
    filter: &str,
    least: i64,
    unit: &str,
    pooled: bool,
    gt: &str,
) -> Option<Finding> {
    let band = |n: i64| {
        if n >= least {
            "expanded range"
        } else {
            "under the expanded range"
        }
    };
    let estimates: Vec<_> = cn.split('/').collect();
    let intervals: Vec<_> = ci
        .unwrap_or("")
        .split('/')
        .map(|r| {
            let (lo, hi) = r.split_once('-')?;
            let (lo, hi) = (lo.parse::<i64>().ok()?, hi.parse::<i64>().ok()?);
            (0 <= lo && lo <= hi).then_some((lo, hi))
        })
        .collect();
    // A failed FILTER, or intervals that do not pair one to one with the
    // estimates, leave every allele unsupported.
    let usable = matches!(filter, "PASS" | ".") && intervals.len() == estimates.len();
    let mut expanded = 0u8;
    let mut supported = 0u8;
    let mut candidate = intervals.iter().flatten().any(|&(_, hi)| hi >= least);
    let mut calls = og_summary::collect::group_c::repeat_calls(gt, estimates.len());
    let mut unresolved = !usable || estimates.len() != 2 || pooled;
    let mut alleles = Vec::new();
    for (i, estimate) in estimates.iter().enumerate() {
        if !calls.next().unwrap_or(false) {
            unresolved = true;
            alleles.push("genotype not called, repeat estimate unresolved".to_owned());
            continue;
        }
        let reported_interval = intervals.get(i).copied().flatten();
        let Some(n) = estimate.parse::<i64>().ok().filter(|&n| n >= 0) else {
            unresolved = true;
            alleles.push(reported_interval.map_or_else(
                || "unresolved repeat estimate".to_owned(),
                |(lo, hi)| format!("unresolved repeat estimate ({lo}–{hi} interval)"),
            ));
            continue;
        };
        candidate |= n >= least;
        let label = match reported_interval.filter(|&(lo, hi)| lo <= n && n <= hi) {
            Some((lo, hi)) if band(lo) == band(hi) => {
                expanded += u8::from(!pooled && lo >= least);
                supported += u8::from(usable && !pooled && lo >= least);
                format!("{n} {unit} ({lo}–{hi}, {})", band(n))
            }
            Some((lo, hi)) => {
                unresolved = true;
                format!("{n} {unit} ({lo}–{hi}, interval crosses {least})")
            }
            None => {
                unresolved = true;
                match reported_interval {
                    Some((lo, hi)) => format!(
                        "{n} {unit} ({}, reported interval {lo}–{hi} conflicts with the estimate)",
                        band(n)
                    ),
                    None => format!("{n} {unit} ({}, no usable interval)", band(n)),
                }
            }
        };
        alleles.push(label);
    }
    if estimates.len() == 1 {
        alleles.push("second copy not reported".to_owned());
    }
    let pooled_note = if pooled {
        "; both copies sized from the same in-repeat reads, so neither count is its copy's own"
    } else {
        ""
    };
    // A negative needs a usable estimate under 66 with its interval for
    // both copies: a failed call or an unread copy stays unresolved, never
    // "0 expanded".
    if !candidate && !unresolved {
        return None;
    }
    let mut f = Finding::new(
        "FXN",
        format!(
            "FXN {}{pooled_note} (ExpansionHunter estimate, FILTER {filter}; expanded is {least} or more)",
            alleles.join(" / ")
        ),
        expanded,
    );
    f.low = unresolved;
    f.repeat_expanded = supported;
    f.unconfirmed = unresolved && supported == 0;
    Some(f)
}

/// Each FMR1 repeat estimate and its own interval, including a repeat
/// whose interval reaches the expanded range even if its estimate does not.
/// An allele with a note in `unspanned` ([`fmr1_unspanned_note`]) says so and
/// leaves the call unresolved at any estimate: its band is not established.
/// An allele without an estimate also leaves it unresolved, whatever the other
/// one reads, and so does a FILTER other than PASS or `.`, at any size.
fn fmr1(cn: &str, ci: Option<&str>, filter: &str, unspanned: &[Option<&str>]) -> Option<Finding> {
    let band = |n: i64| match n {
        0..=44 => "normal range",
        45..=54 => "intermediate range",
        55..=200 => "premutation range",
        _ => "full mutation range",
    };
    let estimates: Vec<_> = cn.split('/').collect();
    let intervals: Vec<_> = ci
        .unwrap_or("")
        .split('/')
        .map(|r| {
            let (lo, hi) = r.split_once('-')?;
            let (lo, hi) = (lo.parse::<i64>().ok()?, hi.parse::<i64>().ok()?);
            (0 <= lo && lo <= hi).then_some((lo, hi))
        })
        .collect();
    // A failed FILTER, or intervals that do not pair one to one with the
    // estimates, leave every allele unsupported.
    let usable = matches!(filter, "PASS" | ".") && intervals.len() == estimates.len();
    let mut expanded = 0u8;
    let mut supported = 0u8;
    let mut premutations = 0u8;
    let passed = matches!(filter, "PASS" | ".");
    let mut candidate = !passed || intervals.iter().flatten().any(|&(_, hi)| hi >= 55);
    let mut unresolved = !usable;
    let mut alleles = Vec::new();
    for (i, estimate) in estimates.iter().enumerate() {
        let size = estimate.parse::<i64>().ok().filter(|&n| n >= 0);
        let reported_interval = intervals.get(i).copied().flatten();
        candidate |= size.is_some_and(|n| n >= 55);
        let Some(n) = size else {
            candidate = true;
            unresolved = true;
            let label = reported_interval.map_or_else(
                || "unresolved repeat estimate".to_owned(),
                |(lo, hi)| format!("unresolved repeat estimate ({lo}–{hi} interval)"),
            );
            alleles.push(label);
            continue;
        };
        let interval = reported_interval.filter(|&(lo, hi)| lo <= n && n <= hi);
        let note = unspanned.get(i).copied().flatten();
        candidate |= note.is_some();
        let mut label = if let Some((lo, hi)) = interval {
            expanded += u8::from(lo >= 55);
            supported += u8::from(usable && lo >= 55);
            premutations += u8::from(lo >= 55 && hi <= 200 && note.is_none());
            unresolved |= band(lo) != band(hi);
            if band(lo) == band(hi) {
                format!("{n} CGG ({lo}–{hi}, {})", band(n))
            } else {
                format!("{n} CGG ({lo}–{hi}, unresolved repeat band)")
            }
        } else {
            expanded += u8::from(n >= 55);
            unresolved = true;
            if let Some((lo, hi)) = reported_interval {
                format!(
                    "{n} CGG ({}, reported interval {lo}–{hi} conflicts with the estimate)",
                    band(n)
                )
            } else {
                format!("{n} CGG ({}, no usable interval)", band(n))
            }
        };
        if let Some(note) = note {
            unresolved = true;
            label.push_str(note);
        }
        alleles.push(label);
    }
    if !candidate {
        return None;
    }
    for (lo, hi) in intervals.into_iter().skip(estimates.len()).flatten() {
        alleles.push(format!(
            "unresolved repeat interval without an estimate ({lo}–{hi})"
        ));
    }
    let mut f = Finding::new(
        "FMR1",
        format!(
            "FMR1 {} (ExpansionHunter estimate, FILTER {filter})",
            alleles.join(" / ")
        ),
        expanded,
    );
    f.fmr1_repeat = Some(estimates.len());
    f.fmr1_premutations = premutations;
    f.modelable_gt = !unresolved && matches!(estimates.len(), 1 | 2);
    f.low = unresolved;
    f.repeat_expanded = supported;
    Some(f)
}

/// SMN1 copy number from step 35's table (the one rule, `og_cn::smn`):
/// the findings, the text of what was read, and whether it read two copies
/// (a result that can hide a silent 2+0 carrier).
pub fn smn(
    path: &str,
    list: &CarrierList,
) -> Result<(Vec<Finding>, String, bool, og_cn::smn::SmnRead), Die> {
    let p = og_cn::smn::read(
        Some(path),
        og_cn::smn::SMN1_EXON7.0,
        og_cn::markers::SMN1_27134.copies,
    )
    .map_err(|e| Die::one(format!("{path}: {e}")))?;
    // Step 35 writes a row it could not assess with the filter "not
    // assessed: <reason>"; the reason is what the reader needs.
    if let Some(reason) = p
        .text
        .strip_suffix("), not resolved")
        .and_then(|t| t.split_once("filter not assessed: "))
        .map(|(_, r)| r)
    {
        let txt = format!("SMN1 not assessed: {reason}; copy number not resolved");
        return Ok((Vec::new(), txt, false, p));
    }
    let cn = match p.pscn {
        Some(cn) if list.contains("SMN1") => cn,
        _ => {
            let txt = format!("SMN1 copy number {}", p.text);
            return Ok((Vec::new(), txt, false, p));
        }
    };
    if cn >= 2 {
        return Ok((Vec::new(), format!("SMN1 {cn} copies"), cn == 2, p));
    }
    let word = if cn == 1 { "copy" } else { "copies" };
    let mut text = format!("SMN1 {cn} {word} (Parascopy: {})", p.text);
    if cn == 1 {
        text.push_str("; small variants in the remaining copy are not assessed here, and one there can cause spinal muscular atrophy");
    }
    Ok((
        vec![Finding::new("SMN1", text, if cn == 1 { 1 } else { 2 })],
        format!("SMN1 {cn} {word}"),
        false,
        p,
    ))
}

/// Outcome of reading and verifying step 35's SMN1 g.27134T>G marker table
/// (`<id>_smn1_marker.tsv`) against the partner's SMN copy-number table.
pub enum Smn1Marker {
    /// Verified against the copy-number table (or `not assessed` without a
    /// conflicting hash). Contains the short summary text.
    Ok(String),
    /// The marker file could not be read (missing, permissions, I/O error).
    /// Degrades only the marker section so the rest of step 39 completes.
    Unreadable(String),
    /// The marker table does not match the copy-number table (wrong or absent
    /// `copy_table_sha256`, or disagreeing `smn1_pscn`/`agcn`). Step 39 fails
    /// closed on SMN1 ("needs confirmation") and reports no copy number.
    Mismatch(String),
}

/// Reads step 35's SMN1 g.27134T>G table and verifies it was produced from
/// `smn_path` (`smn_read`).
pub fn check_smn1_marker(
    marker_path: &str,
    smn_path: &str,
    smn_read: &og_cn::smn::SmnRead,
) -> Smn1Marker {
    let t = match cyp21a2_table(marker_path) {
        Ok(t) => t,
        Err(e) => return Smn1Marker::Unreadable(e.lines.join("; ")),
    };
    let get = |k: &str| {
        t.get(k)
            .map(|v| v.trim())
            .filter(|v| !v.is_empty() && *v != ".")
    };
    let status = get("status");
    let expected_hash = match og_io::sha256_file(smn_path) {
        Ok(h) => h,
        Err(e) => {
            return Smn1Marker::Mismatch(format!(
                "could not hash SMN copy-number table to verify marker: {e}"
            ));
        }
    };
    match get("copy_table_sha256") {
        Some(h) if h != expected_hash => {
            return Smn1Marker::Mismatch(
                "marker table was built from a different SMN copy-number table".to_owned(),
            );
        }
        None if status != Some("not assessed") => {
            return Smn1Marker::Mismatch(
                "marker table has no copy_table_sha256 binding it to the SMN copy-number table"
                    .to_owned(),
            );
        }
        _ => {}
    }
    if let Some(mk_pscn) = get("smn1_pscn")
        && mk_pscn != smn_read.text
    {
        return Smn1Marker::Mismatch(
            "marker table's smn1_pscn disagrees with the SMN copy-number table".to_owned(),
        );
    }
    if let (Some(mk_agcn), Some(agcn)) = (get("agcn"), smn_read.agcn)
        && mk_agcn != agcn.to_string()
    {
        return Smn1Marker::Mismatch(
            "marker table's agcn disagrees with the SMN copy-number table".to_owned(),
        );
    }
    let text = match (status, get("alt_reads"), get("depth")) {
        (None, ..) => "not assessed (the table has no status)".to_owned(),
        (Some("not assessed"), ..) => "not assessed".to_owned(),
        (Some(st), Some(alt), Some(depth)) => {
            format!("{st}, {alt} of {depth} reads carry G at SMN1 and SMN2 together")
        }
        (Some(st), ..) => st.to_owned(),
    };
    Smn1Marker::Ok(text)
}

/// Step 35's CYP21A2 table (metric, value), a later metric over an earlier.
fn cyp21a2_table(path: &str) -> Result<HashMap<String, String>, Die> {
    let mut t = HashMap::new();
    each_line(path, Utf8::Replace, |line| {
        if let Some((k, v)) = line.split_once('\t')
            && k != "metric"
        {
            t.insert(k.to_owned(), v.to_owned());
        }
        Ok(())
    })?;
    Ok(t)
}

/// Python's `repr()` of an optional string, for a message.
fn py_repr(v: Option<&str>) -> String {
    match v {
        None => "None".to_owned(),
        Some(s) if s.contains('\'') && !s.contains('"') => format!("\"{s}\""),
        Some(s) => format!("'{}'", s.replace('\\', "\\\\").replace('\'', "\\'")),
    }
}

/// What step 35's CYP21A2 table says.
pub struct Cyp21a2 {
    pub findings: Vec<Finding>,
    /// Why carrier status could not be assessed or resolved from this input.
    pub gap: Option<String>,
}

/// CYP21A2 from depth and PSV sites (step 35's `<id>_cyp21a2_psv.tsv`). A
/// deletion or a possible conversion is a finding on one copy, on two when
/// a site has no CYP21A2 copy left. An isolated Q318X deficit with extra
/// RCCX modules needs copy assignment before it can count.
pub fn cyp21a2(path: &str, list: &CarrierList) -> Result<Cyp21a2, Die> {
    let t = cyp21a2_table(path)?;
    let get = |k: &str| t.get(k).map_or(".", String::as_str);
    let status = t.get("status").map(String::as_str);
    if !matches!(status, Some("called" | "not assessed")) {
        return Err(Die::one(format!(
            "{path}: not step 35's CYP21A2 table (og cn call --locus CYP21A2)"
        )));
    }
    if status != Some("called") {
        let text = format!("CYP21A2 not assessed ({})", get("reason"));
        // The table's message says, for a BAM without multi-mapping reads,
        // that the aligner and not the genome stopped the call; an older
        // table has only the reason code.
        let gap = match get("message").strip_prefix("not assessed: ") {
            Some(_) => format!("CYP21A2 {}", get("message")),
            None => text.clone(),
        };
        return Ok(Cyp21a2 {
            findings: Vec::new(),
            gap: Some(gap),
        });
    }
    if let Some(why) =
        og_summary::collect::group_c::cyp21a2_contradiction(get("cyp21a2_copies"), get("finding"))
    {
        return Ok(Cyp21a2 {
            findings: Vec::new(),
            gap: Some(format!("CYP21A2 not assessed: {why}")),
        });
    }
    let what = format!(
        "CYP21A2 {} copies, RCCX module total {} of {}",
        get("cyp21a2_copies"),
        get("module_total"),
        get("expected_total")
    );
    let kind = t.get("finding").map(String::as_str);
    if !matches!(
        kind,
        Some("none" | "deletion" | "conversion" | "pseudogene_deletion")
    ) {
        return Err(Die::one(format!(
            "{path}: a called CYP21A2 table with the finding {} (none, deletion, conversion or pseudogene_deletion)",
            py_repr(kind)
        )));
    }
    let mut findings = Vec::new();
    if matches!(kind, Some("deletion" | "conversion")) && list.contains("CYP21A2") {
        let sites = get("conversion_sites");
        let extra_modules = get("module_total")
            .parse::<u64>()
            .ok()
            .zip(get("expected_total").parse::<u64>().ok())
            .is_some_and(|(total, expected)| expected > 0 && total > expected);
        // Q318X can sit beside a functional copy on a duplicated chromosome
        // (Kleinle et al., PMID 19773403). Short reads do not allocate copies.
        if kind == Some("conversion")
            && extra_modules
            && matches!(sites.trim(), "PSV_Q318X" | "Q318X")
        {
            let mut gap = format!(
                "CYP21A2 carrier status unresolved: a Q318X PSV deficit with {} RCCX modules ({} expected) can occur when a functional CYP21A2 copy shares the same chromosome.",
                get("module_total"),
                get("expected_total")
            );
            let site = get("psv_PSV_Q318X");
            if !matches!(site, "" | ".") {
                gap.push_str(&format!(" Q318X site evidence: {site}."));
            }
            gap.push_str(" Clinical testing with MLPA and copy-specific sequencing can help resolve the copy arrangement");
            return Ok(Cyp21a2 {
                findings,
                gap: Some(gap),
            });
        }
        let text = if kind == Some("deletion") {
            format!(
                "CYP21A2 deletion from depth and PSV sites ({what}): the 30 kb chimeric deletion pattern"
            )
        } else {
            format!(
                "possible CYP21A2 conversion at {} ({what}, PSV sites)",
                sites.replace("PSV_", "")
            )
        };
        let two = t.get("cyp21a2_copies").map(String::as_str) == Some("0");
        let site_list: Vec<&str> = sites
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty() && *s != ".")
            .collect();
        let has_v281l = site_list
            .iter()
            .any(|s| matches!(*s, "PSV_V281L" | "V281L"));
        let only_v281l = has_v281l
            && site_list
                .iter()
                .all(|s| matches!(*s, "PSV_V281L" | "V281L"));
        let mild = if kind == Some("conversion") && only_v281l {
            format!("; {V281L_NOTE}")
        } else if kind == Some("conversion") && has_v281l {
            format!("; {V281L_MIXED_NOTE}")
        } else {
            String::new()
        };
        findings.push(Finding::new(
            "CYP21A2",
            format!("{text}; unconfirmed, short reads{mild}"),
            if two { 2 } else { 1 },
        ));
    }
    Ok(Cyp21a2 {
        findings,
        gap: None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_saved_cyp21a2_copy_loss_beside_none_leaves_a_gap() {
        let dir = std::env::temp_dir().join(format!("couple-cyp21a2-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let path = dir.join("saved.tsv");
        let list = CarrierList {
            genes: HashMap::new(),
        };
        for copies in [2, 1, 0] {
            std::fs::write(
                &path,
                format!("metric\tvalue\nstatus\tcalled\ncyp21a2_copies\t{copies}\nfinding\tnone\n"),
            )
            .unwrap();
            let result = cyp21a2(path.to_str().unwrap(), &list).unwrap();
            assert!(result.findings.is_empty());
            if copies == 2 {
                assert!(result.gap.is_none());
            } else {
                let gap = result.gap.expect("a contradictory result must leave a gap");
                assert!(gap.contains("CYP21A2 not assessed"), "{gap}");
                assert!(gap.contains("run step 35 again"), "{gap}");
            }
        }
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn zygosity_counts_a_missing_allele_in_the_ploidy() {
        let z = |gt, chrom, sex| zygosity(gt, chrom, sex, false);
        // A split half call (./1, the GT 1/2 record step 06 splits) is one copy.
        assert_eq!(z("./1", "chr7", Some("female")), Some(Zygosity::Het));
        assert_eq!(z("1|.", "chr7", Some("male")), Some(Zygosity::Het));
        assert_eq!(z("1/1", "chr7", Some("female")), Some(Zygosity::Hom));
        assert_eq!(z("1", "chrX", Some("female")), Some(Zygosity::Hemizygous));
        // A haploid call on an autosome is one copy, never hom.
        assert_eq!(z("1", "chr7", Some("male")), Some(Zygosity::Het));
        assert!(haploid("1") && !haploid("0/1") && !haploid(""));
        // So is a haploid call in a PAR: a male has two copies there.
        assert_eq!(
            zygosity("1", "chrX", Some("male"), true),
            Some(Zygosity::Het)
        );
        assert_eq!(
            zygosity("1", "chrX", Some("female"), true),
            Some(Zygosity::Het)
        );
        assert_eq!(z("./1", "chrX", Some("male")), Some(Zygosity::Hemizygous));
        // A male outside the PARs: all-alt calls are hemizygous, a mixed
        // call is flagged, never hemizygous; in a PAR a 0/1 stays het.
        assert_eq!(z("1/1", "chrX", Some("male")), Some(Zygosity::Hemizygous));
        assert_eq!(z("1", "chrY", Some("male")), Some(Zygosity::Hemizygous));
        for gt in ["0/1", "1/0", "0|1", "1|0"] {
            assert_eq!(z(gt, "chrX", Some("male")), Some(Zygosity::MaleSexChromHet));
        }
        assert_eq!(
            z("0/1", "chrY", Some("male")),
            Some(Zygosity::MaleSexChromHet)
        );
        assert_eq!(Zygosity::MaleSexChromHet.copies(), 1);
        assert_eq!(
            zygosity("0/1", "chrX", Some("male"), true),
            Some(Zygosity::Het)
        );
        assert_eq!(z("0/1", "chrX", Some("female")), Some(Zygosity::Het));
        assert_eq!(z("./.", "chr7", Some("female")), None);
        assert_eq!(z("./0", "chr7", Some("female")), None);
        assert_eq!(z("", "chr7", None), None);
        assert!(half_call("./1") && half_call("2|.") && !half_call("0/1") && !half_call("./."));
    }

    #[test]
    fn the_built_in_pars_are_the_assets() {
        let bed = std::fs::read_to_string(format!(
            "{}/../../../assets/par_grch38.bed",
            env!("CARGO_MANIFEST_DIR")
        ))
        .unwrap();
        let rows: Vec<(String, i64, i64)> = bed
            .lines()
            .map(|l| {
                let c: Vec<&str> = l.split('\t').collect();
                (
                    c[0].to_owned(),
                    c[1].parse().unwrap(),
                    c[2].parse().unwrap(),
                )
            })
            .collect();
        let built: Vec<(String, i64, i64)> = GRCH38_PAR
            .iter()
            .map(|&(c, s, e)| (c.to_owned(), s, e))
            .collect();
        assert_eq!(built, rows);
        let p = Pars::Grch38;
        assert!(p.contains("chrX", 10001) && p.contains("chrX", 2781479));
        assert!(
            !p.contains("chrX", 10000)
                && !p.contains("chrX", 2781480)
                && !p.contains("chr7", 20000)
        );
    }

    #[test]
    fn exons_merge_and_count() {
        let mut m = HashMap::new();
        m.insert(
            "1".to_owned(),
            HashMap::from([("GENE".to_owned(), (vec![10, 50], vec![20, 60]))]),
        );
        let e = Exons {
            spans: m,
            has_unnamed: false,
        };
        assert_eq!(e.hit("chr1", "GENE", 0, 100), 2);
        assert_eq!(e.hit("chr1", "GENE", 20, 50), 0);
        assert_eq!(e.hit("chr1", "GENE", 19, 51), 2);
        assert_eq!(e.hit("chr1", "OTHER", 0, 100), 0);
        assert_eq!(e.hit("chr2", "GENE", 0, 100), 0);
    }

    #[test]
    fn info_first_takes_the_first_key() {
        assert_eq!(
            info_first("IMPRECISE;SVTYPE=DEL;END=5;END=9", "END", digits),
            Some("5")
        );
        assert_eq!(info_first("END=x;END=7z", "END", digits), Some("7"));
        assert_eq!(info_first("CIEND=1;XEND=3", "END", digits), None);
        assert_eq!(
            info_first("SVTYPE=;SVTYPE=DEL", "SVTYPE", whole),
            Some("DEL")
        );
        assert_eq!(info_get("A=1;A=2", "A"), Some("2"));
    }
}
