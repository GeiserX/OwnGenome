//! The answer for one region: a site's genotype, or a gene's variants and
//! how much of it has a call; then the annotation and the reports.

use crate::Error;
use crate::query::{contig_name, is_rsid, norm_chrom};
use crate::resolve::Row;
use crate::summary::{self, Summary};
use crate::vcf::{Csq, Entry, Rec, Region};
use pycompat::{fmt, text};
use std::collections::BTreeSet;

/// CSQ fields worth printing, in order, with their label.
const CSQ_SHOW: [(&str, &str); 12] = [
    ("Consequence", "consequence"),
    ("IMPACT", "impact"),
    ("HGVSc", "HGVSc"),
    ("HGVSp", "HGVSp"),
    ("Existing_variation", "known as"),
    ("ClinVar_CLNSIG", "ClinVar (pipeline's ClinVar file)"),
    ("ClinVar_CLNREVSTAT", "ClinVar review status"),
    ("ClinVar_CLNDN", "ClinVar condition"),
    ("CLIN_SIG", "clinical significance (VEP cache)"),
    ("gnomADg_AF", "gnomAD genomes AF"),
    ("gnomADe_AF", "gnomAD exomes AF"),
    ("MAX_AF", "highest population AF"),
];

/// The pipeline's ClinVar line for a record its P/LP-only file does not hold.
const CLINVAR_NOT_PLP: &str = "not listed as pathogenic or likely pathogenic in this release \
     (the file holds P/LP records only; a benign, uncertain or conflicting class is not shown here)";

/// What one region's answer reads.
pub struct Ask<'a> {
    /// The query as given.
    pub query: &'a str,
    pub row: &'a Row,
    pub gvcf: &'a Region,
    pub ann: Option<&'a Region>,
    /// The callset the annotated VCF is older than, when it is.
    pub ann_older_than: Option<&'a str>,
    pub summary: Option<&'a Summary>,
    pub hide_secondary: bool,
    /// The coding-exon table and its rows, or why it could not be read;
    /// `None` when none was given.
    pub exons: Option<(&'a str, &'a Result<Vec<Exon>, Error>)>,
}

/// One coding exon of `assets/callability_exons.tsv`: the MANE Select CDS
/// with 2 bases each side for the splice site, here 1-based and inclusive.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Exon {
    pub name: String,
    /// Upper case.
    pub gene: String,
    /// Normalised.
    pub chrom: String,
    pub first: u64,
    pub last: u64,
}

/// The rows of a coding-exon table (`exon gene transcript chrom start end`,
/// start 0-based and end 1-based as in a BED; `#` lines are comments).
pub fn read_exons(path: &str) -> Result<Vec<Exon>, Error> {
    let text = std::fs::read_to_string(path).map_err(|e| Error::io(&e, path))?;
    let mut head: Option<Vec<&str>> = None;
    let mut out = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for (at, line) in text.lines().enumerate() {
        // A message gives the line's number and none of its text.
        let at = at + 1;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let c: Vec<&str> = line.split('\t').collect();
        let Some(h) = &head else {
            if !["exon", "gene", "chrom", "start", "end"]
                .iter()
                .all(|k| c.contains(k))
            {
                return Err(Error::value(format!(
                    "{path}: not a coding-exon table: line {at} does not name the columns exon, \
                     gene, chrom, start and end"
                )));
            }
            head = Some(c);
            continue;
        };
        let get = |k: &str| {
            h.iter()
                .position(|x| *x == k)
                .and_then(|i| c.get(i))
                .copied()
                .ok_or_else(|| Error::value(format!("{path}: line {at} has no {k} column")))
        };
        let num = |k: &str| -> Result<u64, Error> {
            get(k)?
                .parse()
                .map_err(|_| Error::value(format!("{path}: line {at}: {k} is not a position")))
        };
        // The rules step 16b's reader has for its exon table: a name of
        // another shape, or an exon given twice, refuses the whole table.
        let (name, gene) = (get("exon")?, get("gene")?);
        let Some((_, number)) =
            og_summary::collect::sections::exon_name(name).filter(|(of, _)| *of == gene)
        else {
            return Err(Error::value(format!(
                "{path}: line {at}: the exon is not named GENE:exonN after its gene"
            )));
        };
        // A gene is asked for in any case, so `ldlr:exon1` is LDLR's too.
        if !seen.insert((text::upper(gene), number)) {
            return Err(Error::value(format!(
                "{path}: line {at}: the exon has a row already"
            )));
        }
        let (start, end) = (num("start")?, num("end")?);
        if end <= start {
            continue;
        }
        out.push(Exon {
            name: name.to_owned(),
            gene: text::upper(gene),
            chrom: norm_chrom(get("chrom")?),
            first: start + 1,
            last: end,
        });
    }
    Ok(out)
}

/// The warning beside a genotype read from an annotated VCF that is older
/// than the sample's callset: it may describe an earlier callset.
fn older_note(a: &Ask) -> Option<String> {
    a.ann_older_than.map(|callset| {
        format!(
            "note: the annotated VCF is older than {callset}, so this genotype may come from an \
             earlier callset; rerun step 13 (and 30) before relying on it"
        )
    })
}

/// Appends the answer to `out`. On an error, `out` holds what was written
/// before it, as the Python had printed it.
pub fn write(a: &Ask, out: &mut String) -> Result<(), Error> {
    if a.row.kind == "site" {
        site(a, out)
    } else {
        gene(a, out)
    }
}

/// Held variants of a gene named in one answer of [`why`].
const HELD_SHOWN: usize = 5;

/// What the genotype file shows of a region with no reported finding: for a
/// site the call there, for a gene its coding exons and the calls in them
/// that were held back. No genotype is written, so a held call at an APOE
/// site cannot name an allele.
pub fn why(a: &Ask, out: &mut String) -> Result<(), Error> {
    let chrom = norm_chrom(&a.row.chrom);
    if a.row.kind == "site" {
        return site_why(a, &chrom, a.row.start, out);
    }
    push(out, "  In the genotype file:");
    coding_exons(a, &chrom, a.row.start, a.row.end, out)?;
    let Some((_, Ok(rows))) = a.exons else {
        return Ok(());
    };
    let exons = gene_exons(rows, &text::upper(a.query), &chrom, a.row.start, a.row.end);
    let held: Vec<(&Rec, String)> = a
        .gvcf
        .records
        .iter()
        .filter(|r| {
            !r.is_block()
                && !apoe_site(&r.chrom, r.pos)
                && r.has_alt_call().unwrap_or(false)
                && exons
                    .iter()
                    .any(|x| r.chrom == chrom && r.pos <= x.last && x.first <= r.end)
        })
        .filter_map(|r| call_problem(r).map(|problem| (r, problem)))
        .collect();
    for (r, problem) in held.iter().take(HELD_SHOWN) {
        push(
            out,
            format!(
                "  Held back in a coding exon: {}:{} {}>{}, {problem} ({}).",
                contig_name(&r.chrom),
                r.pos,
                r.ref_,
                r.real_alts().join(","),
                depth_text(r)
            ),
        );
    }
    if held.len() > HELD_SHOWN {
        push(
            out,
            format!(
                "  Held back in its coding exons too: {} more calls.",
                held.len() - HELD_SHOWN
            ),
        );
    }
    Ok(())
}

/// Why the genotype file can have the reference base where the annotated VCF
/// calls a variant.
const MOVED_INDEL: &str = "an indel in a repeat can be written at another position in each file";

/// Whether a record of `region` over `pos` calls a variant allele.
fn calls_alt(region: &Region, chrom: &str, pos: u64) -> bool {
    region.records.iter().any(|r| {
        r.chrom == chrom
            && r.pos <= pos
            && pos <= r.end
            && !r.is_block()
            && r.has_alt_call().unwrap_or(false)
    })
}

fn site_why(a: &Ask, chrom: &str, pos: u64, out: &mut String) -> Result<(), Error> {
    let cover: Vec<&Rec> = a
        .gvcf
        .records
        .iter()
        .filter(|r| r.chrom == chrom && r.pos <= pos && pos <= r.end)
        .collect();
    let Some(r) = site_record(&cover, pos) else {
        push(
            out,
            "  Not read: no record of the genotype file covers this position.",
        );
        return Ok(());
    };
    let evidence = depth_text(r);
    if let Some(problem) = call_problem(r) {
        push(
            out,
            format!("  Held back: the call at this position is not used, {problem} ({evidence})."),
        );
        return Ok(());
    }
    if !r.has_call()? {
        push(
            out,
            format!("  Not called: the genotype file has no genotype here ({evidence})."),
        );
        return Ok(());
    }
    // As the lookup's own genotype line reads it: a half call, or one allele
    // where the sample has two copies, says nothing of the other copy.
    let full =
        r.is_full_call()? && (r.gt()?.0.len() > 1 || biologically_haploid(chrom, pos, a.summary));
    let open = "the genotype file does not give the base of every copy here, so this position is \
        not fully read";
    if apoe_site(chrom, pos) {
        push(
            out,
            if full {
                format!("  Read: this position has a usable call ({evidence}).")
            } else {
                format!("  Read in part: {open} ({evidence}).")
            },
        );
        push(out, format!("  {}", summary::APOE_WARNING));
        return Ok(());
    }
    // With secondary findings off, an annotated variant can belong to a
    // closed gene beside this site: the answer tells neither its class nor
    // that it is there.
    let ann = a.ann.filter(|_| !a.hide_secondary);
    if r.has_alt_call()? {
        push(
            out,
            format!("  Read: a variant is called here ({evidence})."),
        );
        if !full {
            push(out, format!("  Read in part: {open}."));
        }
    } else if ann.is_some_and(|ann| calls_alt(ann, chrom, pos)) {
        push(
            out,
            format!(
                "  Not resolved: the annotated VCF calls a variant at this position, but the \
                 genotype file has none here ({evidence}); {MOVED_INDEL}, so check the reads."
            ),
        );
        if !full {
            push(out, format!("  Read in part: {open}."));
        }
    } else {
        push(
            out,
            if !full {
                format!("  Read in part: {open} ({evidence}).")
            } else if a.hide_secondary {
                format!("  Read: the genotype file has the reference base here ({evidence}).")
            } else {
                format!(
                    "  Read: the sample has the reference base here, so there is no variant to \
                     report ({evidence})."
                )
            },
        );
        return Ok(());
    }
    match ann {
        Some(ann) => annotated_classes(a, ann, &cover, chrom, pos, out),
        None => Ok(()),
    }
}

/// Whether `gvcf` calls an insertion or a deletion that no record of `ann` has
/// at the same position, and whether it calls another variant of the base at
/// `pos` that `ann` does not have. Both are read for that one site. A call that
/// is held back counts too: a step can still name it. The second is never said
/// of an APOE site, because it would tell the genotype.
pub fn unmatched(
    gvcf: &Region,
    ann: Option<&Region>,
    chrom: &str,
    pos: u64,
) -> Result<(bool, bool), Error> {
    let annotated: BTreeSet<_> = ann
        .iter()
        .flat_map(|ann| &ann.records)
        .flat_map(|r| {
            let alts = r.real_alts().into_iter();
            alts.map(|alt| trimmed(r.pos, &r.ref_, alt))
        })
        .collect();
    let (mut indel, mut other) = (false, false);
    for r in &gvcf.records {
        if r.is_block() {
            continue;
        }
        let (real, (genotype, _)) = (r.real_alts(), r.gt()?);
        for (n, alt) in (1..).zip(&r.alts) {
            if genotype.contains(&Some(n)) && real.contains(&alt.as_str()) {
                let allele = trimmed(r.pos, &r.ref_, alt);
                if annotated.contains(&allele) {
                    continue;
                }
                let (at, ref_, alt) = &allele;
                if ref_.len() != alt.len() {
                    indel = true;
                } else if (*at..*at + ref_.len() as u64).contains(&pos) {
                    other |= !apoe_site(chrom, pos);
                }
            }
        }
    }
    Ok((indel, other))
}

/// The class of each annotated variant over a site. "Its class" is only said
/// of the one allele that the genotype file calls there: any other annotated
/// record is named with its own alleles, because it can be another variant
/// (one of an older callset, say) or the same indel written elsewhere.
fn annotated_classes(
    a: &Ask,
    ann: &Region,
    cover: &[&Rec],
    chrom: &str,
    pos: u64,
    out: &mut String,
) -> Result<(), Error> {
    let mut called = BTreeSet::new();
    for r in cover {
        if r.is_block() || call_problem(r).is_some() {
            continue;
        }
        let (real, (genotype, _)) = (r.real_alts(), r.gt()?);
        for (n, alt) in (1..).zip(&r.alts) {
            if genotype.contains(&Some(n)) && real.contains(&alt.as_str()) {
                called.insert(trimmed(r.pos, &r.ref_, alt));
            }
        }
    }
    let mut annotated = BTreeSet::new();
    let mut here = Vec::new();
    for r in &ann.records {
        if r.chrom != chrom || r.pos > pos || pos > r.end {
            continue;
        }
        let alleles: BTreeSet<_> = r
            .real_alts()
            .into_iter()
            .map(|alt| trimmed(r.pos, &r.ref_, alt))
            .collect();
        // A record that was not split has the class of all its ALTs, so each
        // of them must be called.
        let ours = !alleles.is_empty() && alleles.is_subset(&called);
        // An allele at an APOE site is never named.
        if !apoe_site(chrom, r.pos) && (ours || r.has_alt_call().unwrap_or(false)) {
            here.push((r, ours));
        }
        annotated.extend(alleles);
    }
    if let Some(note) = older_note(a).filter(|_| !here.is_empty()) {
        push(out, format!("  {note}"));
    }
    for (r, ours) in &here {
        let name = format!(
            "{}:{} {}>{}",
            contig_name(&r.chrom),
            r.pos,
            r.ref_,
            r.real_alts().join(",")
        );
        if !ours {
            push(
                out,
                format!(
                    "  The annotated VCF has {name} here. Its relation to the call in the \
                     genotype file is not resolved."
                ),
            );
        }
        if let Some(line) = other_allele(a.query, r, &ann.csq) {
            push(out, format!("  {}", line.trim()));
        }
        let class: Vec<String> = annotation_lines(r, &ann.csq, None, "", false)
            .into_iter()
            .filter(|line| {
                ["consequence", "ClinVar", "clinical significance", "highest"]
                    .iter()
                    .any(|label| line.starts_with(label))
            })
            .collect();
        if !class.is_empty() {
            let whose = if *ours && called.len() == 1 {
                "Its class".to_owned()
            } else {
                format!("Class of {name}")
            };
            push(out, format!("  {whose}: {}.", class.join("; ")));
        }
    }
    if !here.is_empty() {
        for (at, r, alt) in called.difference(&annotated) {
            if !apoe_site(chrom, *at) {
                push(
                    out,
                    format!(
                        "  The annotated VCF has no record of the called {}:{at} {r}>{alt}, so \
                         its class is not known.",
                        contig_name(chrom)
                    ),
                );
            }
        }
    }
    Ok(())
}

fn push(out: &mut String, line: impl AsRef<str>) {
    out.push_str(line.as_ref());
    out.push('\n');
}

/// The CSQ entry to print: of `gene` when given; then the most severe
/// IMPACT, and among those VEP's PICK, MANE Select, the canonical
/// transcript, else the first.
fn pick<'a>(entries: Vec<Entry<'a>>, gene: Option<&str>) -> Option<Entry<'a>> {
    let mut entries = entries;
    if let Some(g) = gene {
        let up = text::upper(g);
        let mine: Vec<Entry> = entries
            .iter()
            .filter(|e| text::upper(e.get("SYMBOL")) == up)
            .cloned()
            .collect();
        if !mine.is_empty() {
            entries = mine;
        }
    }
    let rank = |e: &Entry| match e.get("IMPACT") {
        "HIGH" => 0,
        "MODERATE" => 1,
        "LOW" => 2,
        "MODIFIER" => 3,
        _ => 4,
    };
    let best = entries.iter().map(rank).min()?;
    let entries: Vec<Entry> = entries.into_iter().filter(|e| rank(e) == best).collect();
    let tests: [&dyn Fn(&Entry) -> bool; 3] = [
        &|e| e.get("PICK") == "1",
        &|e| !e.get("MANE_SELECT").is_empty(),
        &|e| e.get("CANONICAL") == "YES",
    ];
    for t in tests {
        if let Some(e) = entries.iter().find(|e| t(e)) {
            return Some(e.clone());
        }
    }
    entries.into_iter().next()
}

/// heterozygous, homozygous, hemizygous, half call or no call.
fn zygosity<T: PartialEq>(bases: &[Option<T>]) -> &'static str {
    let called: Vec<&T> = bases.iter().flatten().collect();
    if bases.is_empty() || called.is_empty() {
        "no call"
    } else if called.len() < bases.len() {
        "half call"
    } else if bases.len() == 1 {
        "hemizygous"
    } else if called.iter().all(|b| *b == called[0]) {
        "homozygous"
    } else {
        "heterozygous"
    }
}

/// Whether a normalised chromosome is the mitochondrial genome.
fn is_mito(chrom: &str) -> bool {
    matches!(chrom.strip_prefix("chr").unwrap_or(chrom), "M" | "MT")
}

/// [`zygosity`], except that a full call on chrM is an "mtDNA call": mtDNA
/// has many copies per cell, so homozygous and heterozygous do not apply.
fn zygosity_on<T: PartialEq>(chrom: &str, bases: &[Option<T>]) -> &'static str {
    match zygosity(bases) {
        "hemizygous" | "homozygous" | "heterozygous" if is_mito(chrom) => "mtDNA call",
        word => word,
    }
}

/// What a germline genotype on chrM does not show.
const MITO_NOTE: &str = "mtDNA: a germline call on DNA with many copies per cell. It does not \
    measure heteroplasmy and can miss a variant carried by a minority of the copies; see the \
    mitochondrial analysis (step 20).";

fn fmt_gt(bases: &[Option<&str>], phased: bool) -> String {
    if bases.is_empty() {
        return ".".into();
    }
    let parts: Vec<&str> = bases.iter().map(|b| b.unwrap_or(".")).collect();
    parts.join(if phased { "|" } else { "/" })
}

fn depth_text(r: &Rec) -> String {
    let mut parts = Vec::new();
    for (k, label) in [
        ("DP", "depth"),
        ("MIN_DP", "lowest depth in the block"),
        ("GQ", "genotype quality"),
    ] {
        if let Some(v) = r.fmt(k).filter(|v| !v.is_empty() && *v != ".") {
            parts.push(format!("{label} {v}"));
        }
    }
    if !r.qual.is_empty() && r.qual != "." && !r.is_block() {
        parts.push(format!("QUAL {}", r.qual));
    }
    if parts.is_empty() {
        "no depth or quality recorded".into()
    } else {
        parts.join(", ")
    }
}

fn filtered(r: &Rec) -> bool {
    !matches!(r.filter.as_str(), "PASS" | "." | "")
}

/// The sample's own filter (FORMAT/FT) when it did not pass. FILTER judges
/// the site; FT judges this genotype and can fail on a passing site.
fn sample_filter(r: &Rec) -> Option<&str> {
    r.fmt("FT").filter(|v| !matches!(*v, "PASS" | "." | ""))
}

/// The flag of a listed variant whose record failed the caller's filter.
fn filter_flag(r: &Rec) -> String {
    if filtered(r) {
        format!(", filter {}", r.filter)
    } else {
        String::new()
    }
}

/// The genotype and its label for a listed variant. A call that cannot be used
/// ([`call_problem`]) shows its raw VCF GT with the reason, as the answer for one
/// site does, never an allele pair and a zygosity. A chrM call names no zygosity,
/// so only its own filter (FORMAT/FT) does that there.
fn listed_call(
    r: &Rec,
    bases: &[Option<&str>],
    phased: bool,
    chrom: &str,
    pos: u64,
    summary: Option<&Summary>,
) -> (String, String) {
    let problem = sample_filter(r)
        .map(|ft| format!("sample genotype failed its filter (FT={ft})"))
        .or_else(|| (!is_mito(chrom)).then(|| call_problem(r)).flatten());
    match problem {
        Some(problem) => (
            format!("VCF GT {}", r.fmt("GT").unwrap_or(".")),
            format!("no usable call: {problem}"),
        ),
        None => (
            fmt_gt(bases, phased),
            zygosity_at(bases, chrom, pos, summary).to_owned(),
        ),
    }
}

/// Evidence that prevents a genotype from being used as a call. A missing
/// depth or quality field is common in imported genotype files, so one
/// missing field does not hold a call. A multi-base reference block with
/// neither MIN_DP nor GQ does: nothing bounds the depth at the queried base.
fn call_problem(r: &Rec) -> Option<String> {
    // Depths are integers; GQ may be a float (FreeBayes writes one).
    let value = |key| r.fmt(key).and_then(|v| v.parse::<i64>().ok());
    let depth = if r.is_block() {
        value("MIN_DP").or_else(|| value("DP"))
    } else {
        value("DP")
    };
    let gq = r
        .fmt("GQ")
        .and_then(|v| v.parse::<f64>().ok())
        .filter(|x| x.is_finite());
    if depth == Some(0) {
        Some("zero read depth".into())
    } else if gq.is_some_and(|gq| gq < 20.0) {
        Some("genotype quality below 20".into())
    } else if filtered(r) {
        Some("record failed the caller's filter".into())
    } else if r.is_block() && r.end > r.pos && value("MIN_DP").is_none() && gq.is_none() {
        // A multi-base block's DP is not a per-base depth (GATK writes the
        // median); without MIN_DP or a block GQ nothing bounds this base.
        Some("depth not verified at this base: the block has no MIN_DP or GQ".into())
    } else if gq.is_none() && depth.is_some_and(|d| d < 10) {
        Some("read depth below 10 without genotype quality".into())
    } else {
        sample_filter(r).map(|ft| format!("sample genotype failed its filter (FT={ft})"))
    }
}

/// True when one recorded allele (a `GT=0` reference block or a one-allele
/// sequence row) at `chrom:pos` is the whole genotype, the locus haploid:
/// mitochondrial contigs always, and non-PAR chrX/chrY only when the sex
/// check says the sample is male. Without that result (no summary, or no
/// sex inferred) one copy is not shown, so the ploidy stays unresolved.
/// Autosomes and PAR regions are diploid.
fn biologically_haploid(chrom: &str, pos: u64, summary: Option<&Summary>) -> bool {
    if !og_io::one_copy(chrom.as_bytes(), pos) {
        return false;
    }
    let c = chrom.strip_prefix("chr").unwrap_or(chrom);
    if matches!(c, "M" | "MT") {
        return true;
    }
    matches!(summary::inferred_sex(summary), Some("male"))
}

/// The pieces of `first..=last` on `chrom` where one recorded allele is the
/// whole genotype, as [`biologically_haploid`] reads each position.
fn haploid_pieces(
    chrom: &str,
    first: u64,
    last: u64,
    summary: Option<&Summary>,
) -> Vec<(u64, u64)> {
    let pieces = og_io::one_copy_pieces(chrom.as_bytes(), first, last);
    let mito = matches!(chrom.strip_prefix("chr").unwrap_or(chrom), "M" | "MT");
    if mito || matches!(summary::inferred_sex(summary), Some("male")) {
        pieces
    } else {
        Vec::new()
    }
}

/// [`zygosity`] of a call at `chrom:pos`: one recorded allele is
/// `hemizygous` only where the locus has one copy; elsewhere it says nothing
/// about the other copy.
fn zygosity_at<T: PartialEq>(
    bases: &[Option<T>],
    chrom: &str,
    pos: u64,
    summary: Option<&Summary>,
) -> &'static str {
    match zygosity_on(chrom, bases) {
        "hemizygous" if !biologically_haploid(chrom, pos, summary) => {
            "one allele recorded (ploidy not resolved)"
        }
        z => z,
    }
}

/// Said under a homozygous or homozygous-reference genotype: the gVCF holds
/// only small-variant calls, and og lookup reads no copy-number or SV output.
const TWO_COPIES_ASSUMED: &str = "copy number: not checked; the genotype is read from \
     the small-variant calls with two copies assumed, and a deletion of one copy would read the \
     same (see the structural-variant and copy-number sections of the report)";

/// Whether a carried ALT of `r` changes the base at `pos`, and whether it
/// deletes it. The bases REF and ALT share are trimmed first, so a deletion
/// does not touch its anchor base or a base its REF only pads. `trimmed`
/// keeps one base of each allele, so that base can be a shared one too: the
/// anchor before the change, or the first base kept after it. A symbolic
/// `<DEL>` deletes the bases after POS up to its INFO/END.
fn change_at(r: &Rec, pos: u64) -> Option<bool> {
    let real = r.real_alts();
    let (bases, _) = r.bases().ok()?;
    bases
        .into_iter()
        .flatten()
        .filter(|b| real.contains(b))
        .filter_map(|alt| {
            if alt.starts_with("<DEL") {
                return (r.pos < pos && pos <= r.end).then_some(true);
            }
            let (start, ref_, alt) = trimmed(r.pos, &r.ref_, alt);
            let (r, a) = (ref_.as_bytes(), alt.as_bytes());
            let before = r.first() == a.first();
            let after = !before && r.last() == a.last();
            let changed = start + u64::from(before)..start + (r.len() - usize::from(after)) as u64;
            changed.contains(&pos).then_some(r.len() > a.len())
        })
        .max()
}

/// The end of a genotype line when usable variants that start earlier than
/// this position, other than `r`, also change it: each by name with its own
/// genotype. Empty when there is none. The caller writes each call on its
/// own, so with a deletion the calls do not say how many copies are left, and
/// this text does not count them.
fn also_inside(
    cover: &[&Rec],
    r: &Rec,
    chrom: &str,
    pos: u64,
    summary: Option<&Summary>,
) -> Result<String, Error> {
    let mut named = Vec::new();
    let mut deleted = change_at(r, pos) == Some(true);
    for o in cover {
        if std::ptr::eq(*o, r)
            || o.pos >= pos
            || o.is_block()
            || !o.has_alt_call().unwrap_or(false)
            || call_problem(o).is_some()
        {
            continue;
        }
        let Some(deletes) = change_at(o, pos) else {
            continue;
        };
        let (bases, phased) = o.bases()?;
        deleted |= deletes;
        named.push(format!(
            "the {} {}:{} {}>{}, genotype {} ({})",
            if deletes { "deletion" } else { "variant" },
            contig_name(&o.chrom),
            o.pos,
            o.ref_,
            o.real_alts().join(","),
            fmt_gt(&bases, phased),
            zygosity_at(&bases, chrom, pos, summary),
        ));
    }
    if named.is_empty() {
        return Ok(String::new());
    }
    Ok(format!(
        "; this position also lies inside {}. {}",
        named.join(" and inside "),
        if deleted {
            "Read these calls together: the genotype at this position may not show how many \
             copies are left."
        } else {
            "Read these calls together."
        }
    ))
}

/// The record that answers for `pos` among the ones that cover it.
fn site_record<'a>(cover: &[&'a Rec], pos: u64) -> Option<&'a Rec> {
    let has_alt = |r: &&&Rec| r.has_alt_call().unwrap_or(false);
    let usable_alt = |r: &&&Rec| has_alt(r) && call_problem(r).is_none();
    cover
        .iter()
        .find(|r| r.pos == pos && !r.is_block() && usable_alt(r))
        // A usable record at the position, then a usable ALT that spans it:
        // a failed record here (a RefCall or LowQual candidate inside a
        // called deletion, or one with no genotype) must not hide the
        // deletion.
        .or_else(|| {
            cover.iter().find(|r| {
                r.pos == pos
                    && !r.is_block()
                    && call_problem(r).is_none()
                    && r.has_call().unwrap_or(false)
            })
        })
        .or_else(|| cover.iter().find(|r| !r.is_block() && usable_alt(r)))
        .or_else(|| cover.iter().find(|r| r.pos == pos && !r.is_block()))
        // A held spanning ALT conflicts with an overlapping reference block.
        .or_else(|| cover.iter().find(|r| !r.is_block() && has_alt(r)))
        .or_else(|| {
            cover
                .iter()
                .find(|r| r.is_block() && call_problem(r).is_none())
        })
        .or_else(|| cover.iter().find(|r| r.is_block()))
        .or_else(|| cover.first())
        .copied()
}

/// The genotype lines of one position of the gVCF.
fn site_genotype(
    gvcf: &Region,
    chrom: &str,
    pos: u64,
    ref_: &str,
    summary: Option<&Summary>,
) -> Result<Vec<String>, Error> {
    let cover: Vec<&Rec> = gvcf
        .records
        .iter()
        .filter(|r| r.chrom == chrom && r.pos <= pos && pos <= r.end)
        .collect();
    let Some(r) = site_record(&cover, pos) else {
        return Ok(vec![
            "genotype: no call (no gVCF record covers this position)".into(),
        ]);
    };
    let (bases, phased) = r.bases()?;
    let mut lines = Vec::new();
    // A homozygous or homozygous-reference line from the small-variant calls
    // alone: a deletion of one copy reads the same.
    let mut two_copies_assumed = false;
    let at = format!("{}:{}-{}", contig_name(&r.chrom), r.pos, r.end);
    if let Some(problem) = call_problem(r)
        && bases.iter().any(Option::is_some)
    {
        let raw_gt = r.fmt("GT").unwrap_or(".");
        lines.push(format!(
            "genotype: no usable call ({problem}; VCF GT {raw_gt})"
        ));
    } else if r.is_block() {
        if !r.has_call()? {
            lines.push(format!(
                "genotype: no call (reference block {at} has no genotype)"
            ));
        } else {
            let (idx, phased) = r.gt()?;
            // The table's base, else the block's own when it starts here;
            // an empty one reads as none.
            let base = if !ref_.is_empty() && ref_ != "." {
                ref_
            } else if r.pos == pos {
                r.ref_.as_str()
            } else {
                ""
            };
            let base = if base.is_empty() { "ref" } else { base };
            let is_ref = |i: &Option<i128>| *i == Some(0);
            let gt = idx
                .iter()
                .map(|i| if is_ref(i) { base } else { "." })
                .collect::<Vec<_>>()
                .join(if phased { "|" } else { "/" });
            let what = if idx.iter().all(is_ref) {
                if is_mito(chrom) {
                    "mtDNA reference call"
                } else if idx.len() != 1 {
                    two_copies_assumed = true;
                    "homozygous reference"
                } else if biologically_haploid(chrom, pos, summary) {
                    "hemizygous reference"
                } else {
                    // One recorded allele at a two-copy locus says nothing
                    // about the other copy.
                    "reference, one allele recorded (ploidy not resolved)"
                }
            } else {
                let marks: Vec<Option<u8>> = idx.iter().map(|i| is_ref(i).then_some(0)).collect();
                zygosity_on(chrom, &marks)
            };
            lines.push(format!(
                "genotype: {gt} ({what}, inside the reference block {at})"
            ));
        }
    } else if r.pos != pos {
        two_copies_assumed = zygosity(&bases) == "homozygous";
        lines.push(format!(
            "genotype: this position lies inside the variant called at {}:{} {}>{}, genotype {} ({}){}",
            contig_name(&r.chrom),
            r.pos,
            r.ref_,
            r.real_alts().join(","),
            fmt_gt(&bases, phased),
            zygosity_at(&bases, chrom, pos, summary),
            also_inside(&cover, r, chrom, pos, summary)?
        ));
    } else {
        two_copies_assumed = zygosity(&bases) == "homozygous";
        let alts = r.real_alts().join(",");
        let gt = fmt_gt(&bases, phased);
        let zygosity = zygosity_at(&bases, chrom, pos, summary);
        let inside = also_inside(&cover, r, chrom, pos, summary)?;
        // With another variant over this base, none of these words counts
        // its copies: a copy that reads as REF or ALT may be the deleted one.
        let detail = if !inside.is_empty()
            && matches!(zygosity, "heterozygous" | "homozygous" | "hemizygous")
        {
            String::new()
        } else {
            format!(
                " ({zygosity}; REF {}, ALT {})",
                r.ref_,
                if alts.is_empty() { "." } else { &alts }
            )
        };
        lines.push(format!("genotype: {gt}{detail}{inside}"));
    }
    if two_copies_assumed && !biologically_haploid(chrom, pos, summary) {
        lines.push(TWO_COPIES_ASSUMED.into());
    }
    lines.push(format!("evidence: {}", depth_text(r)));
    if filtered(r) {
        lines.push(format!(
            "filter: {} (the caller did not pass this call; read it as uncertain)",
            r.filter
        ));
    }
    if is_mito(chrom) {
        lines.push(MITO_NOTE.into());
    }
    Ok(lines)
}

/// The strand the bases are on. A paper or a test may name a gene on the
/// minus strand by its own strand, where every base is the complement. At
/// an A/T or C/G site the complement is the other allele, so the letters
/// alone cannot show which strand a source used.
fn strand_lines(gvcf: &Region, ann: Option<&Region>, chrom: &str, pos: u64) -> Vec<String> {
    let mut lines = vec![
        "strand: bases are on the GRCh38 forward (+) strand, as dbSNP gives them; a paper or test \
         may name them on the gene's strand; for a gene on the minus strand each base is then the \
         complement (A-T, C-G)"
            .to_owned(),
    ];
    let comp = |b: &str| match b {
        "A" => Some("T"),
        "T" => Some("A"),
        "C" => Some("G"),
        "G" => Some("C"),
        _ => None,
    };
    let palindromic = |r: &Rec| {
        comp(&text::upper(&r.ref_))
            .is_some_and(|c| r.real_alts().iter().any(|a| text::upper(a) == c))
    };
    let here = |r: &&Rec| r.chrom == chrom && r.pos == pos && !r.is_block();
    let records = gvcf
        .records
        .iter()
        .filter(here)
        .chain(ann.into_iter().flat_map(|a| a.records.iter().filter(here)));
    for r in records {
        if palindromic(r) {
            lines.push(
                "palindromic site (A/T or C/G): the complement of one allele is the other, so the \
                 bases cannot show which strand a source used; take its strand from the source or \
                 dbSNP before comparing alleles"
                    .to_owned(),
            );
            break;
        }
    }
    lines
}

/// VEP writes a comma inside a value as `&`; ClinVar writes spaces as `_`.
/// Then `re.sub(r"\s*,\s*", ", ", v).strip()`.
fn clinvar_text(v: &str) -> String {
    let v = v.replace('&', ",").replace('_', " ");
    let parts: Vec<&str> = v.split(',').collect();
    let last = parts.len() - 1;
    let parts: Vec<&str> = parts
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let p = if i > 0 {
                p.trim_start_matches(text::is_space)
            } else {
                p
            };
            if i < last {
                p.trim_end_matches(text::is_space)
            } else {
                p
            }
        })
        .collect();
    text::strip(&parts.join(", "), None).to_owned()
}

/// VEP consequences that place a variant beside a gene, not in it: VEP
/// gives them to every gene within its 5,000 bp `--distance`.
const BESIDE_GENE: [&str; 3] = [
    "upstream_gene_variant",
    "downstream_gene_variant",
    "intergenic_variant",
];

/// True when the entry only places the variant beside its gene. An entry
/// with no Consequence counts as in the gene.
fn beside_gene(e: &Entry) -> bool {
    let c = e.get("Consequence");
    !c.is_empty() && c.split('&').all(|t| BESIDE_GENE.contains(&t))
}

fn first_hidden_gene(genes: &str) -> Option<String> {
    use og_summary::secondary_findings::hides;
    genes
        .split(['|', ',', ';', '&', ' '])
        .map(|g| g.split(':').next().unwrap_or_default())
        .find(|g| hides(g))
        .map(str::to_owned)
}

/// The secondary-only ACMG SF gene named by the queried gene, step 23's
/// `PGP_GENE`, or the variant's VEP `CSQ` consequences — independent of
/// ClinVar's `GENEINFO` metadata. A gene that is only upstream or downstream
/// does not count while another entry places the variant inside a gene; with
/// no such gene, the genes beside it count.
fn locus_withholding_gene(r: &Rec, entries: &[Entry], gene: Option<&str>) -> Option<String> {
    use og_summary::secondary_findings::hides;

    if let Some(g) = gene.filter(|g| hides(g)) {
        return Some(g.to_owned());
    }
    let inside = entries
        .iter()
        .any(|e| !e.get("SYMBOL").is_empty() && !beside_gene(e));
    // Step 23's ranked gene follows the same rule: one it only places beside
    // the variant does not count while CSQ places the variant inside a gene.
    let ranked_beside = r
        .info_str("PGP_CSQ")
        .is_some_and(|c| !c.is_empty() && c.split('&').all(|t| BESIDE_GENE.contains(&t)));
    if !(inside && ranked_beside)
        && let Some(g) = r.info_str("PGP_GENE").and_then(first_hidden_gene)
    {
        return Some(g);
    }
    // Only beside genes (a promoter variant): every one of them counts.
    entries
        .iter()
        .filter(|e| !inside || !beside_gene(e))
        .map(|e| e.get("SYMBOL"))
        .find(|g| hides(g))
        .map(str::to_owned)
}

/// The secondary-only ACMG SF gene whose ClinVar classification the opt-out
/// withholds for this record, if any. ClinVar's own gene (`GENEINFO`) decides
/// whether ClinVar lines are withheld when the record has a real value; else
/// [`locus_withholding_gene`] decides. The queried gene counts in both cases.
fn withholding_gene(r: &Rec, entries: &[Entry], gene: Option<&str>) -> Option<String> {
    use og_summary::secondary_findings::hides;

    if let Some(g) = gene.filter(|g| hides(g)) {
        return Some(g.to_owned());
    }
    // An unassigned GENEINFO (`.`) names no gene: fall through to PGP_GENE and CSQ.
    if let Some(info) = r
        .info_str("GENEINFO")
        .filter(|v| !v.is_empty() && *v != ".")
    {
        return first_hidden_gene(info);
    }
    locus_withholding_gene(r, entries, gene)
}

fn annotation_lines(
    r: &Rec,
    fields: &Csq,
    gene: Option<&str>,
    indent: &str,
    hide_secondary: bool,
) -> Vec<String> {
    let entries = r.csq(fields);
    let withheld = if hide_secondary {
        withholding_gene(r, &entries, gene)
    } else {
        None
    };
    let hide_clinvar = withheld.is_some();
    // Print the withheld notice only when the variant's own locus/query
    // identifies a hidden gene, independent of ClinVar's GENEINFO, so a
    // ClinVar-only association on a neighbouring gene cannot be disclosed
    // through the notice.
    let notice_gene = if hide_clinvar {
        locus_withholding_gene(r, &entries, gene)
    } else {
        None
    };
    let e = pick(entries, gene);
    let mut out = Vec::new();
    if let Some(g) = &notice_gene {
        // Printed for every variant of such a gene, with or without a
        // ClinVar record, so the line itself says nothing about one.
        out.push(format!(
            "{indent}ClinVar classification withheld: secondary findings are off (gene {g})"
        ));
    }
    let get = |k: &str| e.as_ref().map_or("", |e| e.get(k));
    let sym = get("SYMBOL");
    if !sym.is_empty() {
        out.push(format!("{indent}gene: {sym}"));
    }
    for (k, label) in CSQ_SHOW {
        // The pipeline's ClinVar file holds P/LP records only: no value
        // there is no current P/LP record, not "ClinVar does not list it",
        // and the VEP-cache class below may be older than the release.
        if k == "ClinVar_CLNSIG" && fields.1 && e.is_some() && !hide_clinvar && get(k).is_empty() {
            out.push(format!("{indent}{label}: {CLINVAR_NOT_PLP}"));
            continue;
        }
        let v = get(k);
        let v = if k.starts_with("ClinVar_") || k == "CLIN_SIG" {
            if hide_clinvar {
                continue;
            }
            clinvar_text(v)
        } else {
            v.replace('&', ", ")
        };
        if !v.is_empty() {
            out.push(format!("{indent}{label}: {v}"));
        }
    }
    for k in ["CLNSIG", "CLNREVSTAT", "CLNDN"] {
        if !hide_clinvar
            && let Some(v) = r.info_str(k).filter(|v| !v.is_empty())
            && get(&format!("ClinVar_{k}")).is_empty()
        {
            out.push(format!("{indent}ClinVar {k}: {}", v.replace('_', " ")));
        }
    }
    if !fields.is_empty() && e.is_none() {
        out.push(format!("{indent}(no VEP annotation on this record)"));
    }
    out
}

/// For an rsID query, the line that says when an annotated record at the
/// position is not that rsID: the table gives a position, not an allele, so
/// another variant there (an insertion on the same anchor base, a deletion
/// over it) would otherwise read as the rsID with its ClinVar text.
fn other_allele(query: &str, r: &Rec, fields: &Csq) -> Option<String> {
    if !is_rsid(query) {
        return None;
    }
    let ids: Vec<String> = r.ids(fields).iter().map(|i| text::lower(i)).collect();
    if ids.iter().any(|i| i.eq_ignore_ascii_case(query)) {
        return None;
    }
    let own: Vec<&str> = ids
        .iter()
        .map(String::as_str)
        .filter(|i| is_rsid(i))
        .collect();
    Some(if own.is_empty() {
        format!(
            "    matched by position only: this record names no rsID, so it may be a different \
             variant from {query}"
        )
    } else {
        format!(
            "    this is a different variant at the same position, not {query} (this record: {})",
            own.join(", ")
        )
    })
}

/// `ref_>alt` at `pos` with the bases both alleles share trimmed, the last
/// ones first, as `bcftools norm` trims a split record (it keeps one base
/// of each allele).
fn trimmed(pos: u64, ref_: &str, alt: &str) -> (u64, String, String) {
    let (mut r, mut a) = (ref_.as_bytes(), alt.as_bytes());
    while r.len() > 1
        && a.len() > 1
        && r.last().map(u8::to_ascii_uppercase) == a.last().map(u8::to_ascii_uppercase)
    {
        r = &r[..r.len() - 1];
        a = &a[..a.len() - 1];
    }
    let mut pos = pos;
    while r.len() > 1 && a.len() > 1 && r[0].eq_ignore_ascii_case(&a[0]) {
        r = &r[1..];
        a = &a[1..];
        pos += 1;
    }
    let up = |b: &[u8]| String::from_utf8_lossy(b).to_ascii_uppercase();
    (pos, up(r), up(a))
}

/// Whether a FILTER passes step 13's input filter (`bcftools view -f PASS,.`).
fn passed(filter: &str) -> bool {
    matches!(filter, "PASS" | ".")
}

/// Whether two genotypes are the same call. When both are phased, the order
/// of the alleles is their phase (VCF 4.3 section 1.6.2), and a split keeps
/// it, so 0|1 is not 1|0. Otherwise the order says nothing and is ignored.
fn same_gt(a: &[Option<i128>], a_phased: bool, b: &[Option<i128>], b_phased: bool) -> bool {
    if a_phased && b_phased {
        return a == b;
    }
    let sorted = |v: &[Option<i128>]| {
        let mut v = v.to_vec();
        v.sort();
        v
    };
    sorted(a) == sorted(b)
}

/// The genotype text of a record of the annotated VCF, and what it is.
/// Step 13 splits a multiallelic call into one record per ALT (`bcftools
/// norm -m -any`), and the split writes the other ALT as 0: a 1/2 call
/// becomes 1/0 and 0/1. So a 0 there can stand for another ALT, not for
/// REF. The record's source is the one call of the genotype file that holds
/// its REF>ALT (compared trimmed, as the split trims it).
///
/// - A source with one ALT whose genotype is the record's: the record's own
///   genotype, whose 0 is REF.
/// - A source with more ALTs and a usable genotype that holds this ALT and
///   splits into the record's genotype: the source's genotype.
/// - Otherwise the source is not known: `bcftools norm -f` also left-aligns
///   each split record on its own, so it can move away from its call, and a
///   lookup reads only the calls over its own span. When another record of
///   the annotated VCF holds the same REF>ALT, a call outside the span may
///   have moved onto this one, so no source is taken as proven. The text
///   names only the ALT the record carries, and says the other copy is not
///   known.
fn ann_genotype(
    r: &Rec,
    gvcf: &Region,
    ann: &Region,
    summary: Option<&Summary>,
) -> Result<(String, String), Error> {
    let unusable = |problem: String| {
        (
            format!("VCF GT {}", r.fmt("GT").unwrap_or(".")),
            format!("no usable call: {problem}"),
        )
    };
    if let Some(ft) = sample_filter(r) {
        return Ok(unusable(format!(
            "sample genotype failed its filter (FT={ft})"
        )));
    }
    let (bases, phased) = r.bases()?;
    let own = (
        fmt_gt(&bases, phased),
        zygosity_at(&bases, &r.chrom, r.pos, summary).to_owned(),
    );
    let (idx, idx_phased) = r.gt()?;
    let [alt] = r.alts.as_slice() else {
        // Not a split record: its genotype indexes its own ALTs, but must still
        // pass call_problem(r) so low-GQ / zero-DP calls never print as usable.
        if let Some(problem) = call_problem(r) {
            return Ok(unusable(problem));
        }
        return Ok(own);
    };
    if !idx.contains(&Some(0)) || r.real_alts().is_empty() {
        if let Some(problem) = call_problem(r) {
            return Ok(unusable(problem));
        }
        return Ok(own);
    }
    let key = trimmed(r.pos, &r.ref_, alt);
    let twins = ann
        .records
        .iter()
        .filter(|o| o.chrom == r.chrom)
        .filter(|o| matches!(o.alts.as_slice(), [a] if trimmed(o.pos, &o.ref_, a) == key))
        .count();
    let (sources, failed): (Vec<_>, Vec<_>) =
        gvcf.records
            .iter()
            .filter(|g| g.chrom == r.chrom && !g.is_block())
            .filter_map(|g| {
                let real = g.real_alts();
                let j = g.alts.iter().position(|a| {
                    real.contains(&a.as_str()) && trimmed(g.pos, &g.ref_, a) == key
                })?;
                Some((g, i128::try_from(j).ok()? + 1))
            })
            // Step 13 keeps only the calls whose FILTER is PASS or `.`
            // (`bcftools view -f PASS,.`) before it splits, so a call that
            // failed its filter is never the source of a record that went
            // through that filter. A record that failed its own filter did
            // not, and its FILTER tells its source from no other call.
            .partition(|(g, _)| !passed(&r.filter) || passed(&g.filter));
    let why = match sources.as_slice() {
        _ if twins > 1 => format!(
            "{twins} records of the annotated VCF hold this REF and ALT, so a call with two ALT alleles nearby may have been moved onto this position by the split"
        ),
        [(g, _)] if g.real_alts().len() == 1 => {
            // The same genotype: the record is this call, which had one ALT.
            // A call whose genotype is not usable (`call_problem`) is not
            // printed as the record's, as with a call of more ALTs below.
            let (gidx, gphased) = g.gt()?;
            match call_problem(g) {
                None if same_gt(&gidx, gphased, &idx, idx_phased) => {
                    if let Some(problem) = call_problem(r) {
                        return Ok(unusable(problem));
                    }
                    return Ok(own);
                }
                Some(problem) if same_gt(&gidx, gphased, &idx, idx_phased) => format!(
                    "its call {}:{} {}>{} in the genotype file has no usable genotype ({problem})",
                    contig_name(&g.chrom),
                    g.pos,
                    g.ref_,
                    g.real_alts().join(",")
                ),
                _ => format!(
                    "its call {}:{} {}>{} in the genotype file has another genotype",
                    contig_name(&g.chrom),
                    g.pos,
                    g.ref_,
                    g.real_alts().join(",")
                ),
            }
        }
        [(g, j)] => {
            let (gidx, gidx_phased) = g.gt()?;
            // The record's genotype as the split writes it from this call:
            // this ALT as 1, any other allele as 0. When it is not the
            // record's genotype (an annotation from another run, say), the
            // call is not proven to be the record's source.
            let projected = gidx
                .iter()
                .map(|i| i.map(|i| i128::from(i == *j)))
                .collect::<Vec<_>>();
            let splits_to_record = same_gt(&projected, gidx_phased, &idx, idx_phased);
            match call_problem(g) {
                None if gidx.contains(&Some(*j)) && !splits_to_record => format!(
                    "its call {}:{} {}>{} in the genotype file has a genotype that does not split into this record's, so the annotation may come from another run",
                    contig_name(&g.chrom),
                    g.pos,
                    g.ref_,
                    g.real_alts().join(",")
                ),
                None if gidx.contains(&Some(*j)) => {
                    let (gbases, gphased) = g.bases()?;
                    let called: Vec<i128> = gidx.iter().flatten().copied().collect();
                    let two_alts = called.len() == gidx.len()
                        && called.len() > 1
                        && called.iter().all(|i| *i > 0)
                        && called.iter().any(|i| *i != called[0]);
                    let what = if two_alts {
                        "two different ALT alleles, no REF copy"
                    } else {
                        zygosity_at(&gbases, &g.chrom, g.pos, summary)
                    };
                    return Ok((
                        fmt_gt(&gbases, gphased),
                        format!(
                            "{what}; genotype of the original call {}:{} {}>{}, which step 13 split into one record per ALT",
                            contig_name(&g.chrom),
                            g.pos,
                            g.ref_,
                            g.real_alts().join(",")
                        ),
                    ));
                }
                problem => format!(
                    "its call {}:{} {}>{} in the genotype file has no usable genotype for this ALT ({})",
                    contig_name(&g.chrom),
                    g.pos,
                    g.ref_,
                    g.real_alts().join(","),
                    problem.unwrap_or_else(|| "the genotype does not hold it".to_owned())
                ),
            }
        }
        [] => match failed.as_slice() {
            [(g, _), ..] => format!(
                "its call {}:{} {}>{} in the genotype file failed its filter (FILTER {}), and step 13 drops such a call before it splits, so the annotation comes from another call",
                contig_name(&g.chrom),
                g.pos,
                g.ref_,
                g.real_alts().join(","),
                g.filter
            ),
            [] => "no call in the genotype file holds this REF and ALT".to_owned(),
        },
        _ => "more than one call in the genotype file holds this REF and ALT".to_owned(),
    };
    let carried: Vec<&str> = idx
        .iter()
        .flatten()
        .filter(|i| **i > 0)
        .filter_map(|i| r.alts.get(usize::try_from(*i - 1).ok()?))
        .map(String::as_str)
        .collect();
    let carried = if carried.is_empty() {
        ".".to_owned()
    } else {
        carried.join(",")
    };
    Ok((
        format!("{carried} carried"),
        format!(
            "the other copy is not known: {why}, and step 13 splits a call with two ALT alleles into one record per ALT, where a 0 can stand for the other ALT; read the call in the VCF of step 3"
        ),
    ))
}

/// The two sites of the APOE alleles: rs429358 and rs7412.
fn apoe_site(chrom: &str, pos: u64) -> bool {
    chrom == "19" && matches!(pos, 44_908_684 | 44_908_822)
}

/// The genotype text and label of a listed call. An unusable call at an
/// APOE site keeps the reason and loses the genotype, as in the reports: it
/// could name an allele the person does not have.
fn hide_unusable_apoe(gvcf: &Region, r: &Rec, shown: (String, String)) -> (String, String) {
    if !apoe_site(&r.chrom, r.pos) {
        return shown;
    }
    let at_site = |g: &&Rec| g.chrom == r.chrom && g.pos == r.pos && !g.is_block();
    match call_problem(r).or_else(|| gvcf.records.iter().filter(at_site).find_map(call_problem)) {
        Some(problem) => (
            "genotype not shown".to_owned(),
            format!("no usable call: {problem}"),
        ),
        None => shown,
    }
}

fn site(a: &Ask, out: &mut String) -> Result<(), Error> {
    let chrom = norm_chrom(&a.row.chrom);
    let pos = a.row.start;
    let from = if a.row.source.is_empty() {
        String::new()
    } else {
        format!("; from {}", a.row.source)
    };
    push(
        out,
        format!(
            "== {}: {}:{pos} (GRCh38{from})",
            a.query,
            contig_name(&chrom)
        ),
    );
    let apoe = apoe_site(&chrom, pos);
    if apoe {
        push(out, format!("  {}", summary::APOE_WARNING));
    }
    let mut genotype = site_genotype(a.gvcf, &chrom, pos, &a.row.ref_, a.summary)?;
    if apoe
        && let Some(first) = genotype.first_mut()
        && first.starts_with("genotype: no usable call (")
        && let Some((problem, _)) = first.split_once("; VCF GT ")
    {
        *first =
            format!("{problem}; not shown, because it could name an APOE allele you do not have)");
    }
    // Step 13 left-aligns indels before annotation and the gVCF keeps the
    // caller's own anchor, so in a repeat the two files can write one indel
    // at different positions. A reference block here then says nothing
    // about the allele the annotated VCF calls at this position.
    let covers = |r: &&Rec| r.chrom == chrom && r.pos <= pos && pos <= r.end;
    let annotated_alt = a.ann.is_some_and(|ann| calls_alt(ann, &chrom, pos));
    let gvcf_block_only = a.gvcf.records.iter().filter(covers).any(|r| r.is_block())
        && !calls_alt(a.gvcf, &chrom, pos);
    if annotated_alt && gvcf_block_only && !genotype.is_empty() {
        let reading = genotype[0]
            .strip_prefix("genotype: ")
            .unwrap_or(&genotype[0])
            .to_owned();
        genotype[0] = format!(
            "genotype: not resolved (the annotated VCF calls a variant at this position but the \
             gVCF has a reference block here; {MOVED_INDEL}, so read the variant line below and \
             check the reads)"
        );
        genotype.insert(1, format!("gVCF reading: {reading}"));
    }
    for line in genotype {
        push(out, format!("  {line}"));
    }
    for line in strand_lines(a.gvcf, a.ann, &chrom, pos) {
        push(out, format!("  {line}"));
    }
    let mut genes = BTreeSet::new();
    // A position is looked up under the rsID a table gives it and under the
    // annotation's: two variants at one position have an rsID each, and a
    // report may know the site by either.
    let mut rsids: Vec<String> = if is_rsid(a.query) {
        vec![a.query.to_ascii_lowercase()]
    } else {
        a.row.rsid.iter().cloned().collect()
    };
    let mut annotated = is_rsid(a.query);
    match a.ann {
        None => push(
            out,
            "  annotation: no annotated VCF (step 13), so no consequence, ClinVar or gnomAD",
        ),
        Some(ann) => {
            let recs: Vec<&Rec> = ann
                .records
                .iter()
                .filter(|r| r.chrom == chrom && r.pos <= pos && pos <= r.end)
                .collect();
            let shown_alts: std::collections::HashSet<(u64, String, String)> = recs
                .iter()
                .flat_map(|r| {
                    r.real_alts()
                        .into_iter()
                        .map(|alt| trimmed(r.pos, &r.ref_, alt))
                })
                .collect();
            // Step 13 annotates only calls that pass the caller's filter, so
            // a filtered ALT call has no record there but is not reference.
            let held: Vec<&Rec> = a
                .gvcf
                .records
                .iter()
                .filter(|r| {
                    r.chrom == chrom
                        && r.pos <= pos
                        && pos <= r.end
                        && !r.is_block()
                        && filtered(r)
                        && r.has_alt_call().unwrap_or(false)
                        && r.real_alts()
                            .into_iter()
                            .any(|alt| !shown_alts.contains(&trimmed(r.pos, &r.ref_, alt)))
                })
                .collect();
            if recs.is_empty() {
                if let Some(r) = held.first() {
                    push(
                        out,
                        format!(
                            "  annotation: none; the ALT call here failed the caller's filter ({}), and the \
                             annotated VCF (step 13) holds only passing calls, so no consequence, ClinVar or \
                             gnomAD. This is not a reference site; read the call as uncertain",
                            r.filter
                        ),
                    );
                } else {
                    push(
                        out,
                        "  annotation: no variant of this sample here in the annotated VCF (it holds only the \
                         sample's variant calls); ClinVar and gnomAD are not read for a reference or no-call site",
                    );
                }
            } else {
                for r in recs {
                    let (gt, what) =
                        hide_unusable_apoe(a.gvcf, r, ann_genotype(r, a.gvcf, ann, a.summary)?);
                    push(
                        out,
                        format!(
                            "  variant: {}:{} {}>{} {gt} ({what})",
                            contig_name(&r.chrom),
                            r.pos,
                            r.ref_,
                            r.alts.join(","),
                        ),
                    );
                    if let Some(line) = other_allele(a.query, r, &ann.csq) {
                        push(out, line);
                    }
                    if let Some(note) = older_note(a) {
                        push(out, format!("    {note}"));
                    }
                    for line in annotation_lines(r, &ann.csq, None, "    ", a.hide_secondary) {
                        push(out, line);
                    }
                    genes.extend(r.symbols(&ann.csq));
                    if !annotated
                        && let Some(id) = r
                            .ids(&ann.csq)
                            .iter()
                            .map(|i| text::lower(i))
                            .find(|i| i.starts_with("rs"))
                    {
                        annotated = true;
                        if !rsids.contains(&id) {
                            rsids.push(id);
                        }
                    }
                }
                for r in held {
                    // Every call here failed a filter, so none is usable.
                    let problem = call_problem(r)
                        .unwrap_or_else(|| "record failed the caller's filter".into());
                    let call = (
                        format!("VCF GT {}", r.fmt("GT").unwrap_or(".")),
                        format!("no usable call: {problem}"),
                    );
                    let (gt, label) = hide_unusable_apoe(a.gvcf, r, call);
                    push(
                        out,
                        format!(
                            "  filtered call at this position (not annotated by step 13; read as uncertain): {}:{} {}>{} {gt} ({label}; filter {}; {})",
                            contig_name(&r.chrom),
                            r.pos,
                            r.ref_,
                            r.real_alts().join(","),
                            r.filter,
                            depth_text(r)
                        ),
                    );
                }
            }
        }
    }
    push(out, "  in the reports:");
    for line in summary::lines(a.summary, &genes, &rsids)? {
        push(out, line);
    }
    Ok(())
}

/// Count intervals covered by a usable variant or an uncontradicted reference block.
fn covered(
    gvcf: &Region,
    chrom: &str,
    start: u64,
    end: u64,
    summary: Option<&Summary>,
) -> Result<u64, Error> {
    enum Evidence {
        Variant,
        Block,
        HeldAlt,
    }

    let mut bounds = Vec::new();
    for r in &gvcf.records {
        let first = r.pos.max(start);
        let last = r.end.min(end);
        if r.chrom != chrom || first > last {
            continue;
        }
        let mut spans = vec![(first, last)];
        let usable = if call_problem(r).is_none() {
            let (bases, _) = r.bases()?;
            if bases.len() == 1 {
                // One recorded allele, a block or a sequence row, covers
                // only the part of its span with one copy.
                spans = haploid_pieces(chrom, first, last, summary);
            }
            !bases.is_empty()
                && !spans.is_empty()
                && bases
                    .iter()
                    .all(|base| !matches!(base, None | Some("<*>" | "<NON_REF>" | "*")))
        } else {
            false
        };
        if !usable {
            spans = vec![(first, last)];
        }
        let evidence = match (usable, r.is_block()) {
            (true, true) => Evidence::Block,
            (true, false) => Evidence::Variant,
            // A half call containing a real ALT contradicts reference
            // coverage even though it cannot establish full coverage.
            (false, false) if r.has_alt_call().unwrap_or(false) => Evidence::HeldAlt,
            _ => continue,
        };
        // The two-copy part of a one-allele ALT call stays unresolved: there
        // the ALT masks a reference block, as a held call does.
        let mut rest = Vec::new();
        if matches!(evidence, Evidence::Variant) && r.has_alt_call().unwrap_or(false) {
            let mut next = first;
            for &(from, to) in &spans {
                if from > next {
                    rest.push((next, from - 1));
                }
                next = to + 1;
            }
            if next <= last {
                rest.push((next, last));
            }
        }
        for (source, spans) in [
            (evidence as usize, spans),
            (Evidence::HeldAlt as usize, rest),
        ] {
            for (first, last) in spans {
                bounds.push((u128::from(first), source, 1));
                bounds.push((u128::from(last) + 1, source, -1));
            }
        }
    }
    bounds.sort_unstable();
    let mut active = [0_i64; 3];
    let mut total = 0;
    let mut previous = u128::from(start);
    for (position, source, change) in bounds {
        // As in a site query, a held ALT masks a reference block. A
        // separate usable variant can still support a call at that position.
        let [variants, blocks, held_alts] = active;
        if variants > 0 || (blocks > 0 && held_alts == 0) {
            total += position - previous;
        }
        active[source] += change;
        previous = position;
    }
    u64::try_from(total).map_err(|_| Error::other("genotype coverage exceeds the coordinate limit"))
}

/// Below this share of usable bases a coding exon is listed by name.
const EXON_FLOOR: f64 = 90.0;

/// `gene`'s coding exons on `chrom` that touch its span `start`-`end`. Their
/// 2 splice-site bases can lie past the span's edge.
pub fn gene_exons<'a>(
    rows: &'a [Exon],
    gene: &str,
    chrom: &str,
    start: u64,
    end: u64,
) -> Vec<&'a Exon> {
    let gene = text::upper(gene);
    rows.iter()
        .filter(|x| x.gene == gene && x.chrom == chrom && x.last >= start && x.first <= end)
        .collect()
}

/// The coding-exon lines of a gene's answer: the usable share over its
/// coding exons, which the whole-span share hides (an exon is a small part
/// of a gene), and each exon under [`EXON_FLOOR`] or with a 2-base edge (the
/// splice site) that has no usable call.
fn coding_exons(a: &Ask, chrom: &str, start: u64, end: u64, out: &mut String) -> Result<(), Error> {
    let gene = text::upper(a.query);
    let rows = match a.exons {
        None => {
            push(
                out,
                "  coding exons: not measured (no coding-exon table given; owngenome-lookup.sh passes \
                 assets/callability_exons.tsv)",
            );
            return Ok(());
        }
        Some((path, Err(e))) => {
            push(
                out,
                format!(
                    "  coding exons: not measured ({path} cannot be read: {})",
                    e.msg
                ),
            );
            return Ok(());
        }
        Some((path, Ok(rows))) => {
            let mine = gene_exons(rows, &gene, chrom, start, end);
            if mine.is_empty() {
                let base = path.rsplit('/').next().unwrap_or(path);
                push(
                    out,
                    format!(
                        "  coding exons: not measured ({base} has no coding exons of {gene}; it lists \
                         the MANE Select coding exons of the genes step 16b checks)"
                    ),
                );
                return Ok(());
            }
            mine
        }
    };
    let (mut usable, mut total) = (0_u64, 0_u64);
    let mut gaps = Vec::new();
    for x in &rows {
        let len = x.last - x.first + 1;
        let cov = covered(a.gvcf, chrom, x.first, x.last, a.summary)?;
        usable += cov;
        total += len;
        let share = 100.0 * cov as f64 / len as f64;
        let edge = |f: u64, l: u64| covered(a.gvcf, chrom, f, l, a.summary);
        let bare_edge =
            len >= 4 && (edge(x.first, x.first + 1)? == 0 || edge(x.last - 1, x.last)? == 0);
        if share < EXON_FLOOR || bare_edge {
            gaps.push(format!(
                "    - {} {}:{}-{}: {} of {} bases usable ({}%){}",
                x.name,
                contig_name(chrom),
                x.first,
                x.last,
                fmt::int_grouped(i128::from(cov)),
                fmt::int_grouped(i128::from(len)),
                fmt::fixed(share, 1),
                if bare_edge {
                    ", an edge base pair (splice site) has no usable call"
                } else {
                    ""
                }
            ));
        }
    }
    push(
        out,
        format!(
            "  coding exons ({} of the MANE Select transcript, with 2 splice-site bases each side): {} of {} bases have a usable genotype call ({}%)",
            rows.len(),
            fmt::int_grouped(i128::from(usable)),
            fmt::int_grouped(i128::from(total)),
            fmt::fixed(100.0 * usable as f64 / total as f64, 1)
        ),
    );
    if gaps.is_empty() {
        push(
            out,
            "  no coding exon is under 90% usable or has an edge with no usable call",
        );
    } else {
        push(
            out,
            format!(
                "  coding exons under 90% usable, or with an edge that has no usable call ({}):",
                gaps.len()
            ),
        );
        for g in gaps {
            push(out, g);
        }
    }
    Ok(())
}

fn gene(a: &Ask, out: &mut String) -> Result<(), Error> {
    let chrom = norm_chrom(&a.row.chrom);
    let (start, end) = (a.row.start, a.row.end);
    let gene = a.query;
    let source = if a.row.source.is_empty() {
        "gene span"
    } else {
        &a.row.source
    };
    push(
        out,
        format!(
            "== {gene}: {}:{start}-{end} (GRCh38; {source})",
            contig_name(&chrom)
        ),
    );
    if text::upper(gene) == "APOE" {
        push(out, format!("  {}", summary::APOE_WARNING));
    }
    let span = (end + 1)
        .checked_sub(start)
        .filter(|&s| s > 0)
        .ok_or_else(|| Error::other(format!("the gene span {start}-{end} is empty")))?;
    let cov = covered(a.gvcf, &chrom, start, end, a.summary)?;
    push(
        out,
        format!(
            "  gVCF: {} of {} bases of the whole gene span, introns included, have a usable genotype call ({}%)",
            fmt::int_grouped(i128::from(cov)),
            fmt::int_grouped(i128::from(span)),
            fmt::fixed(100.0 * cov as f64 / span as f64, 1)
        ),
    );
    coding_exons(a, &chrom, start, end, out)?;
    let mut listed = 0;
    let mut shown: std::collections::HashSet<(u64, String, String)> =
        std::collections::HashSet::new();
    let inside = |r: &&Rec| r.chrom == chrom && r.end >= start && r.pos <= end;
    if let Some(ann) = a.ann {
        push(out, "  variants called in the gene (annotated VCF):");
        if let Some(note) = older_note(a) {
            push(out, format!("  {note}"));
        }
        let up = text::upper(gene);
        for r in ann.records.iter().filter(inside) {
            if !ann.csq.is_empty() && !r.symbols(&ann.csq).iter().any(|s| text::upper(s) == up) {
                continue;
            }
            let ids = r.ids(&ann.csq).join(",");
            let flag = filter_flag(r);
            let (gt, what) =
                hide_unusable_apoe(a.gvcf, r, ann_genotype(r, a.gvcf, ann, a.summary)?);
            push(
                out,
                format!(
                    "  - {}:{} {}>{} {gt} ({what}; {}; {}{flag})",
                    contig_name(&r.chrom),
                    r.pos,
                    r.ref_,
                    r.alts.join(","),
                    if ids.is_empty() { "no rsID" } else { &ids },
                    depth_text(r)
                ),
            );
            for line in annotation_lines(r, &ann.csq, Some(gene), "      ", a.hide_secondary) {
                push(out, line);
            }
            for alt in r.real_alts() {
                shown.insert(trimmed(r.pos, &r.ref_, alt));
            }
            listed += 1;
        }
        if listed == 0 {
            push(out, "  - no passing variants in the annotated VCF");
        }
        // Step 13 annotates only calls that pass the caller's filter: list the
        // filtered ALT calls apart, so an empty list is not read as reference.
        let mut held = Vec::new();
        for r in a.gvcf.records.iter().filter(inside) {
            if r.is_block() || !filtered(r) || !r.has_alt_call()? {
                continue;
            }
            if r.real_alts()
                .into_iter()
                .any(|alt| !shown.contains(&trimmed(r.pos, &r.ref_, alt)))
            {
                held.push(r);
            }
        }
        if !held.is_empty() {
            push(
                out,
                format!(
                    "  calls that failed the caller's filter ({}; from the gVCF, listed without annotation: step 13 annotates passing calls only; read them as uncertain):",
                    held.len()
                ),
            );
        }
        for r in held {
            let (bases, phased) = r.bases()?;
            let call = listed_call(r, &bases, phased, &chrom, r.pos, a.summary);
            let (gt, label) = hide_unusable_apoe(a.gvcf, r, call);
            push(
                out,
                format!(
                    "  - {}:{} {}>{} {gt} ({label}; filter {}; {})",
                    contig_name(&r.chrom),
                    r.pos,
                    r.ref_,
                    r.real_alts().join(","),
                    r.filter,
                    depth_text(r)
                ),
            );
        }
    } else {
        push(
            out,
            "  variants called in the gene (gVCF; no annotated VCF from step 13, so no consequence, ClinVar or gnomAD):",
        );
        for r in a.gvcf.records.iter().filter(inside) {
            if r.is_block() || !r.has_alt_call()? {
                continue;
            }
            let (bases, phased) = r.bases()?;
            let flag = filter_flag(r);
            let call = listed_call(r, &bases, phased, &chrom, r.pos, a.summary);
            let (gt, label) = hide_unusable_apoe(a.gvcf, r, call);
            push(
                out,
                format!(
                    "  - {}:{} {}>{} {gt} ({label}; {}{flag})",
                    contig_name(&r.chrom),
                    r.pos,
                    r.ref_,
                    r.real_alts().join(","),
                    depth_text(r)
                ),
            );
            listed += 1;
        }
        if listed == 0 {
            push(out, "  - no variants listed in this file");
        }
    }
    if is_mito(&chrom) {
        push(out, format!("  {MITO_NOTE}"));
    }
    push(out, "  in the reports:");
    let genes = BTreeSet::from([gene.to_owned()]);
    for line in summary::lines(a.summary, &genes, &[])? {
        push(out, line);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clinvar_text_is_python_re_sub() {
        assert_eq!(
            clinvar_text("criteria_provided&_multiple_submitters"),
            "criteria provided, multiple submitters"
        );
        assert_eq!(clinvar_text("a , b,c "), "a, b, c");
        assert_eq!(clinvar_text("a, ,b"), "a, , b");
        assert_eq!(clinvar_text(""), "");
    }

    #[test]
    fn a_base_both_alleles_keep_is_not_changed() {
        // A deletion of the first base of a contig is written with the base after it.
        for (ref_, alt, want) in [
            ("AC", "C", [Some(true), None, None]),
            ("ACG", "G", [Some(true), Some(true), None]),
            ("AC", "A", [None, Some(true), None]),
            ("A", "CA", [None, None, None]),
            ("A", "AC", [None, None, None]),
            ("A", "C", [Some(false), None, None]),
            ("AC", "GT", [Some(false), Some(false), None]),
        ] {
            let line = format!("chr7\t1\t.\t{ref_}\t{alt}\t50\tPASS\t.\tGT\t0/1");
            let r = Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap();
            assert_eq!([1, 2, 3].map(|p| change_at(&r, p)), want, "{ref_}>{alt}");
        }
    }

    #[test]
    fn a_genotype_that_failed_its_own_filter_is_not_a_usable_call() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![rec(
                "chr7\t100\t.\tA\tT\t50\tPASS\t.\tGT:DP:GQ:FT\t0/1:30:60:FailAB",
            )],
            chrom_line: String::new(),
        };
        let lines = site_genotype(&g, "7", 100, "A", None).unwrap();
        assert_eq!(
            lines[0],
            "genotype: no usable call (sample genotype failed its filter (FT=FailAB); VCF GT 0/1)"
        );
        assert_eq!(covered(&g, "7", 100, 100, None).unwrap(), 0);
        let r = &g.records[0];
        assert_eq!(filter_flag(r), "");
        // A passing, missing or empty FT changes nothing.
        for ft in ["PASS", ".", ""] {
            let g = Region {
                csq: Csq::default(),
                records: vec![rec(&format!(
                    "chr7\t100\t.\tA\tT\t50\tPASS\t.\tGT:DP:GQ:FT\t0/1:30:60:{ft}"
                ))],
                chrom_line: String::new(),
            };
            let lines = site_genotype(&g, "7", 100, "A", None).unwrap();
            assert!(lines[0].starts_with("genotype: A/T"), "{ft}: {lines:?}");
            assert_eq!(covered(&g, "7", 100, 100, None).unwrap(), 1);
            assert_eq!(filter_flag(&g.records[0]), "");
        }
    }

    /// A complete site answer with an annotated row whose site passed and
    /// whose genotype failed its own filter: neither the genotype line nor
    /// the annotated variant line reads it as a heterozygous call.
    #[test]
    fn a_site_answer_never_prints_an_ft_failed_genotype_as_a_call() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let line =
            |ft: &str| format!("chr7\t100\t.\tA\tT\t50\tPASS\t.\tGT:DP:GQ:FT\t0/1:30:60:{ft}");
        let answer = |ft: &str| {
            let g = Region {
                csq: Csq::default(),
                records: vec![rec(&line(ft))],
                chrom_line: String::new(),
            };
            let ann = Region {
                csq: Csq::default(),
                records: vec![rec(&line(ft))],
                chrom_line: String::new(),
            };
            let row = Row {
                kind: "site",
                chrom: "7".into(),
                start: 100,
                end: 100,
                ref_: "A".into(),
                source: "position".into(),
                rsid: None,
            };
            let mut out = String::new();
            write(
                &Ask {
                    query: "chr7:100",
                    row: &row,
                    gvcf: &g,
                    ann: Some(&ann),
                    summary: None,
                    hide_secondary: false,
                    exons: None,
                    ann_older_than: None,
                },
                &mut out,
            )
            .unwrap();
            out
        };
        let out = answer("FailAB");
        assert!(
            out.contains("genotype: no usable call (sample genotype failed its filter (FT=FailAB); VCF GT 0/1)"),
            "{out}"
        );
        assert!(
            out.contains("variant: chr7:100 A>T VCF GT 0/1 (no usable call: sample genotype failed its filter (FT=FailAB))"),
            "{out}"
        );
        assert!(!out.contains("heterozygous"), "{out}");
        // FT=PASS, `.` or empty supplies no failed-filter evidence.
        for ft in ["PASS", ".", ""] {
            let out = answer(ft);
            assert!(
                out.contains("variant: chr7:100 A>T A/T (heterozygous)\n"),
                "{ft}: {out}"
            );
        }
    }

    /// A complete gene answer, with and without the annotated VCF, whose
    /// variant row passed its site filter and failed its own genotype filter:
    /// neither list reads it as a heterozygous call.
    #[test]
    fn a_gene_answer_never_lists_an_ft_failed_genotype_as_a_call() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let line =
            |ft: &str| format!("chr7\t100\t.\tA\tT\t50\tPASS\t.\tGT:DP:GQ:FT\t0/1:30:60:{ft}");
        let answer = |ft: &str, annotated: bool| {
            let g = Region {
                csq: Csq::default(),
                records: vec![rec(&line(ft))],
                chrom_line: String::new(),
            };
            let ann = Region {
                csq: Csq::default(),
                records: vec![rec(&line(ft))],
                chrom_line: String::new(),
            };
            let row = Row {
                kind: "gene",
                chrom: "7".into(),
                start: 100,
                end: 100,
                ref_: ".".into(),
                source: String::new(),
                rsid: None,
            };
            let mut out = String::new();
            write(
                &Ask {
                    query: "GENE1",
                    row: &row,
                    gvcf: &g,
                    ann: annotated.then_some(&ann),
                    summary: None,
                    hide_secondary: false,
                    exons: None,
                    ann_older_than: None,
                },
                &mut out,
            )
            .unwrap();
            out
        };
        for annotated in [true, false] {
            let out = answer("FailAB", annotated);
            assert!(
                out.contains(
                    "  - chr7:100 A>T VCF GT 0/1 (no usable call: sample genotype failed its filter (FT=FailAB); "
                ),
                "annotated={annotated}: {out}"
            );
            assert!(
                !out.contains("heterozygous"),
                "annotated={annotated}: {out}"
            );
            assert!(!out.contains("A/T"), "annotated={annotated}: {out}");
            assert!(
                out.contains("gVCF: 0 of 1 bases of the whole gene span, introns included, have a usable genotype call"),
                "annotated={annotated}: {out}"
            );
            // FT=PASS, `.` or empty supplies no failed-filter evidence.
            for ft in ["PASS", ".", ""] {
                let out = answer(ft, annotated);
                assert!(
                    out.contains("  - chr7:100 A>T A/T (heterozygous; "),
                    "annotated={annotated} {ft}: {out}"
                );
                assert!(
                    !out.contains("no usable call"),
                    "annotated={annotated} {ft}: {out}"
                );
            }
        }
    }

    #[test]
    fn coverage_is_a_union() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA\t50\tPASS\t.\tGT\t0/1"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT\t0/0"),
                rec("chr7\t106\t.\tC\t<*>\t0\t.\tEND=106\tGT\t./."),
            ],
            chrom_line: String::new(),
        };
        // 100-104 by the deletion, 101-103 again by the block: 5 bases, not 8.
        assert_eq!(covered(&g, "7", 100, 109, None).unwrap(), 5);
    }

    #[test]
    fn one_reference_allele_covers_only_a_one_copy_locus() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let region = |chrom: &str, start: u64| Region {
            csq: Csq::default(),
            records: vec![rec(&format!(
                "{chrom}\t{start}\t.\tA\t<*>\t0\t.\tEND={}\tGT:GQ:MIN_DP\t0:50:25",
                start + 9
            ))],
            chrom_line: String::new(),
        };
        let sex = |sx: &str| -> Summary {
            Ok(pycompat::json::loads(&format!(
                r#"{{"sections":{{"sex_check":{{"state":"ok","data":{{"inferred_sex":"{sx}"}}}}}}}}"#
            ))
            .unwrap())
        };
        let (male, female) = (sex("male"), sex("female"));
        let cov = |chrom: &str, start: u64, summary: &Summary| {
            covered(
                &region(chrom, start),
                chrom.trim_start_matches("chr"),
                start,
                start + 9,
                Some(summary),
            )
            .unwrap()
        };
        // An autosome, PAR1 and a female's X: one recorded copy of two.
        assert_eq!(cov("chr1", 100, &male), 0);
        assert_eq!(cov("chrX", 100_000, &male), 0);
        assert_eq!(cov("chrX", 101_399_700, &female), 0);
        // A male's X outside the PARs has one copy.
        assert_eq!(cov("chrX", 101_399_700, &male), 10);
        // Without a sex-check result one copy is not shown: X outside the
        // PARs counts nothing; chrM has one copy whatever the sex.
        let unknown = |chrom: &str, start: u64| {
            covered(
                &region(chrom, start),
                &crate::query::norm_chrom(chrom),
                start,
                start + 9,
                None,
            )
            .unwrap()
        };
        assert_eq!(unknown("chrX", 101_399_700), 0);
        assert_eq!(unknown("chrM", 1_500), 10);
        // A block from PAR1 into chrX's one-copy part covers only the part
        // after PAR1's end (2,781,479) in a male, not all or nothing.
        let edge = Region {
            csq: Csq::default(),
            records: vec![rec(
                "chrX\t2781470\t.\tA\t<*>\t0\t.\tEND=2781489\tGT:GQ:MIN_DP\t0:50:25",
            )],
            chrom_line: String::new(),
        };
        assert_eq!(
            covered(&edge, "X", 2_781_470, 2_781_489, Some(&male)).unwrap(),
            10
        );
        assert_eq!(
            covered(&edge, "X", 2_781_470, 2_781_489, Some(&female)).unwrap(),
            0
        );
    }

    /// A man's X outside the PARs has one copy, so its exons are covered by a
    /// block with one recorded allele, their edges too. Without a sex the
    /// same block covers nothing.
    #[test]
    fn a_mans_x_exon_is_counted_with_one_recorded_allele() {
        let g = Region {
            csq: Csq::default(),
            records: vec![
                Rec::parse(
                    &"chrX\t101399740\t.\tA\t<*>\t0\t.\tEND=101399779\tGT:GQ:MIN_DP\t0:50:25"
                        .split('\t')
                        .collect::<Vec<_>>(),
                )
                .unwrap(),
            ],
            chrom_line: String::new(),
        };
        let row = Row {
            kind: "gene",
            chrom: "X".into(),
            start: 101_399_700,
            end: 101_399_800,
            ref_: ".".into(),
            source: String::new(),
            rsid: None,
        };
        let exons = Ok(vec![Exon {
            name: "GENEX_1".into(),
            gene: "GENEX".into(),
            chrom: "X".into(),
            first: 101_399_745,
            last: 101_399_774,
        }]);
        let male: Summary = Ok(pycompat::json::loads(
            r#"{"sections":{"sex_check":{"state":"ok","data":{"inferred_sex":"male"}}}}"#,
        )
        .unwrap());
        let said = |summary: Option<&Summary>| {
            let ask = Ask {
                query: "GENEX",
                row: &row,
                gvcf: &g,
                ann: None,
                summary,
                hide_secondary: false,
                exons: Some(("exons.tsv", &exons)),
                ann_older_than: None,
            };
            let mut out = String::new();
            coding_exons(&ask, "X", row.start, row.end, &mut out).unwrap();
            out
        };
        let out = said(Some(&male));
        assert!(out.contains(": 30 of 30 bases have a usable"), "{out}");
        assert!(!out.contains("GENEX_1"), "no gap to name: {out}");
        let out = said(None);
        assert!(out.contains(": 0 of 30 bases have a usable"), "{out}");
    }

    /// A one-allele deletion over PAR1's end (2,781,479) in a male: its
    /// one-copy bases count, and on the PAR bases it masks a reference block,
    /// whichever span is asked for.
    #[test]
    fn a_one_allele_alt_over_the_par_edge_masks_the_par_bases() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let male: Summary = Ok(pycompat::json::loads(
            r#"{"sections":{"sex_check":{"state":"ok","data":{"inferred_sex":"male"}}}}"#,
        )
        .unwrap());
        let del = "chrX\t2781477\t.\tACGTA\tA\t50\tPASS\t.\tGT:GQ:DP\t1:50:30";
        let block = "chrX\t2781477\t.\tA\t<*>\t0\t.\tEND=2781481\tGT:GQ:MIN_DP\t0/0:50:25";
        let snv = "chrX\t2781478\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30";
        let cov = |rows: &[&str], start: u64, end: u64| {
            let g = Region {
                csq: Csq::default(),
                records: rows.iter().map(|l| rec(l)).collect(),
                chrom_line: String::new(),
            };
            covered(&g, "X", start, end, Some(&male)).unwrap()
        };
        assert_eq!(cov(&[block], 2_781_477, 2_781_481), 5);
        assert_eq!(cov(&[del], 2_781_477, 2_781_481), 2);
        for rows in [[block, del], [del, block]] {
            assert_eq!(cov(&rows, 2_781_477, 2_781_481), 2);
            assert_eq!(cov(&rows, 2_781_477, 2_781_479), 0);
            assert_eq!(cov(&rows, 2_781_480, 2_781_481), 2);
        }
        // A separate usable call still supports its own base.
        assert_eq!(cov(&[del, block, snv], 2_781_477, 2_781_481), 3);
    }

    #[test]
    fn one_reference_allele_on_a_sequence_row_follows_the_ploidy_rule() {
        // A variant-only VCF (no blocks), as the lookup falls back to: a row
        // with a real ALT whose GT records one reference allele.
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let row = |chrom: &str, pos: u64| Region {
            csq: Csq::default(),
            records: vec![rec(&format!(
                "{chrom}\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0:30:50"
            ))],
            chrom_line: String::new(),
        };
        let male: Summary = Ok(pycompat::json::loads(
            r#"{"sections":{"sex_check":{"state":"ok","data":{"inferred_sex":"male"}}}}"#,
        )
        .unwrap());
        // An autosome: two copies, one recorded.
        let auto = row("chr7", 100);
        assert_eq!(
            site_genotype(&auto, "7", 100, "A", Some(&male)).unwrap()[0],
            "genotype: A (one allele recorded (ploidy not resolved); REF A, ALT G)"
        );
        assert_eq!(covered(&auto, "7", 100, 100, Some(&male)).unwrap(), 0);
        // A male's X outside the PARs: one copy.
        let x = row("chrX", 101_399_747);
        assert_eq!(
            site_genotype(&x, "X", 101_399_747, "A", Some(&male)).unwrap()[0],
            "genotype: A (hemizygous; REF A, ALT G)"
        );
        assert_eq!(
            covered(&x, "X", 101_399_747, 101_399_747, Some(&male)).unwrap(),
            1
        );
        // The same row with no sex-check result.
        assert_eq!(covered(&x, "X", 101_399_747, 101_399_747, None).unwrap(), 0);
        // Control: a two-allele call on the autosome covers it.
        let two = Region {
            csq: Csq::default(),
            records: vec![rec("chr7\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/0:30:50")],
            chrom_line: String::new(),
        };
        assert_eq!(covered(&two, "7", 100, 100, None).unwrap(), 1);
    }

    #[test]
    fn incomplete_alt_masks_a_reference_block_but_not_a_usable_variant() {
        let rec = |line: &str| Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap();
        let mut g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA\t50\tPASS\t.\tGT:DP:GQ\t1/.:30:50"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
            chrom_line: String::new(),
        };
        assert_eq!(covered(&g, "7", 101, 103, None).unwrap(), 0);
        g.records
            .push(rec("chr7\t102\t.\tG\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"));
        assert_eq!(covered(&g, "7", 101, 103, None).unwrap(), 1);
    }

    #[test]
    fn reversed_intervals_do_not_subtract_from_valid_coverage() {
        let rec = |line: &str| Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP\t0/0:40:28"),
                rec("chr7\t150\t.\tA\t<*>\t0\t.\tEND=121\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
            chrom_line: String::new(),
        };
        assert_eq!(covered(&g, "7", 100, 200, None).unwrap(), 101);
    }

    #[test]
    fn a_site_names_its_strand_and_warns_at_a_palindromic_site() {
        let rec = |line: &str| Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap();
        let region = |lines: &[&str]| Region {
            csq: Csq::default(),
            records: lines.iter().map(|l| rec(l)).collect(),
            chrom_line: String::new(),
        };
        let g = region(&[
            "chr7\t100\t.\tA\tT,<*>\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30",
            "chr7\t200\t.\tC\tT,<*>\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30",
            "chr7\t300\t.\tG\t<*>\t0\t.\tEND=310\tGT:GQ:MIN_DP\t0/0:50:25",
        ]);
        let ann = region(&["chr7\t400\t.\tc\tg\t50\tPASS\t.\tGT\t1/1"]);
        let says = |pos| strand_lines(&g, Some(&ann), "7", pos);
        for pos in [100, 200, 305, 400] {
            assert!(
                says(pos)[0].starts_with("strand: bases are on the GRCh38 forward (+) strand"),
                "{pos}"
            );
        }
        // A>T and C>G are their own complement; C>T and a reference block are not.
        assert!(says(100)[1].starts_with("palindromic site (A/T or C/G)"));
        assert!(says(400)[1].starts_with("palindromic site (A/T or C/G)"));
        assert_eq!(says(200).len(), 1);
        assert_eq!(says(305).len(), 1);
    }

    #[test]
    fn site_and_gene_require_reference_evidence() {
        let rec = |line: &str| Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tA\t<*>\t0\t.\tEND=109\tGT:GQ:MIN_DP\t0/0:1:0"),
                rec("chr7\t110\t.\tA\t<*>\t0\t.\tEND=119\tGT:GQ:MIN_DP\t0/0:19:25"),
                rec("chr7\t120\t.\tA\t<*>\t0\t.\tEND=129\tGT:GQ:DP:MIN_DP\t0/0:50:30:0"),
                rec("chr7\t130\t.\tA\t<*>\t0\t.\tEND=139\tGT:GQ:MIN_DP\t0/.:50:25"),
                rec("chr7\t140\t.\tA\t<*>\t0\t.\tEND=149\tGT:GQ:MIN_DP\t0/0:50:25"),
                rec("chr7\t150\t.\tA\tC,<*>\t0\tRefCall\t.\tGT:GQ:DP\t0/0:50:0"),
            ],
            chrom_line: String::new(),
        };
        let site = |pos| site_genotype(&g, "7", pos, "A", None).unwrap();
        let uncovered = site(105);
        assert_eq!(
            uncovered[0],
            "genotype: no usable call (zero read depth; VCF GT 0/0)"
        );
        assert!(uncovered[1].contains("lowest depth in the block 0, genotype quality 1"));
        assert!(site(115)[0].contains("genotype quality below 20"));
        assert!(site(125)[0].contains("zero read depth"));
        assert!(site(135)[0].contains("A/. (half call"));
        assert!(site(145)[0].contains("A/A (homozygous reference"));
        assert!(site(150)[0].contains("zero read depth"));
        assert_eq!(covered(&g, "7", 100, 109, None).unwrap(), 0);
        assert_eq!(covered(&g, "7", 100, 150, None).unwrap(), 10);
    }

    #[test]
    fn a_fractional_genotype_quality_meets_the_same_floor() {
        // FreeBayes writes GQ as a float, in variant records and in its
        // gVCF reference blocks.
        let rec = |line: &str| Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:4.7"),
                rec("chr7\t110\t.\tA\t<*>\t0\t.\tEND=119\tGT:GQ:MIN_DP\t0/0:3.2:12"),
                rec("chr7\t120\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:20.1"),
                rec("chr7\t130\t.\tA\t<*>\t0\t.\tEND=139\tGT:GQ:MIN_DP\t0/0:20.1:12"),
                rec("chr7\t140\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:nan"),
            ],
            chrom_line: String::new(),
        };
        let site = |pos| site_genotype(&g, "7", pos, "A", None).unwrap();
        assert!(site(100)[0].starts_with("genotype: no usable call (genotype quality below 20"));
        assert!(site(115)[0].starts_with("genotype: no usable call (genotype quality below 20"));
        assert!(!site(120)[0].contains("no usable call"), "{:?}", site(120));
        assert!(!site(135)[0].contains("no usable call"), "{:?}", site(135));
        assert_eq!(covered(&g, "7", 100, 100, None).unwrap(), 0);
        assert_eq!(covered(&g, "7", 110, 119, None).unwrap(), 0);
        assert_eq!(covered(&g, "7", 120, 120, None).unwrap(), 1);
        assert_eq!(covered(&g, "7", 130, 139, None).unwrap(), 10);
        // A GQ that is no finite number is treated as missing, as before.
        assert!(!site(140)[0].contains("no usable call"), "{:?}", site(140));
    }

    #[test]
    fn a_vcf44_leading_phase_indicator_reads_as_the_genotype() {
        let g = Region {
            csq: Csq::default(),
            records: crate::vcf::tests::file_records(
                "leading-phase-report",
                "4.4",
                "chr7\t10\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t/0/1:50:30\n",
            ),
            chrom_line: String::new(),
        };
        assert_eq!(
            site_genotype(&g, "7", 10, "C", None).unwrap()[0],
            "genotype: C/T (heterozygous; REF C, ALT T)"
        );
        assert_eq!(covered(&g, "7", 1, 100, None).unwrap(), 1);
    }

    #[test]
    fn an_rsid_query_names_another_variant_at_its_position() {
        let rec = |line: &str| Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap();
        let gvcf = Region {
            csq: Csq::default(),
            records: vec![rec("chr7\t100\t.\tA\tAT\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50")],
            chrom_line: String::new(),
        };
        let csq = Csq(
            [
                "Allele",
                "Consequence",
                "SYMBOL",
                "Existing_variation",
                "ClinVar_CLNSIG",
            ]
            .map(str::to_owned)
            .to_vec(),
            false,
        );
        let row = Row {
            kind: "site",
            chrom: "7".into(),
            start: 100,
            end: 100,
            ref_: "A".into(),
            source: "a table".into(),
            rsid: None,
        };
        let answer = |line: &str, query: &str| {
            let ann = Region {
                csq: csq.clone(),
                records: vec![rec(line)],
                chrom_line: String::new(),
            };
            let mut out = String::new();
            write(
                &Ask {
                    query,
                    row: &row,
                    gvcf: &gvcf,
                    ann: Some(&ann),
                    summary: None,
                    hide_secondary: false,
                    exons: None,
                    ann_older_than: None,
                },
                &mut out,
            )
            .unwrap();
            out
        };
        // A sample insertion on the anchor base of a queried SNV, known as
        // another rsID: labelled, and its own ID shown.
        let ins =
            "chr7\t100\trs77\tA\tAT\t50\tPASS\tCSQ=T|frameshift_variant|GENEA||Pathogenic\tGT\t0/1";
        let out = answer(ins, "rs5");
        assert!(
            out.contains(
                "this is a different variant at the same position, not rs5 (this record: rs77)"
            ),
            "{out}"
        );
        // Named through Existing_variation only.
        let ins_ev = "chr7\t100\t.\tA\tAT\t50\tPASS\tCSQ=T|frameshift_variant|GENEA|rs77&COSV1|Pathogenic\tGT\t0/1";
        assert!(answer(ins_ev, "rs5").contains("not rs5 (this record: rs77)"));
        // No rsID on the record: matched by position only.
        let bare =
            "chr7\t100\t.\tA\tAT\t50\tPASS\tCSQ=T|frameshift_variant|GENEA||Pathogenic\tGT\t0/1";
        let out = answer(bare, "rs5");
        assert!(out.contains("matched by position only"), "{out}");
        assert!(
            !out.contains("different variant at the same position"),
            "{out}"
        );
        // The record that is the rsID, in either column or case: no line.
        for line in [
            "chr7\t100\trs5\tA\tC\t50\tPASS\tCSQ=C|missense_variant|GENEA||Pathogenic\tGT\t0/1",
            "chr7\t100\t.\tA\tC\t50\tPASS\tCSQ=C|missense_variant|GENEA|rs5|Pathogenic\tGT\t0/1",
        ] {
            let out = answer(line, "RS5");
            assert!(
                !out.contains("different variant") && !out.contains("matched by position"),
                "{out}"
            );
        }
        // A position query makes no claim about an rsID.
        let out = answer(ins, "chr7:100");
        assert!(
            !out.contains("different variant") && !out.contains("matched by position"),
            "{out}"
        );
    }

    /// The list of calls that failed the caller's filter labels them as the
    /// other lists do: a genotype that also failed its own filter (FT) is no
    /// usable call, and a call on chrM has no zygosity.
    #[test]
    fn a_filtered_call_keeps_its_ft_and_mitochondrial_labels() {
        let list = |chrom: &str, line: &str| {
            let records = vec![Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap()];
            let g = Region {
                csq: Csq::default(),
                records,
                chrom_line: String::new(),
            };
            let ann = Region {
                csq: Csq(vec!["SYMBOL".into()], false),
                records: Vec::new(),
                chrom_line: String::new(),
            };
            let row = Row {
                kind: "gene",
                chrom: chrom.into(),
                start: 100,
                end: 300,
                ref_: String::new(),
                source: "position".into(),
                rsid: None,
            };
            let mut out = String::new();
            let ask = Ask {
                query: "GENEA",
                row: &row,
                gvcf: &g,
                ann: Some(&ann),
                ann_older_than: None,
                summary: None,
                hide_secondary: false,
                exons: None,
            };
            write(&ask, &mut out).unwrap();
            out
        };
        let ft = list(
            "chr7",
            "chr7\t200\t.\tA\tT\t10\tLowQual\t.\tGT:GQ:DP:FT\t0/1:30:25:FailAB",
        );
        assert!(
            ft.contains("A>T VCF GT 0/1 (no usable call: sample genotype failed its filter (FT=FailAB); filter LowQual; "),
            "{ft}"
        );
        for gt in ["0/1", "1/1"] {
            let mito = list(
                "chrM",
                &format!("chrM\t200\t.\tA\tG\t10\tLowQual\t.\tGT:GQ:DP\t{gt}:30:25"),
            );
            assert!(mito.contains("(mtDNA call; filter LowQual; "), "{mito}");
            assert!(!mito.contains("zygous;"), "{mito}");
        }
    }

    #[test]
    fn a_filtered_alt_call_is_listed_when_the_annotated_vcf_omits_it() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tG\t<*>\t0\t.\tEND=199\tGT:GQ:MIN_DP\t0/0:50:30"),
                rec("chr7\t200\t.\tG\tA,<*>\t10\tLowQual\t.\tGT:GQ:DP\t0/1:30:25"),
                rec("chr7\t201\t.\tA\t<*>\t0\t.\tEND=300\tGT:GQ:MIN_DP\t0/0:50:30"),
            ],
            chrom_line: String::new(),
        };
        // Step 13 keeps passing calls only: nothing of this sample here.
        let ann = Region {
            csq: Csq(vec!["SYMBOL".into()], false),
            records: Vec::new(),
            chrom_line: String::new(),
        };
        let run = |kind: &'static str, start: u64, end: u64| {
            let row = Row {
                kind,
                chrom: "chr7".into(),
                start,
                end,
                ref_: if kind == "site" {
                    "G".into()
                } else {
                    String::new()
                },
                source: "position".into(),
                rsid: None,
            };
            let mut out = String::new();
            write(
                &Ask {
                    query: "GENEA",
                    row: &row,
                    gvcf: &g,
                    ann: Some(&ann),
                    summary: None,
                    hide_secondary: false,
                    exons: None,
                    ann_older_than: None,
                },
                &mut out,
            )
            .unwrap();
            out
        };
        let gene = run("gene", 100, 300);
        assert!(!gene.contains("no variants listed"), "{gene}");
        assert!(
            gene.contains("  - no passing variants in the annotated VCF\n"),
            "{gene}"
        );
        assert!(
            gene.contains("  calls that failed the caller's filter (1; "),
            "{gene}"
        );
        assert!(
            gene.contains("  - chr7:200 G>A VCF GT 0/1 (no usable call: record failed the caller's filter; filter LowQual; "),
            "{gene}"
        );
        let site = run("site", 200, 200);
        assert!(!site.contains("reference or no-call site"), "{site}");
        assert!(
            site.contains("the ALT call here failed the caller's filter (LowQual)"),
            "{site}"
        );
        // A reference site keeps the reference wording.
        let reference = run("site", 150, 150);
        assert!(
            reference.contains("reference or no-call site"),
            "{reference}"
        );
    }

    #[test]
    fn zygosity_names() {
        assert_eq!(zygosity(&[Some("A"), Some("T")]), "heterozygous");
        assert_eq!(zygosity(&[Some("A"), None]), "half call");
        assert_eq!(zygosity(&[Some("A")]), "hemizygous");
        assert_eq!(zygosity::<&str>(&[None, None]), "no call");
        assert_eq!(zygosity::<&str>(&[]), "no call");
    }

    #[test]
    fn site_genotype_prefers_usable_same_position_alt() {
        let rec = |line: &str| Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t115\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:0:40"),
                rec("chr7\t115\t.\tA\tT\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"),
            ],
            chrom_line: String::new(),
        };
        let site = |region| site_genotype(region, "7", 115, "A", None).unwrap();
        assert_eq!(site(&g)[0], "genotype: A/T (heterozygous; REF A, ALT T)");
        let held_only = Region {
            csq: Csq::default(),
            records: vec![rec("chr7\t115\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:0:40")],
            chrom_line: String::new(),
        };
        assert_eq!(
            site(&held_only)[0],
            "genotype: no usable call (zero read depth; VCF GT 0/1)"
        );
    }

    #[test]
    fn site_genotype_prefers_overlapping_deletion_over_gvcf_ref_block() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
            chrom_line: String::new(),
        };
        let lines = site_genotype(&g, "7", 102, "G", None).unwrap();
        assert_eq!(
            lines[0],
            "genotype: this position lies inside the variant called at chr7:100 ACGTA>A, genotype ACGTA/A (heterozygous)"
        );
    }

    #[test]
    fn site_genotype_labels_haploid_gvcf_ref_block_hemizygous_reference() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chrX\t101399700\t.\tC\t<*>\t0\t.\tEND=101399800\tGT:GQ:MIN_DP\t0:50:25"),
                rec("chr1\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP\t0/0:50:25"),
            ],
            chrom_line: String::new(),
        };
        // One copy of X outside the PARs needs the sex check's male call.
        let male: Summary = Ok(pycompat::json::loads(
            r#"{"sections":{"sex_check":{"state":"ok","data":{"inferred_sex":"male"}}}}"#,
        )
        .unwrap());
        let hap = site_genotype(&g, "X", 101_399_747, "C", Some(&male)).unwrap();
        assert_eq!(
            hap[0],
            "genotype: C (hemizygous reference, inside the reference block chrX:101399700-101399800)"
        );
        let dip = site_genotype(&g, "1", 150, "A", None).unwrap();
        assert_eq!(
            dip[0],
            "genotype: A/A (homozygous reference, inside the reference block chr1:100-200)"
        );
    }

    #[test]
    fn homozygous_lines_say_a_one_copy_deletion_is_not_checked() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            chrom_line: String::new(),
            records: vec![
                rec("chr1\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP\t0/0:50:25"),
                rec("chr1\t300\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:50"),
                rec("chr1\t400\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"),
                rec("chrM\t500\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t1/1:900:50"),
                rec("chrX\t101399700\t.\tC\t<*>\t0\t.\tEND=101399800\tGT:GQ:MIN_DP\t0:50:25"),
            ],
        };
        let caveat = "copy number: not checked; the genotype is read from the small-variant calls \
                      with two copies assumed, and a deletion of one copy would read the same";
        let hom_ref = site_genotype(&g, "1", 150, "A", None).unwrap();
        assert!(hom_ref[0].contains("(homozygous reference"), "{hom_ref:?}");
        assert!(hom_ref[1].starts_with(caveat), "{hom_ref:?}");
        assert!(hom_ref[2].starts_with("evidence: "), "{hom_ref:?}");
        let hom_alt = site_genotype(&g, "1", 300, "C", None).unwrap();
        assert!(hom_alt[0].contains("(homozygous;"), "{hom_alt:?}");
        assert!(hom_alt[1].starts_with(caveat), "{hom_alt:?}");
        let het = site_genotype(&g, "1", 400, "C", None).unwrap();
        assert!(!het.iter().any(|l| l.starts_with("copy number")), "{het:?}");
        let mt = site_genotype(&g, "M", 500, "A", None).unwrap();
        assert!(!mt.iter().any(|l| l.starts_with("copy number")), "{mt:?}");
        let hemi = site_genotype(&g, "X", 101_399_747, "C", None).unwrap();
        // Without a summary the sex is not known: one recorded allele on X
        // reads as unresolved, still with no two-copy caveat.
        assert!(
            hemi[0].contains("(reference, one allele recorded (ploidy not resolved)"),
            "{hemi:?}"
        );
        assert!(
            !hemi.iter().any(|l| l.starts_with("copy number")),
            "{hemi:?}"
        );
        let none = site_genotype(&g, "1", 250, "A", None).unwrap();
        assert!(
            !none.iter().any(|l| l.starts_with("copy number")),
            "{none:?}"
        );
    }

    #[test]
    fn site_genotype_distinguishes_uncalled_and_held_overlapping_alleles() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        // Probe 1a: RefCall 0/0 upstream candidate deletion + passing 0/0 ref block.
        let g_refcall = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA,<*>\t0\tRefCall\t.\tGT:DP:GQ\t0/0:30:40"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
            chrom_line: String::new(),
        };
        let lines = site_genotype(&g_refcall, "7", 102, "G", None).unwrap();
        assert_eq!(
            lines[0],
            "genotype: G/G (homozygous reference, inside the reference block chr7:101-103)"
        );

        // Probe 1b: LowQual ./. upstream candidate deletion + passing 0/0 ref block.
        let g_lowqual = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA,<*>\t0\tLowQual\t.\tGT:DP:GQ\t./.:5:0"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
            chrom_line: String::new(),
        };
        let lines = site_genotype(&g_lowqual, "7", 102, "G", None).unwrap();
        assert_eq!(
            lines[0],
            "genotype: G/G (homozygous reference, inside the reference block chr7:101-103)"
        );

        // A held 0/1 deletion conflicts with the overlapping 0/0 block.
        for filter in ["PASS", "LowQual"] {
            let held = Region {
                csq: Csq::default(),
                records: vec![
                    rec(&format!(
                        "chr7\t100\t.\tACGTA\tA\t10\t{filter}\t.\tGT:DP:GQ\t0/1:10:10"
                    )),
                    rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
                ],
                chrom_line: String::new(),
            };
            let lines = site_genotype(&held, "7", 102, "G", None).unwrap();
            assert_eq!(
                lines[0], "genotype: no usable call (genotype quality below 20; VCF GT 0/1)",
                "{filter}"
            );
            assert_eq!(covered(&held, "7", 100, 105, None).unwrap(), 0, "{filter}");
        }
        assert_eq!(covered(&g_refcall, "7", 100, 105, None).unwrap(), 3);
        assert_eq!(covered(&g_lowqual, "7", 100, 105, None).unwrap(), 3);

        // Passing called variant wins over an earlier filtered called variant.
        let g_pass_over_filt = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA\t10\tLowQual\t.\tGT:DP:GQ\t0/1:10:10"),
                rec("chr7\t100\t.\tACGTA\tAC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
            chrom_line: String::new(),
        };
        let lines = site_genotype(&g_pass_over_filt, "7", 102, "G", None).unwrap();
        assert_eq!(
            lines[0],
            "genotype: this position lies inside the variant called at chr7:100 ACGTA>AC, genotype ACGTA/AC (heterozygous)"
        );
        assert_eq!(covered(&g_pass_over_filt, "7", 100, 105, None).unwrap(), 5);
    }

    #[test]
    fn site_genotype_hemizygous_reference_only_at_biologically_haploid_sites() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let run_site = |chrom: &str, pos: u64, ref_: &str, line: &str, sex: Option<&str>| {
            let g = Region {
                csq: Csq::default(),
                records: vec![rec(line)],
                chrom_line: String::new(),
            };
            let row = Row {
                kind: "site",
                chrom: chrom.into(),
                start: pos,
                end: pos,
                ref_: ref_.into(),
                source: "position".into(),
                rsid: None,
            };
            let summary = sex.map(|sx| {
                Ok(pycompat::json::loads(&format!(
                    r#"{{"sections":{{"sex_check":{{"state":"ok","data":{{"inferred_sex":"{sx}"}}}}}}}}"#
                ))
                .unwrap())
            });
            let mut out = String::new();
            write(
                &Ask {
                    query: "q",
                    row: &row,
                    gvcf: &g,
                    ann: None,
                    ann_older_than: None,
                    summary: summary.as_ref(),
                    hide_secondary: false,
                    exons: None,
                },
                &mut out,
            )
            .unwrap();
            out.lines().nth(1).unwrap().trim().to_owned()
        };

        // Probe 2a: an autosome GT=0 records one reference copy; it does not
        // show that the second copy is reference.
        assert_eq!(
            run_site(
                "chr1",
                150,
                "A",
                "chr1\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP\t0:50:25",
                Some("male"),
            ),
            "genotype: A (reference, one allele recorded (ploidy not resolved), inside the reference block chr1:100-200)"
        );
        // Probe 2b: chrX PAR1 is diploid in a male too.
        assert_eq!(
            run_site(
                "chrX",
                100_100,
                "A",
                "chrX\t100000\t.\tA\t<*>\t0\t.\tEND=100200\tGT:GQ:MIN_DP\t0:50:25",
                Some("male"),
            ),
            "genotype: A (reference, one allele recorded (ploidy not resolved), inside the reference block chrX:100000-100200)"
        );
        // A female has two X chromosomes outside the PARs too.
        assert_eq!(
            run_site(
                "chrX",
                101_399_747,
                "C",
                "chrX\t101399700\t.\tC\t<*>\t0\t.\tEND=101399800\tGT:GQ:MIN_DP\t0:50:25",
                Some("female"),
            ),
            "genotype: C (reference, one allele recorded (ploidy not resolved), inside the reference block chrX:101399700-101399800)"
        );
        // Male sample on non-PAR chrX is hemizygous reference.
        assert_eq!(
            run_site(
                "chrX",
                101_399_747,
                "C",
                "chrX\t101399700\t.\tC\t<*>\t0\t.\tEND=101399800\tGT:GQ:MIN_DP\t0:50:25",
                Some("male"),
            ),
            "genotype: C (hemizygous reference, inside the reference block chrX:101399700-101399800)"
        );
        // Without a summary the sex is not known: one recorded allele on X
        // outside the PARs is not called hemizygous.
        assert_eq!(
            run_site(
                "chrX",
                101_399_747,
                "C",
                "chrX\t101399700\t.\tC\t<*>\t0\t.\tEND=101399800\tGT:GQ:MIN_DP\t0:50:25",
                None,
            ),
            "genotype: C (reference, one allele recorded (ploidy not resolved), inside the reference block chrX:101399700-101399800)"
        );
        // chrM is many copies, not one: a reference call, never hemizygous.
        assert_eq!(
            run_site(
                "chrM",
                1555,
                "A",
                "chrM\t1500\t.\tA\t<*>\t0\t.\tEND=1600\tGT:GQ:MIN_DP\t0:50:25",
                Some("female"),
            ),
            "genotype: A (mtDNA reference call, inside the reference block chrM:1500-1600)"
        );
    }

    #[test]
    fn a_chrm_call_has_no_diploid_words_and_says_what_it_cannot_see() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let region = |line: &str| Region {
            csq: Csq::default(),
            chrom_line: String::new(),
            records: vec![rec(line)],
        };
        // DeepVariant calls chrM diploid, so a block reads 0/0 and a call 0/1 or 1/1.
        let cases = [
            (
                "chrM\t3200\t.\tA\t<*>\t0\t.\tEND=3300\tGT:GQ:MIN_DP\t0/0:50:900",
                "genotype: A/A (mtDNA reference call, inside the reference block chrM:3200-3300)",
            ),
            (
                "chrM\t3243\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:900",
                "genotype: A/G (mtDNA call; REF A, ALT G)",
            ),
            (
                "chrM\t3243\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t1/1:50:900",
                "genotype: G/G (mtDNA call; REF A, ALT G)",
            ),
        ];
        for (line, want) in cases {
            let lines = site_genotype(&region(line), "MT", 3243, "A", None).unwrap();
            assert_eq!(lines[0], want, "{lines:?}");
            assert!(
                lines
                    .iter()
                    .any(|l| l.starts_with("mtDNA: ") && l.contains("heteroplasmy")),
                "{lines:?}"
            );
        }
        // A nuclear call keeps its words and gets no mtDNA line.
        let lines = site_genotype(
            &region("chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30"),
            "1",
            100,
            "A",
            None,
        )
        .unwrap();
        assert_eq!(lines[0], "genotype: A/G (heterozygous; REF A, ALT G)");
        assert!(!lines.iter().any(|l| l.starts_with("mtDNA")), "{lines:?}");
    }

    #[test]
    fn a_failed_same_position_record_does_not_hide_a_usable_spanning_deletion() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        for failed in [
            "chr7\t102\t.\tG\tT,<*>\t0\tRefCall\t.\tGT:DP:GQ\t0/0:15:30",
            "chr7\t102\t.\tG\tT,<*>\t0\tLowQual\t.\tGT:DP:GQ\t./.:15:5",
            // PASS with good depth and quality but no genotype.
            "chr7\t102\t.\tG\tT\t50\tPASS\t.\tGT:DP:GQ\t./.:30:50",
        ] {
            let g = Region {
                csq: Csq::default(),
                records: vec![
                    rec("chr7\t100\t.\tACGTA\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"),
                    rec(failed),
                ],
                chrom_line: String::new(),
            };
            let lines = site_genotype(&g, "7", 102, "G", None).unwrap();
            assert_eq!(
                lines[0],
                "genotype: this position lies inside the variant called at chr7:100 ACGTA>A, genotype ACGTA/A (heterozygous)",
                "{failed}"
            );
        }
        // A usable ALT at the position itself still comes first, and names
        // the deletion over it.
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"),
                rec("chr7\t102\t.\tG\tT\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"),
            ],
            chrom_line: String::new(),
        };
        let lines = site_genotype(&g, "7", 102, "G", None).unwrap();
        assert_eq!(
            lines[0],
            format!(
                "genotype: G/T; this position also lies inside the deletion chr7:100 ACGTA>A, \
                 genotype ACGTA/A (heterozygous). {TOGETHER}"
            )
        );
    }

    /// The sentence that ends a genotype line with a deletion over the site.
    const TOGETHER: &str = "Read these calls together: the genotype at this position may not \
                            show how many copies are left.";

    /// The genotype line at `chrom:pos` when `records` are the calls near it.
    fn line_at(chrom: &str, pos: u64, records: &[&str], summary: Option<&Summary>) -> String {
        let g = Region {
            csq: Csq::default(),
            records: records
                .iter()
                .map(|l| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap())
                .collect(),
            chrom_line: String::new(),
        };
        site_genotype(&g, chrom, pos, "A", summary)
            .unwrap()
            .remove(0)
    }

    fn line_at_1000(records: &[&str]) -> String {
        line_at("1", 1000, records, None)
    }

    const SNV: &str = "chr1\t1000\t.\tA\tG,<*>\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30";
    const DEL: &str = "chr1\t998\t.\tCTAG\tC,<*>\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30";

    /// Whatever the two genotypes are, the line names the deletion with its
    /// own and says neither which copy is missing nor how many.
    #[test]
    fn a_variant_inside_a_deletion_names_the_deletion() {
        for (del, snv, gt, named) in [
            ("0/1", "0/1", "A/G", "CTAG/C (heterozygous)"),
            // A homozygous call needs no second copy: the other is deleted.
            ("0/1", "1/1", "G/G", "CTAG/C (heterozygous)"),
            ("1/1", "0/1", "A/G", "C/C (homozygous)"),
        ] {
            assert_eq!(
                line_at_1000(&[&DEL.replace("0/1", del), &SNV.replace("0/1", snv)]),
                format!(
                    "genotype: {gt}; this position also lies inside the deletion chr1:998 CTAG>C, \
                     genotype {named}. {TOGETHER}"
                )
            );
        }
        // Both alleles of one call delete the position.
        assert_eq!(
            line_at_1000(&[
                "chr1\t998\t.\tCTAG\tC,CT\t50\tPASS\t.\tGT:GQ:DP\t1/2:50:30",
                SNV
            ]),
            format!(
                "genotype: A/G; this position also lies inside the deletion chr1:998 CTAG>C,CT, \
                 genotype C/CT (heterozygous). {TOGETHER}"
            )
        );
        // A symbolic deletion reaches to its END, not to the end of its REF.
        let symbolic = "chr1\t900\t.\tA\t<DEL>\t50\tPASS\tEND=1100\tGT:GQ:DP\t0/1:50:30";
        assert_eq!(
            line_at_1000(&[symbolic, SNV]),
            format!(
                "genotype: A/G; this position also lies inside the deletion chr1:900 A><DEL>, \
                 genotype A/<DEL> (heterozygous). {TOGETHER}"
            )
        );
        // A longer variant that deletes nothing takes no copy away.
        assert_eq!(
            line_at_1000(&[
                "chr1\t999\t.\tTA\tCC\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30",
                SNV
            ]),
            "genotype: A/G; this position also lies inside the variant chr1:999 TA>CC, genotype \
             TA/CC (heterozygous). Read these calls together."
        );
    }

    /// Two deletions over the position: both are named, with a call that
    /// starts there and without one.
    #[test]
    fn two_deletions_over_a_position_are_both_named() {
        let second = "chr1\t999\t.\tTAGC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30";
        assert_eq!(
            line_at_1000(&[DEL, second, SNV]),
            format!(
                "genotype: A/G; this position also lies inside the deletion chr1:998 CTAG>C, \
                 genotype CTAG/C (heterozygous) and inside the deletion chr1:999 TAGC>T, \
                 genotype TAGC/T (heterozygous). {TOGETHER}"
            )
        );
        assert_eq!(
            line_at_1000(&[DEL, second]),
            format!(
                "genotype: this position lies inside the variant called at chr1:998 CTAG>C, \
                 genotype CTAG/C (heterozygous); this position also lies inside the deletion \
                 chr1:999 TAGC>T, genotype TAGC/T (heterozygous). {TOGETHER}"
            )
        );
    }

    /// A male has one copy of X outside the PARs, so no text may speak of
    /// two, or of the one copy as present.
    #[test]
    fn a_male_x_call_inside_a_deletion_counts_no_copies() {
        let male: Summary = Ok(pycompat::json::loads(
            r#"{"sections":{"sex_check":{"state":"ok","data":{"inferred_sex":"male"}}}}"#,
        )
        .unwrap());
        let del = "chrX\t9999998\t.\tCTAG\tC\t50\tPASS\t.\tGT:GQ:DP\t1:50:30";
        let snv = "chrX\t10000000\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t1:50:30";
        for (snv, gt) in [
            (snv.to_owned(), "G"),
            (snv.replace("\t1:50", "\t1/1:50"), "G/G"),
        ] {
            assert_eq!(
                line_at("X", 10_000_000, &[del, &snv], Some(&male)),
                format!(
                    "genotype: {gt}; this position also lies inside the deletion chrX:9999998 \
                     CTAG>C, genotype C (hemizygous). {TOGETHER}"
                )
            );
        }
        // Control: without the deletion the call reads as before.
        assert_eq!(
            line_at("X", 10_000_000, &[snv], Some(&male)),
            "genotype: G (hemizygous; REF A, ALT G)"
        );
    }

    /// Controls: no usable earlier variant changes the base of the call.
    #[test]
    fn a_variant_outside_any_usable_deletion_reads_as_before() {
        let plain = "genotype: A/G (heterozygous; REF A, ALT G)";
        assert_eq!(line_at_1000(&[SNV]), plain);
        for other in [
            // Ends before the position.
            "chr1\t997\t.\tGCT\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30",
            // Failed the caller's filter, or this sample does not carry it.
            "chr1\t998\t.\tCTAG\tC\t5\tLowQual\t.\tGT:GQ:DP\t0/1:50:30",
            "chr1\t998\t.\tCTAG\tC\t50\tPASS\t.\tGT:GQ:DP\t0/0:50:30",
            // REF reaches the position, the carried change does not.
            "chr1\t998\t.\tCTAG\tCAG,C\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30",
            // A symbolic deletion that ends before the position.
            "chr1\t900\t.\tA\t<DEL>\t50\tPASS\tEND=999\tGT:GQ:DP\t0/1:50:30",
            // A reference block.
            "chr1\t900\t.\tA\t<*>\t0\t.\tEND=1100\tGT:GQ:MIN_DP\t0/0:50:30",
        ] {
            assert_eq!(line_at_1000(&[other, SNV]), plain, "{other}");
        }
    }

    #[test]
    fn site_genotype_holds_a_multi_base_block_without_min_dp_or_gq() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let run_site = |pos: u64, line: &str| {
            let g = Region {
                csq: Csq::default(),
                records: vec![rec(line)],
                chrom_line: String::new(),
            };
            let row = Row {
                kind: "site",
                chrom: "chr1".into(),
                start: pos,
                end: pos,
                ref_: "A".into(),
                source: "position".into(),
                rsid: None,
            };
            let mut out = String::new();
            write(
                &Ask {
                    query: "q",
                    row: &row,
                    gvcf: &g,
                    ann: None,
                    summary: None,
                    exons: None,
                    hide_secondary: false,
                    ann_older_than: None,
                },
                &mut out,
            )
            .unwrap();
            out.lines().nth(1).unwrap().trim().to_owned()
        };

        // A block-level DP is not the depth at an interior base.
        assert_eq!(
            run_site(150, "chr1\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT:DP\t0/0:30"),
            "genotype: no usable call (depth not verified at this base: the block has no MIN_DP or GQ; VCF GT 0/0)"
        );
        assert_eq!(
            run_site(150, "chr1\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT\t0/0"),
            "genotype: no usable call (depth not verified at this base: the block has no MIN_DP or GQ; VCF GT 0/0)"
        );
        // The block's GQ is its minimum over the block, so it still bounds the base.
        assert_eq!(
            run_site(
                150,
                "chr1\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT:GQ:DP\t0/0:30:30"
            ),
            "genotype: A/A (homozygous reference, inside the reference block chr1:100-200)"
        );
        // A single-base reference record's DP is the depth at that base.
        assert_eq!(
            run_site(150, "chr1\t150\t.\tA\t.\t0\tRefCall\t.\tGT:DP\t0/0:30"),
            "genotype: no usable call (record failed the caller's filter; VCF GT 0/0)"
        );
        assert_eq!(
            run_site(150, "chr1\t150\t.\tA\t<*>\t0\t.\tEND=150\tGT:DP\t0/0:30"),
            "genotype: A/A (homozygous reference, inside the reference block chr1:150-150)"
        );
        // Unchanged: a block with MIN_DP and no GQ.
        assert_eq!(
            run_site(
                150,
                "chr1\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT:MIN_DP\t0/0:25"
            ),
            "genotype: A/A (homozygous reference, inside the reference block chr1:100-200)"
        );
    }

    #[test]
    fn site_genotype_keeps_a_multi_base_block_with_a_fractional_gq_and_no_min_dp() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let run_site = |pos: u64, line: &str| {
            let g = Region {
                csq: Csq::default(),
                records: vec![rec(line)],
                chrom_line: String::new(),
            };
            let row = Row {
                kind: "site",
                chrom: "chr1".into(),
                start: pos,
                end: pos,
                ref_: "A".into(),
                source: "position".into(),
                rsid: None,
            };
            let mut out = String::new();
            write(
                &Ask {
                    query: "q",
                    row: &row,
                    gvcf: &g,
                    ann: None,
                    summary: None,
                    exons: None,
                    hide_secondary: false,
                    ann_older_than: None,
                },
                &mut out,
            )
            .unwrap();
            out.lines().nth(1).unwrap().trim().to_owned()
        };

        // A fractional block GQ bounds the base as an integer one does.
        assert_eq!(
            run_site(
                150,
                "chr1\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT:GQ:DP\t0/0:30.5:30"
            ),
            "genotype: A/A (homozygous reference, inside the reference block chr1:100-200)"
        );
        // A GQ that is not a finite number bounds nothing.
        assert_eq!(
            run_site(
                150,
                "chr1\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT:GQ:DP\t0/0:nan:30"
            ),
            "genotype: no usable call (depth not verified at this base: the block has no MIN_DP or GQ; VCF GT 0/0)"
        );
    }

    #[test]
    fn a_vcf45_len_block_covers_every_base_it_counts() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![rec(
                "chr7\t100\t.\tA\t<*>\t0\t.\t.\tGT:LEN:GQ:DP\t0/0:101:50:25",
            )],
            chrom_line: String::new(),
        };
        let site = |pos| site_genotype(&g, "7", pos, "A", None).unwrap();
        assert!(
            site(100)[0].contains("A/A (homozygous reference"),
            "{:?}",
            site(100)
        );
        assert_eq!(
            site(200)[0],
            "genotype: A/A (homozygous reference, inside the reference block chr7:100-200)"
        );
        assert_eq!(
            site(201)[0],
            "genotype: no call (no gVCF record covers this position)"
        );
        assert_eq!(covered(&g, "7", 100, 300, None).unwrap(), 101);
    }

    #[test]
    fn split_multiallelic_rows_print_the_original_call_not_a_reference_copy() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let region = |lines: &[&str]| Region {
            csq: Csq::default(),
            records: lines.iter().map(|l| rec(l)).collect(),
            chrom_line: String::new(),
        };
        let answer = |kind: &'static str, pos: u64, gvcf: &Region, ann: &Region| {
            let row = Row {
                kind,
                chrom: "chr7".into(),
                start: if kind == "site" { pos } else { 1 },
                end: if kind == "site" { pos } else { 200 },
                ref_: ".".into(),
                source: "test".into(),
                rsid: None,
            };
            let mut out = String::new();
            write(
                &Ask {
                    query: "q",
                    row: &row,
                    gvcf,
                    ann: Some(ann),
                    summary: None,
                    hide_secondary: false,
                    exons: None,
                    ann_older_than: None,
                },
                &mut out,
            )
            .unwrap();
            out
        };
        // The line of the annotated record `head` (such as "chr7:100 A>C "),
        // in a site answer at `pos` and in a gene answer.
        let lines = |pos: u64, head: &str, gvcf: &Region, ann: &Region| {
            ["site", "gene"].map(|kind| {
                let out = answer(kind, pos, gvcf, ann);
                let hits: Vec<&str> = out.lines().filter(|l| l.contains(head)).collect();
                assert_eq!(hits.len(), 1, "{kind} {head}:\n{out}");
                hits[0].to_owned()
            })
        };
        let unknown = "carried (the other copy is not known";

        // The call is A>C,G with GT 1/2: both copies carry an ALT. Step 13
        // splits it into A>C 1/0 and A>G 0/1, where 0 stands for the other
        // ALT, not for REF.
        let gvcf = region(&["chr7\t100\t.\tA\tC,G,<*>\t50\tPASS\t.\tGT:DP:GQ\t1/2:30:50"]);
        let ann = region(&[
            "chr7\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t1/0:30:50",
            "chr7\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50",
        ]);
        for head in ["chr7:100 A>C ", "chr7:100 A>G "] {
            for line in lines(100, head, &gvcf, &ann) {
                assert!(
                    line.contains(" C/G (two different ALT alleles, no REF copy; genotype of the original call chr7:100 A>C,G"),
                    "{line}"
                );
            }
        }

        // bcftools norm -f left-aligns each split record on its own, so a
        // 1/2 call AA>A,CA at chr7:5 can become CA>C 1/0 at chr7:2 and
        // A>C 0/1 at chr7:5. The deletion has no record at its position
        // in the genotype file: it prints only what it carries.
        let gvcf = region(&["chr7\t5\t.\tAA\tA,CA,<*>\t50\tPASS\t.\tGT:DP:GQ\t1/2:30:50"]);
        let ann = region(&[
            "chr7\t2\t.\tCA\tC\t50\tPASS\t.\tGT:DP:GQ\t1/0:30:50",
            "chr7\t5\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50",
        ]);
        for line in lines(2, "chr7:2 CA>C ", &gvcf, &ann) {
            assert!(line.contains(&format!(" C {unknown}")), "{line}");
            assert!(!line.contains("CA/C") && !line.contains("C/CA"), "{line}");
        }
        // The SNV half matches the call's CA allele once the shared last
        // base is trimmed: it prints the original call.
        for line in lines(5, "chr7:5 A>C ", &gvcf, &ann) {
            assert!(
                line.contains(" A/CA (two different ALT alleles, no REF copy; genotype of the original call chr7:5 AA>A,CA"),
                "{line}"
            );
        }

        // A multiallelic call at the same position that does not hold the
        // record's ALT is not its source.
        let gvcf = region(&["chr7\t100\t.\tA\tC,G,<*>\t50\tPASS\t.\tGT:DP:GQ\t1/2:30:50"]);
        let ann = region(&["chr7\t100\t.\tA\tT\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"]);
        for line in lines(100, "chr7:100 A>T ", &gvcf, &ann) {
            assert!(line.contains(&format!(" T {unknown}")), "{line}");
            assert!(!line.contains("C/G") && !line.contains("A/T"), "{line}");
        }

        // A source whose genotype does not split into the record's (1/1
        // gives A>C 1/1, not 0/1) is not the record's call: an annotation
        // from an earlier run, say. Its genotype is not printed.
        let gvcf = region(&["chr7\t100\t.\tA\tC,G,<*>\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:50"]);
        let ann = region(&["chr7\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"]);
        for line in lines(100, "chr7:100 A>C ", &gvcf, &ann) {
            assert!(line.contains(&format!(" C {unknown}")), "{line}");
            assert!(line.contains("does not split into this record's"), "{line}");
            assert!(!line.contains("C/C") && !line.contains("A/C"), "{line}");
        }

        // A phased genotype keeps its order through the split (VCF 4.3
        // section 1.6.2): 1|2 splits into A>C 1|0 and A>G 0|1. A record
        // A>C 0|1 has the C on the other haplotype, so 1|2 is not proven
        // to be its source and its genotype is not printed.
        let gvcf = region(&["chr7\t100\t.\tA\tC,G,<*>\t50\tPASS\t.\tGT:DP:GQ\t1|2:30:50"]);
        let ann = region(&["chr7\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t0|1:30:50"]);
        for line in lines(100, "chr7:100 A>C ", &gvcf, &ann) {
            assert!(line.contains(&format!(" C {unknown}")), "{line}");
            assert!(line.contains("does not split into this record's"), "{line}");
            assert!(!line.contains("C|G") && !line.contains("A|C"), "{line}");
        }
        // The same call split in its own order prints it.
        let ann = region(&["chr7\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t1|0:30:50"]);
        for line in lines(100, "chr7:100 A>C ", &gvcf, &ann) {
            assert!(
                line.contains(" C|G (two different ALT alleles, no REF copy; genotype of the original call chr7:100 A>C,G"),
                "{line}"
            );
        }
        // A one-ALT call 0|1 is not the source of a record 1|0: the record
        // does not print the phase of either.
        let gvcf = region(&["chr7\t100\t.\tA\tC,<*>\t50\tPASS\t.\tGT:DP:GQ\t0|1:30:50"]);
        let ann = region(&["chr7\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t1|0:30:50"]);
        for line in lines(100, "chr7:100 A>C ", &gvcf, &ann) {
            assert!(line.contains(&format!(" C {unknown}")), "{line}");
            assert!(line.contains("has another genotype"), "{line}");
            assert!(!line.contains("C|A") && !line.contains("A|C"), "{line}");
        }
        // With the same phased genotype, the record is the call.
        let ann = region(&["chr7\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t0|1:30:50"]);
        for line in lines(100, "chr7:100 A>C ", &gvcf, &ann) {
            assert!(line.contains(" A|C ("), "{line}");
        }

        // A source call without a usable genotype is not printed.
        let gvcf = region(&["chr7\t100\t.\tA\tC,G,<*>\t50\tPASS\t.\tGT:DP:GQ\t1/2:30:10"]);
        let ann = region(&["chr7\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t1/0:30:50"]);
        for line in lines(100, "chr7:100 A>C ", &gvcf, &ann) {
            assert!(line.contains(&format!(" C {unknown}")), "{line}");
            assert!(!line.contains("C/G") && !line.contains("C/A"), "{line}");
        }

        // Without the original call, the split rows name the ALT they carry
        // and print no REF copy.
        let gvcf = region(&[]);
        let ann = region(&[
            "chr7\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t1/0:30:50",
            "chr7\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50",
        ]);
        for (head, alt) in [("chr7:100 A>C ", "C"), ("chr7:100 A>G ", "G")] {
            for line in lines(100, head, &gvcf, &ann) {
                assert!(line.contains(&format!(" {alt} {unknown}")), "{line}");
            }
        }

        // A one-ALT call whose genotype is not the record's (a reference
        // call here) is not proven to be its source: the record may be the
        // shifted half of a call outside the span.
        let refcall = region(&["chr7\t2\t.\tCA\tC,<*>\t0\tPASS\t.\tGT:DP:GQ\t0/0:30:50"]);
        let ann = region(&["chr7\t2\t.\tCA\tC\t50\tPASS\t.\tGT:DP:GQ\t1/0:30:50"]);
        for line in lines(2, "chr7:2 CA>C ", &refcall, &ann) {
            assert!(line.contains(&format!(" C {unknown}")), "{line}");
            assert!(!line.contains("C/CA"), "{line}");
        }

        // Two records of the annotated VCF with the same REF>ALT: one may
        // have moved from a call outside the span, so neither prints a REF
        // copy, even with a one-ALT call of the same genotype here.
        let local = region(&["chr7\t2\t.\tCA\tC,<*>\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"]);
        let ann = region(&[
            "chr7\t2\t.\tCA\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50",
            "chr7\t2\t.\tCA\tC\t50\tPASS\t.\tGT:DP:GQ\t1/0:30:50",
        ]);
        for kind in ["site", "gene"] {
            let out = answer(kind, 2, &local, &ann);
            let rows: Vec<&str> = out.lines().filter(|l| l.contains("chr7:2 CA>C ")).collect();
            assert_eq!(rows.len(), 2, "{kind}:\n{out}");
            for line in rows {
                assert!(line.contains(&format!(" C {unknown}")), "{line}");
                assert!(
                    line.contains("2 records of the annotated VCF hold this REF and ALT"),
                    "{line}"
                );
            }
        }

        // A single-ALT het keeps its own genotype.
        let single = region(&["chr7\t100\t.\tA\tC,<*>\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"]);
        let ann = region(&["chr7\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"]);
        for line in lines(100, "chr7:100 A>C ", &single, &ann) {
            assert!(line.contains(" A/C (heterozygous"), "{line}");
        }
        // The same one-ALT call without a usable genotype (GQ 5, or no
        // reads) is not printed as the record's: the site result says "no
        // usable call", and a gene answer has no other line to say so.
        for (gt, problem) in [
            ("0/1:30:5", "genotype quality below 20"),
            ("0/1:0:50", "zero read depth"),
            ("0|1:30:5", "genotype quality below 20"),
        ] {
            let failed = region(&[&format!(
                "chr7\t100\t.\tA\tC,<*>\t50\tPASS\t.\tGT:DP:GQ\t{gt}"
            )]);
            let ann = region(&[&format!("chr7\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t{gt}")]);
            for line in lines(100, "chr7:100 A>C ", &failed, &ann) {
                assert!(line.contains(&format!(" C {unknown}")), "{line}");
                assert!(
                    line.contains(&format!("has no usable genotype ({problem})")),
                    "{line}"
                );
                assert!(!line.contains("A/C") && !line.contains("A|C"), "{line}");
            }
        }
        let lines = site_genotype(&single, "7", 100, "A", None).unwrap();
        assert_eq!(lines[0], "genotype: A/C (heterozygous; REF A, ALT C)");
    }

    #[test]
    fn ann_genotype_never_prints_homozygous_on_unusable_1_1_call() {
        let reg = |rows: &[&str]| Region {
            csq: Csq(Vec::new(), false),
            records: rows
                .iter()
                .map(|l| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap())
                .collect(),
            chrom_line: String::new(),
        };
        let gvcf = reg(&["chr7\t100\t.\tA\tT,<*>\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:5"]);
        let ann = reg(&["chr7\t100\t.\tA\tT\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:5"]);
        let (gt, label) = ann_genotype(&ann.records[0], &gvcf, &ann, None).unwrap();
        assert!(
            !label.contains("homozygous"),
            "low-GQ 1/1 must not say homozygous: {gt} ({label})"
        );
        assert!(label.contains("no usable call"), "{gt} ({label})");

        let gvcf0 = reg(&["chr7\t100\t.\tA\tT,<*>\t50\tPASS\t.\tGT:DP:GQ\t1/1:0:50"]);
        let ann0 = reg(&["chr7\t100\t.\tA\tT\t50\tPASS\t.\tGT:DP:GQ\t1/1:0:50"]);
        let (gt0, label0) = ann_genotype(&ann0.records[0], &gvcf0, &ann0, None).unwrap();
        assert!(
            !label0.contains("homozygous"),
            "zero-DP 1/1 must not say homozygous: {gt0} ({label0})"
        );
        assert!(label0.contains("no usable call"), "{gt0} ({label0})");
    }

    #[test]
    fn call_problem_enforces_depth_floor_when_gq_absent_and_depth_present() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let low_block = rec("chr7\t100\t.\tA\t<*>\t.\tPASS\tEND=100\tGT:MIN_DP\t0/0:2");
        assert!(
            call_problem(&low_block).is_some(),
            "MIN_DP=2 without GQ must be flagged"
        );
        let low_site = rec("chr7\t100\t.\tA\tG\t.\tPASS\t.\tGT:DP\t0/1:5");
        assert!(
            call_problem(&low_site).is_some(),
            "DP=5 without GQ must be flagged"
        );
        let ok_site = rec("chr7\t100\t.\tA\tG\t.\tPASS\t.\tGT:DP\t0/1:10");
        assert!(
            call_problem(&ok_site).is_none(),
            "DP=10 without GQ should pass"
        );
        let gt_only = rec("chr7\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1");
        assert!(
            call_problem(&gt_only).is_none(),
            "GT-only imported file should still pass"
        );
    }

    #[test]
    fn filtered_alt_at_same_pos_not_hidden_by_different_passing_alt() {
        let reg = |rows: &[&str]| Region {
            csq: Csq(Vec::new(), false),
            records: rows
                .iter()
                .map(|l| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap())
                .collect(),
            chrom_line: String::new(),
        };
        let gvcf = reg(&[
            "chr7\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50",
            "chr7\t100\t.\tA\tG\t10\tLowQual\t.\tGT:DP:GQ\t0/1:20:30",
            "chr7\t100\t.\tA\tT\t10\tLowQual\t.\tGT:DP:GQ\t1/1:0:5",
        ]);
        let ann = reg(&["chr7\t100\t.\tA\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"]);
        let run = |kind: &'static str, start: u64, end: u64| {
            let row = Row {
                kind,
                chrom: "chr7".into(),
                start,
                end,
                ref_: if kind == "site" {
                    "A".into()
                } else {
                    String::new()
                },
                source: "position".into(),
                rsid: None,
            };
            let mut out = String::new();
            write(
                &Ask {
                    query: "DEMO",
                    row: &row,
                    gvcf: &gvcf,
                    ann: Some(&ann),
                    summary: None,
                    hide_secondary: false,
                    exons: None,
                    ann_older_than: None,
                },
                &mut out,
            )
            .unwrap();
            out
        };
        let site_txt = run("site", 100, 100);
        assert!(
            site_txt.contains("LowQual") && site_txt.contains("A>G"),
            "site report must not hide filtered ALT beside passing ALT:\n{site_txt}"
        );
        for line in [
            "A>G VCF GT 0/1 (no usable call: record failed the caller's filter; filter LowQual",
            "A>T VCF GT 1/1 (no usable call: zero read depth; filter LowQual",
        ] {
            assert!(site_txt.contains(line), "{line}:\n{site_txt}");
        }
        assert!(!site_txt.contains("T/T (homozygous"), "{site_txt}");
        let gene_txt = run("gene", 50, 150);
        assert!(
            gene_txt.contains("LowQual") && gene_txt.contains("A>G"),
            "gene report must not dedup filtered ALT by (pos, ref) alone:\n{gene_txt}"
        );
    }
}
