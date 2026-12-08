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

/// What one region's answer reads.
pub struct Ask<'a> {
    /// The query as given.
    pub query: &'a str,
    pub row: &'a Row,
    pub gvcf: &'a Region,
    pub ann: Option<&'a Region>,
    pub summary: Option<&'a Summary>,
    pub hide_secondary: bool,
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

/// Evidence that prevents a genotype from being used as a call. A missing
/// depth or quality field is common in imported genotype files.
fn call_problem(r: &Rec) -> Option<&'static str> {
    let value = |key| r.fmt(key).and_then(|v| v.parse::<i64>().ok());
    let depth = if r.is_block() {
        value("MIN_DP").or_else(|| value("DP"))
    } else {
        value("DP")
    };
    if depth == Some(0) {
        Some("zero read depth")
    } else if value("GQ").is_some_and(|gq| gq < 20) {
        Some("genotype quality below 20")
    } else if filtered(r) {
        Some("record failed the caller's filter")
    } else {
        None
    }
}

/// True when a `GT=0` reference block at `chrom:pos` is biologically haploid:
/// mitochondrial contigs always, and non-PAR chrX/chrY unless the sample is known
/// to be female. Autosomes and PAR regions are diploid.
fn biologically_haploid(chrom: &str, pos: u64, summary: Option<&Summary>) -> bool {
    if !og_io::one_copy(chrom.as_bytes(), pos) {
        return false;
    }
    let c = chrom.strip_prefix("chr").unwrap_or(chrom);
    if matches!(c, "M" | "MT") {
        return true;
    }
    !matches!(summary::inferred_sex(summary), Some("female"))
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
    if cover.is_empty() {
        return Ok(vec![
            "genotype: no call (no gVCF record covers this position)".into(),
        ]);
    }
    let has_alt = |r: &&Rec| r.has_alt_call().unwrap_or(false);
    let usable_alt = |r: &&Rec| has_alt(r) && call_problem(r).is_none();
    let r = cover
        .iter()
        .find(|r| r.pos == pos && !r.is_block() && usable_alt(r))
        .or_else(|| cover.iter().find(|r| r.pos == pos && !r.is_block()))
        .or_else(|| cover.iter().find(|r| !r.is_block() && usable_alt(r)))
        // A held spanning ALT conflicts with an overlapping reference block.
        .or_else(|| cover.iter().find(|r| !r.is_block() && has_alt(r)))
        .or_else(|| {
            cover
                .iter()
                .find(|r| r.is_block() && call_problem(r).is_none())
        })
        .or_else(|| cover.iter().find(|r| r.is_block()))
        .unwrap_or(&cover[0]);
    let (bases, phased) = r.bases()?;
    let mut lines = Vec::new();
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
                if idx.len() == 1 && biologically_haploid(chrom, pos, summary) {
                    "hemizygous reference"
                } else {
                    "homozygous reference"
                }
            } else {
                let marks: Vec<Option<u8>> = idx.iter().map(|i| is_ref(i).then_some(0)).collect();
                zygosity(&marks)
            };
            lines.push(format!(
                "genotype: {gt} ({what}, inside the reference block {at})"
            ));
        }
    } else if r.pos != pos {
        lines.push(format!(
            "genotype: this position lies inside the variant called at {}:{} {}>{}, genotype {} ({})",
            contig_name(&r.chrom),
            r.pos,
            r.ref_,
            r.real_alts().join(","),
            fmt_gt(&bases, phased),
            zygosity(&bases)
        ));
    } else {
        let alts = r.real_alts().join(",");
        lines.push(format!(
            "genotype: {} ({}; REF {}, ALT {})",
            fmt_gt(&bases, phased),
            zygosity(&bases),
            r.ref_,
            if alts.is_empty() { "." } else { &alts }
        ));
    }
    lines.push(format!("evidence: {}", depth_text(r)));
    if filtered(r) {
        lines.push(format!(
            "filter: {} (the caller did not pass this call; read it as uncertain)",
            r.filter
        ));
    }
    Ok(lines)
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

fn annotation_lines(
    r: &Rec,
    fields: &Csq,
    gene: Option<&str>,
    indent: &str,
    hide_secondary: bool,
) -> Vec<String> {
    use og_summary::secondary_findings::hides;

    let entries = r.csq(fields);
    let hide_clinvar = hide_secondary
        && (gene.is_some_and(hides)
            || ["PGP_GENE", "GENEINFO"]
                .iter()
                .any(|key| r.info_str(key).is_some_and(hides))
            || entries.iter().any(|e| hides(e.get("SYMBOL"))));
    let e = pick(entries, gene);
    let mut out = Vec::new();
    let get = |k: &str| e.as_ref().map_or("", |e| e.get(k));
    let sym = get("SYMBOL");
    if !sym.is_empty() {
        out.push(format!("{indent}gene: {sym}"));
    }
    for (k, label) in CSQ_SHOW {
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
fn ann_genotype(r: &Rec, gvcf: &Region, ann: &Region) -> Result<(String, String), Error> {
    let (bases, phased) = r.bases()?;
    let own = (fmt_gt(&bases, phased), zygosity(&bases).to_owned());
    let (idx, idx_phased) = r.gt()?;
    let [alt] = r.alts.as_slice() else {
        // Not a split record: its genotype indexes its own ALTs.
        return Ok(own);
    };
    if !idx.contains(&Some(0)) || r.real_alts().is_empty() {
        return Ok(own);
    }
    let key = trimmed(r.pos, &r.ref_, alt);
    let twins = ann
        .records
        .iter()
        .filter(|o| o.chrom == r.chrom)
        .filter(|o| matches!(o.alts.as_slice(), [a] if trimmed(o.pos, &o.ref_, a) == key))
        .count();
    let (sources, failed): (Vec<(&Rec, i128)>, Vec<(&Rec, i128)>) =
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
                None if same_gt(&gidx, gphased, &idx, idx_phased) => return Ok(own),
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
                        zygosity(&gbases)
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
                    problem.unwrap_or("the genotype does not hold it")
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
    for line in site_genotype(a.gvcf, &chrom, pos, &a.row.ref_, a.summary)? {
        push(out, format!("  {line}"));
    }
    let mut genes = BTreeSet::new();
    let mut rsid = is_rsid(a.query).then(|| a.query.to_ascii_lowercase());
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
            if recs.is_empty() {
                push(
                    out,
                    "  annotation: no variant of this sample here in the annotated VCF (it holds only the \
                     sample's variant calls); ClinVar and gnomAD are not read for a reference or no-call site",
                );
            }
            for r in recs {
                let (gt, what) = ann_genotype(r, a.gvcf, ann)?;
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
                for line in annotation_lines(r, &ann.csq, None, "    ", a.hide_secondary) {
                    push(out, line);
                }
                genes.extend(r.symbols(&ann.csq));
                if rsid.is_none() {
                    rsid = r
                        .ids(&ann.csq)
                        .iter()
                        .map(|i| text::lower(i))
                        .find(|i| i.starts_with("rs"));
                }
            }
        }
    }
    push(out, "  in the reports:");
    for line in summary::lines(a.summary, &genes, rsid.as_deref())? {
        push(out, line);
    }
    Ok(())
}

/// Count intervals covered by a usable variant or an uncontradicted reference block.
fn covered(gvcf: &Region, chrom: &str, start: u64, end: u64) -> Result<u64, Error> {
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
        let usable = if call_problem(r).is_none() {
            let (bases, _) = r.bases()?;
            !bases.is_empty()
                && bases
                    .iter()
                    .all(|base| !matches!(base, None | Some("<*>" | "<NON_REF>" | "*")))
        } else {
            false
        };
        let evidence = match (usable, r.is_block()) {
            (true, true) => Evidence::Block,
            (true, false) => Evidence::Variant,
            // A half call containing a real ALT contradicts reference
            // coverage even though it cannot establish full coverage.
            (false, false) if r.has_alt_call().unwrap_or(false) => Evidence::HeldAlt,
            _ => continue,
        };
        let after_last = u128::from(last) + 1;
        let source = evidence as usize;
        bounds.push((u128::from(first), source, 1));
        bounds.push((after_last, source, -1));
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
    let span = (end + 1)
        .checked_sub(start)
        .filter(|&s| s > 0)
        .ok_or_else(|| Error::other(format!("the gene span {start}-{end} is empty")))?;
    let cov = covered(a.gvcf, &chrom, start, end)?;
    push(
        out,
        format!(
            "  gVCF: {} of {} bases have a usable genotype call ({}%)",
            fmt::int_grouped(i128::from(cov)),
            fmt::int_grouped(i128::from(span)),
            fmt::fixed(100.0 * cov as f64 / span as f64, 1)
        ),
    );
    let mut listed = 0;
    let inside = |r: &&Rec| r.chrom == chrom && r.end >= start && r.pos <= end;
    if let Some(ann) = a.ann {
        push(out, "  variants called in the gene (annotated VCF):");
        let up = text::upper(gene);
        for r in ann.records.iter().filter(inside) {
            if !ann.csq.is_empty() && !r.symbols(&ann.csq).iter().any(|s| text::upper(s) == up) {
                continue;
            }
            let ids = r.ids(&ann.csq).join(",");
            let flag = if filtered(r) {
                format!(", filter {}", r.filter)
            } else {
                String::new()
            };
            let (gt, what) = ann_genotype(r, a.gvcf, ann)?;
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
            listed += 1;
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
            let flag = if filtered(r) {
                format!(", filter {}", r.filter)
            } else {
                String::new()
            };
            push(
                out,
                format!(
                    "  - {}:{} {}>{} {} ({}; {}{flag})",
                    contig_name(&r.chrom),
                    r.pos,
                    r.ref_,
                    r.real_alts().join(","),
                    fmt_gt(&bases, phased),
                    zygosity(&bases),
                    depth_text(r)
                ),
            );
            listed += 1;
        }
    }
    if listed == 0 {
        push(out, "  - no variants listed in this file");
    }
    push(out, "  in the reports:");
    let genes = BTreeSet::from([gene.to_owned()]);
    for line in summary::lines(a.summary, &genes, None)? {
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
    fn coverage_is_a_union() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let g = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA\t50\tPASS\t.\tGT\t0/1"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT\t0/0"),
                rec("chr7\t106\t.\tC\t<*>\t0\t.\tEND=106\tGT\t./."),
            ],
        };
        // 100-104 by the deletion, 101-103 again by the block: 5 bases, not 8.
        assert_eq!(covered(&g, "7", 100, 109).unwrap(), 5);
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
        };
        assert_eq!(covered(&g, "7", 101, 103).unwrap(), 0);
        g.records
            .push(rec("chr7\t102\t.\tG\tC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"));
        assert_eq!(covered(&g, "7", 101, 103).unwrap(), 1);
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
        };
        assert_eq!(covered(&g, "7", 100, 200).unwrap(), 101);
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
        assert_eq!(covered(&g, "7", 100, 109).unwrap(), 0);
        assert_eq!(covered(&g, "7", 100, 150).unwrap(), 10);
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
        };
        let site = |region| site_genotype(region, "7", 115, "A", None).unwrap();
        assert_eq!(site(&g)[0], "genotype: A/T (heterozygous; REF A, ALT T)");
        let held_only = Region {
            csq: Csq::default(),
            records: vec![rec("chr7\t115\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:0:40")],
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
        };
        let hap = site_genotype(&g, "X", 101_399_747, "C", None).unwrap();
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
    fn site_genotype_distinguishes_uncalled_and_held_overlapping_alleles() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        // Probe 1a: RefCall 0/0 upstream candidate deletion + passing 0/0 ref block.
        let g_refcall = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA,<*>\t0\tRefCall\t.\tGT:DP:GQ\t0/0:30:40"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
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
            };
            let lines = site_genotype(&held, "7", 102, "G", None).unwrap();
            assert_eq!(
                lines[0], "genotype: no usable call (genotype quality below 20; VCF GT 0/1)",
                "{filter}"
            );
            assert_eq!(covered(&held, "7", 100, 105).unwrap(), 0, "{filter}");
        }
        assert_eq!(covered(&g_refcall, "7", 100, 105).unwrap(), 3);
        assert_eq!(covered(&g_lowqual, "7", 100, 105).unwrap(), 3);

        // Passing called variant wins over an earlier filtered called variant.
        let g_pass_over_filt = Region {
            csq: Csq::default(),
            records: vec![
                rec("chr7\t100\t.\tACGTA\tA\t10\tLowQual\t.\tGT:DP:GQ\t0/1:10:10"),
                rec("chr7\t100\t.\tACGTA\tAC\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50"),
                rec("chr7\t101\t.\tC\t<*>\t0\t.\tEND=103\tGT:GQ:MIN_DP\t0/0:40:28"),
            ],
        };
        let lines = site_genotype(&g_pass_over_filt, "7", 102, "G", None).unwrap();
        assert_eq!(
            lines[0],
            "genotype: this position lies inside the variant called at chr7:100 ACGTA>AC, genotype ACGTA/AC (heterozygous)"
        );
        assert_eq!(covered(&g_pass_over_filt, "7", 100, 105).unwrap(), 5);
    }

    #[test]
    fn site_genotype_hemizygous_reference_only_at_biologically_haploid_sites() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let run_site = |chrom: &str, pos: u64, ref_: &str, line: &str, sex: Option<&str>| {
            let g = Region {
                csq: Csq::default(),
                records: vec![rec(line)],
            };
            let row = Row {
                kind: "site",
                chrom: chrom.into(),
                start: pos,
                end: pos,
                ref_: ref_.into(),
                source: "position".into(),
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
                    summary: summary.as_ref(),
                    hide_secondary: false,
                },
                &mut out,
            )
            .unwrap();
            out.lines().nth(1).unwrap().trim().to_owned()
        };

        // Probe 2a: autosome GT=0 caller oddity stays homozygous reference.
        assert_eq!(
            run_site(
                "chr1",
                150,
                "A",
                "chr1\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT:GQ:MIN_DP\t0:50:25",
                Some("male"),
            ),
            "genotype: A (homozygous reference, inside the reference block chr1:100-200)"
        );
        // Probe 2b: chrX PAR1 GT=0 caller oddity stays homozygous reference even in a male.
        assert_eq!(
            run_site(
                "chrX",
                100_100,
                "A",
                "chrX\t100000\t.\tA\t<*>\t0\t.\tEND=100200\tGT:GQ:MIN_DP\t0:50:25",
                Some("male"),
            ),
            "genotype: A (homozygous reference, inside the reference block chrX:100000-100200)"
        );
        // Female sample on non-PAR chrX stays homozygous reference.
        assert_eq!(
            run_site(
                "chrX",
                101_399_747,
                "C",
                "chrX\t101399700\t.\tC\t<*>\t0\t.\tEND=101399800\tGT:GQ:MIN_DP\t0:50:25",
                Some("female"),
            ),
            "genotype: C (homozygous reference, inside the reference block chrX:101399700-101399800)"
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
        // chrM is hemizygous reference regardless of sex.
        assert_eq!(
            run_site(
                "chrM",
                1555,
                "A",
                "chrM\t1500\t.\tA\t<*>\t0\t.\tEND=1600\tGT:GQ:MIN_DP\t0:50:25",
                Some("female"),
            ),
            "genotype: A (hemizygous reference, inside the reference block chrM:1500-1600)"
        );
    }

    #[test]
    fn split_multiallelic_rows_print_the_original_call_not_a_reference_copy() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let region = |lines: &[&str]| Region {
            csq: Csq::default(),
            records: lines.iter().map(|l| rec(l)).collect(),
        };
        let answer = |kind: &'static str, pos: u64, gvcf: &Region, ann: &Region| {
            let row = Row {
                kind,
                chrom: "chr7".into(),
                start: if kind == "site" { pos } else { 1 },
                end: if kind == "site" { pos } else { 200 },
                ref_: ".".into(),
                source: "test".into(),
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
}
