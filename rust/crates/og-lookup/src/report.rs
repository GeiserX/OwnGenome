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

/// In a record that mixes sequence and structural ALTs, which GT index is
/// which allele; empty for any other record.
fn allele_key(r: &Rec) -> String {
    if !(r.is_structural() && r.has_sequence_alt()) {
        return String::new();
    }
    let named: Vec<String> = r
        .alts
        .iter()
        .enumerate()
        .map(|(i, a)| format!("{} {a}", i + 1))
        .collect();
    format!(" (alleles: 0 {}, {})", r.ref_, named.join(", "))
}

/// A record's genotype and zygosity as a variant listing prints them. A
/// structural record's GT says whether its structural allele is there, not
/// what the bases are (GT 0 is only the absence of that allele), so it is
/// printed raw and never as bases with a zygosity.
fn listed_gt(r: &Rec) -> Result<(String, &'static str), Error> {
    if r.is_structural() {
        return Ok((
            format!("VCF GT {}{}", r.fmt("GT").unwrap_or("."), allele_key(r)),
            "structural record: the genotype says whether each allele is present, not the bases",
        ));
    }
    let (bases, phased) = r.bases()?;
    Ok((fmt_gt(&bases, phased), zygosity(&bases)))
}

/// The bases where a structural record, as GT calls it, contradicts a
/// reference block. A called structural allele affects POS+1..END: a
/// symbolic allele's REF is the padding base before the event, kept on that
/// copy (VCF 4.4 and later, symbolic alleles). A called sequence ALT
/// contradicts the REF span. An unreadable GT contradicts the whole record.
fn sv_mask(r: &Rec) -> Vec<(u64, u64)> {
    let (Ok(sv), Ok(seq)) = (r.calls_structural(), r.calls_sequence_alt()) else {
        return vec![(r.pos, r.end)];
    };
    let mut spans = Vec::new();
    if seq {
        spans.push((r.pos, r.sequence_end()));
    }
    if sv && r.pos < r.end {
        spans.push((r.pos + 1, r.end));
    }
    spans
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
    // A structural record's genotype says whether its structural allele is
    // there, not what the bases of each copy are (GT 0 is only the absence
    // of that allele): it is listed as evidence of its own and never read
    // as the nucleotide genotype. A record that mixes sequence and
    // structural ALTs (VCF 4.5) reads as a sequence call over its REF span
    // when its GT names no structural allele.
    let mut structural = Vec::new();
    let mut cover = Vec::new();
    for r in gvcf
        .records
        .iter()
        .filter(|r| r.chrom == chrom && r.pos <= pos && pos <= r.end)
    {
        let sequence = !r.is_structural()
            || (r.has_sequence_alt()
                && pos <= r.sequence_end()
                // An unreadable GT is not taken as a sequence call.
                && !r.calls_structural().unwrap_or(true));
        if sequence {
            cover.push(r);
        } else {
            structural.push(r);
        }
    }
    let mut sv_lines = Vec::new();
    for r in &structural {
        let problem = call_problem(r)
            .map(|p| format!(", no usable call: {p}"))
            .unwrap_or_default();
        // In a mixed record, say which index is which allele.
        let alleles = allele_key(r);
        sv_lines.push(format!(
            "structural variant: {}:{}-{} {}, VCF GT {}{alleles}{problem}; the genotype says whether this structural allele is present, not the bases at this position",
            contig_name(&r.chrom),
            r.pos,
            r.end,
            r.real_alts().join(","),
            r.fmt("GT").unwrap_or(".")
        ));
    }
    if cover.is_empty() {
        let mut lines = vec![if structural.is_empty() {
            "genotype: no call (no gVCF record covers this position)".to_owned()
        } else {
            "genotype: no sequence call (only a structural-variant record covers this position)"
                .to_owned()
        }];
        lines.extend(sv_lines);
        return Ok(lines);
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
    // A called structural allele over a reference block contradicts the
    // block's reference genotype where it affects the bases, as a held ALT
    // does in the coverage count; its padding base keeps the block's call.
    let sv_called = structural
        .iter()
        .any(|s| sv_mask(s).iter().any(|&(a, b)| a <= pos && pos <= b));
    if r.is_block() && sv_called {
        lines.push(format!(
            "genotype: no usable call (the reference block {at} lies under a called structural variant)"
        ));
    } else if let Some(problem) = call_problem(r)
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
    lines.extend(sv_lines);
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
                let (gt, zygosity) = listed_gt(r)?;
                push(
                    out,
                    format!(
                        "  variant: {}:{} {}>{} {gt} ({zygosity})",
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
        let (evidence, last) = if r.is_block() {
            if !usable {
                continue;
            }
            (Evidence::Block, last)
        } else if r.calls_structural().unwrap_or(true) {
            // A called structural allele does not call the bases of its
            // span, but it contradicts reference coverage where it affects
            // them (as does an unreadable GT on a structural record).
            for (a, b) in sv_mask(r) {
                let (a, b) = (a.max(start), b.min(end));
                if a <= b {
                    let source = Evidence::HeldAlt as usize;
                    bounds.push((u128::from(a), source, 1));
                    bounds.push((u128::from(b) + 1, source, -1));
                }
            }
            continue;
        } else if r.has_sequence_alt() {
            // A sequence call, read over the REF span only when the record
            // also holds a structural ALT that GT does not name.
            let last = r.sequence_end().min(end);
            if first > last {
                continue;
            }
            if usable {
                (Evidence::Variant, last)
            } else if r.has_alt_call().unwrap_or(false) {
                // A half call containing a real ALT contradicts reference
                // coverage even though it cannot establish full coverage.
                (Evidence::HeldAlt, last)
            } else {
                continue;
            }
        } else {
            // A structural allele that GT does not name: no sequence call.
            continue;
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
            let (gt, zygosity) = listed_gt(r)?;
            let ids = r.ids(&ann.csq).join(",");
            let flag = if filtered(r) {
                format!(", filter {}", r.filter)
            } else {
                String::new()
            };
            push(
                out,
                format!(
                    "  - {}:{} {}>{} {gt} ({zygosity}; {}; {}{flag})",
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
            let (gt, zygosity) = listed_gt(r)?;
            let flag = if filtered(r) {
                format!(", filter {}", r.filter)
            } else {
                String::new()
            };
            push(
                out,
                format!(
                    "  - {}:{} {}>{} {gt} ({zygosity}; {}{flag})",
                    contig_name(&r.chrom),
                    r.pos,
                    r.ref_,
                    r.real_alts().join(","),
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
    fn a_symbolic_or_breakend_record_is_not_sequence_coverage() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let region = |lines: &[&str]| Region {
            csq: Csq::default(),
            records: lines.iter().map(|l| rec(l)).collect(),
        };
        // An SV genotype says whether the structural allele is there, not
        // what the bases of each copy are.
        for line in [
            "chr7\t99\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=500\tGT:GQ\t0/0:60",
            "chr7\t99\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=500\tGT:GQ\t0/1:60",
            "chr7\t99\t.\tA\t<DUP:TANDEM>\t50\tPASS\tEND=500\tGT:GQ\t1/1:60",
            "chr7\t150\t.\tA\tA[chr9:500[\t50\tPASS\tSVTYPE=BND\tGT:GQ\t0/1:60",
        ] {
            assert_eq!(
                covered(&region(&[line]), "7", 100, 199).unwrap(),
                0,
                "{line}"
            );
        }
        // A called SV still masks the reference block over the bases it
        // deletes, 150-159 (POS 149 is its padding base, which the block
        // keeps); one that is not called leaves the block counted.
        let block = "chr7\t100\t.\tC\t<*>\t0\t.\tEND=199\tGT:GQ:MIN_DP\t0/0:40:28";
        let held = "chr7\t149\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=159\tGT:GQ\t0/1:60";
        let absent = "chr7\t149\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=159\tGT:GQ\t0/0:60";
        assert_eq!(covered(&region(&[block, held]), "7", 100, 199).unwrap(), 90);
        for (pos, n) in [(148, 1), (149, 1), (150, 0), (159, 0), (160, 1)] {
            assert_eq!(
                covered(&region(&[block, held]), "7", pos, pos).unwrap(),
                n,
                "{pos}"
            );
            let lines = site_genotype(&region(&[block, held]), "7", pos, "C", None).unwrap();
            let masked = lines[0].starts_with("genotype: no usable call (the reference block");
            assert_eq!(masked, n == 0, "{pos}: {lines:?}");
        }
        // A breakend keeps its REF base: it masks none of the block.
        let bnd = "chr7\t150\t.\tA\tA[chr9:500[\t50\tPASS\tSVTYPE=BND\tGT:GQ\t0/1:60";
        assert_eq!(covered(&region(&[block, bnd]), "7", 100, 199).unwrap(), 100);
        assert_eq!(
            covered(&region(&[block, absent]), "7", 100, 199).unwrap(),
            100
        );
        // A sequence variant still counts.
        let snv = "chr7\t120\t.\tA\tT\t50\tPASS\t.\tGT:GQ\t0/1:60";
        assert_eq!(covered(&region(&[snv]), "7", 100, 199).unwrap(), 1);
    }

    /// Site lookup reads the same distinction: a PASS `<DEL>` 0/0 at or
    /// spanning the asked position never wins over a valid reference block
    /// or prints a nucleotide homozygote; it stays as separate evidence.
    #[test]
    fn a_structural_record_is_never_the_site_genotype() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let region = |lines: &[&str]| Region {
            csq: Csq::default(),
            records: lines.iter().map(|l| rec(l)).collect(),
        };
        let block = "chr7\t100\t.\tC\t<*>\t0\t.\tEND=199\tGT:GQ:MIN_DP\t0/0:40:28";
        let absent = "chr7\t120\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=160\tGT:GQ\t0/0:60";
        let called = "chr7\t120\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=160\tGT:GQ\t0/1:60";
        for pos in [120, 140] {
            // At POS and inside the span, an absent SV leaves the block's call.
            let lines = site_genotype(&region(&[block, absent]), "7", pos, "A", None).unwrap();
            assert!(
                lines[0].starts_with(
                    "genotype: A/A (homozygous reference, inside the reference block chr7:100-199)"
                ),
                "{pos}: {lines:?}"
            );
            assert!(
                lines.iter().any(|l| l
                    .starts_with("structural variant: chr7:120-160 <DEL>, VCF GT 0/0;")
                    && l.contains("not the bases at this position")),
                "{pos}: {lines:?}"
            );
            // A called SV over the block leaves no usable nucleotide call
            // inside its span; its padding base (POS) keeps the block's.
            let lines = site_genotype(&region(&[block, called]), "7", pos, "A", None).unwrap();
            let expected = if pos == 120 {
                "genotype: A/A (homozygous reference, inside the reference block chr7:100-199)"
            } else {
                "genotype: no usable call (the reference block chr7:100-199 lies under a called structural variant)"
            };
            assert!(lines[0].starts_with(expected), "{pos}: {lines:?}");
            // The SV alone gives no sequence call.
            let lines = site_genotype(&region(&[absent]), "7", pos, "A", None).unwrap();
            assert_eq!(
                lines[0],
                "genotype: no sequence call (only a structural-variant record covers this position)",
                "{pos}"
            );
            assert!(
                !lines.iter().any(|l| l.contains("homozygous")),
                "{pos}: {lines:?}"
            );
        }
        // A sequence variant at the position is still read as before.
        let snv = "chr7\t140\t.\tA\tT\t50\tPASS\t.\tGT:GQ\t0/1:60";
        let lines = site_genotype(&region(&[block, absent, snv]), "7", 140, "A", None).unwrap();
        assert_eq!(lines[0], "genotype: A/T (heterozygous; REF A, ALT T)");
    }

    /// VCF 4.5 lets one record hold a literal and a symbolic ALT
    /// (`A` > `T,<DEL>`). What counts is the allele GT names on each copy:
    /// a called `T` is a sequence call over the REF base and masks nothing
    /// past it; a called `<DEL>` is a structural call over its span.
    #[test]
    fn a_mixed_literal_and_symbolic_record_reads_by_its_called_alleles() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let region = |lines: &[&str]| Region {
            csq: Csq::default(),
            records: lines.iter().map(|l| rec(l)).collect(),
        };
        let mixed = |gt: &str| {
            format!("chr7\t120\t.\tA\tT,<DEL>\t50\tPASS\tSVTYPE=DEL;END=160\tGT:GQ\t{gt}:60")
        };
        let block = "chr7\t100\t.\tC\t<*>\t0\t.\tEND=199\tGT:GQ:MIN_DP\t0/0:40:28";
        let (snv, ref_, sv, both) = (mixed("0/1"), mixed("0/0"), mixed("0/2"), mixed("1/2"));

        // Gene lookup: only the REF base is a sequence call, and only a
        // called <DEL> masks the reference block under its span.
        let count = |lines: &[&str]| covered(&region(lines), "7", 100, 199).unwrap();
        assert_eq!(count(&[&snv]), 1);
        assert_eq!(count(&[&ref_]), 1);
        assert_eq!(count(&[&sv]), 0);
        assert_eq!(count(&[&both]), 0);
        assert_eq!(count(&[block, &snv]), 100);
        assert_eq!(count(&[block, &ref_]), 100);
        // A called <DEL> masks 121-160; its padding base 120 is masked only
        // when GT also names `T` there.
        assert_eq!(count(&[block, &sv]), 60);
        assert_eq!(count(&[block, &both]), 59);

        // Site lookup at POS: the called literal allele is the genotype.
        let site =
            |lines: &[&str], pos| site_genotype(&region(lines), "7", pos, "A", None).unwrap();
        let lines = site(&[block, &snv], 120);
        assert_eq!(
            lines[0], "genotype: A/T (heterozygous; REF A, ALT T,<DEL>)",
            "{lines:?}"
        );
        // Past the REF base, the record says nothing about the bases and the
        // uncalled <DEL> leaves the block's call.
        let lines = site(&[block, &snv], 140);
        assert!(
            lines[0].starts_with(
                "genotype: A/A (homozygous reference, inside the reference block chr7:100-199)"
            ),
            "{lines:?}"
        );
        assert!(
            lines.iter().any(|l| l.starts_with(
                "structural variant: chr7:120-160 T,<DEL>, VCF GT 0/1 (alleles: 0 A, 1 T, 2 <DEL>);"
            )),
            "{lines:?}"
        );
        let lines = site(&[&snv], 140);
        assert_eq!(
            lines[0],
            "genotype: no sequence call (only a structural-variant record covers this position)"
        );
        // A called <DEL> (alone or with T) is never the site genotype and
        // masks the block inside its span; at POS, its padding base, only a
        // called `T` masks it.
        let lines = site(&[block, &sv], 120);
        assert!(
            lines[0].starts_with(
                "genotype: A/A (homozygous reference, inside the reference block chr7:100-199)"
            ),
            "{lines:?}"
        );
        for gt in [&sv, &both] {
            for pos in [120, 140] {
                if gt == &sv && pos == 120 {
                    continue;
                }
                let lines = site(&[block, gt], pos);
                assert!(
                    lines[0].starts_with(
                        "genotype: no usable call (the reference block chr7:100-199 lies under a called structural variant)"
                    ),
                    "{pos}: {lines:?}"
                );
                let lines = site(&[gt], pos);
                assert_eq!(
                    lines[0],
                    "genotype: no sequence call (only a structural-variant record covers this position)",
                    "{pos}"
                );
            }
        }
    }

    /// The variant listings of a full site and gene answer print a
    /// structural record's raw GT, never bases and a zygosity: a 0/0
    /// `<DEL>` asked inside its span is not `A/A (homozygous)`.
    #[test]
    fn site_and_gene_listings_never_read_a_structural_gt_as_bases() {
        let rec = |l: &str| Rec::parse(&l.split('\t').collect::<Vec<_>>()).unwrap();
        let csq = Csq(["Allele", "Consequence", "SYMBOL"]
            .map(String::from)
            .to_vec());
        let lines = [
            "chr7\t120\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=160;CSQ=deletion|feature_truncation|GENEX\tGT:GQ:DP\t0/0:60:30",
            "chr7\t130\t.\tA\tT,<DEL>\t50\tPASS\tSVTYPE=DEL;END=170;CSQ=T|missense_variant|GENEX\tGT:GQ:DP\t0/1:60:30",
            "chr7\t140\t.\tG\tC\t50\tPASS\tCSQ=C|missense_variant|GENEX\tGT:GQ:DP\t0/1:60:30",
        ];
        let ann = Region {
            csq: csq.clone(),
            records: lines.iter().map(|l| rec(l)).collect(),
        };
        let gvcf = Region {
            csq: Csq::default(),
            records: lines.iter().map(|l| rec(l)).collect(),
        };
        let row = |kind, start, end| Row {
            kind,
            chrom: "7".into(),
            start,
            end,
            ref_: ".".into(),
            source: String::new(),
        };
        let answer = |query: &str, row: &Row, ann: Option<&Region>| {
            let mut out = String::new();
            let a = Ask {
                query,
                row,
                gvcf: &gvcf,
                ann,
                summary: None,
                hide_secondary: false,
            };
            write(&a, &mut out).unwrap();
            out
        };
        let sv = "VCF GT 0/0 (structural record: the genotype says whether each allele is present, not the bases";
        let mixed = "VCF GT 0/1 (alleles: 0 A, 1 T, 2 <DEL>) (structural record: the genotype says whether each allele is present, not the bases";

        // Site inside both structural spans.
        let out = answer("chr7:150", &row("site", 150, 150), Some(&ann));
        assert!(
            out.contains(&format!("  variant: chr7:120 A><DEL> {sv})")),
            "{out}"
        );
        assert!(
            out.contains(&format!("  variant: chr7:130 A>T,<DEL> {mixed})")),
            "{out}"
        );
        assert!(!out.contains("A/A"), "{out}");
        assert!(!out.contains("homozygous"), "{out}");

        // Gene, from the annotated VCF and from the gVCF alone.
        let gene_row = row("gene", 100, 199);
        for out in [
            answer("GENEX", &gene_row, Some(&ann)),
            answer("GENEX", &gene_row, None),
        ] {
            assert!(
                out.contains(&format!("  - chr7:130 A>T,<DEL> {mixed};")),
                "{out}"
            );
            assert!(!out.contains("A/A"), "{out}");
            assert!(!out.contains("A/T"), "{out}");
            assert!(out.contains("  - chr7:140 G>C G/C (heterozygous;"), "{out}");
        }
        let out = answer("GENEX", &gene_row, Some(&ann));
        assert!(
            out.contains(&format!("  - chr7:120 A><DEL> {sv};")),
            "{out}"
        );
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
}
