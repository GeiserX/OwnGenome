//! `og dev build callability`: `assets/callability_genes.tsv`, the genes
//! where short reads are often not placed with confidence, so a "no
//! finding" there needs a reading of its own (step 16b measures each one).
//!
//! A gene is a GENCODE 50 gene with an HGNC id, on chr1-22, X or Y unless it
//! is ALT-only, and protein-coding unless it is a CMRG gene. It is listed
//! with every reason that applies:
//!
//! - `CMRG`: one of GIAB's 273 challenging medically relevant genes,
//!   matched by symbol, or by the protein-coding gene that covers most of
//!   its CMRG span when GENCODE has renamed it;
//! - `segdup`: half or more of the gene body in a segmental duplication;
//! - `segdup_exon`: half or more of one coding exon of its MANE Select
//!   transcript (with the 2 splice-site bases on each side, as in the exon
//!   table) in a segmental duplication. The body is mostly intron, so a
//!   gene whose duplicated stretch holds coding exons (CHEK2's 3' exons)
//!   can stay under half of the body;
//! - `false_duplication`: the gene body overlaps a false duplication of
//!   GRCh38 (either copy);
//! - `collapsed`: the gene body overlaps a collapsed duplication;
//! - `ALT-only`: the gene is on an ALT scaffold and nowhere on chr1-22, X,
//!   Y or M;
//!
//! A gene of `assets/acmg_sf.tsv` or `assets/ownhealth/cpic_genes.tsv` with
//! none of those reasons is listed too, as `clinical_panel` alone: it is not
//! hard to read, and it is measured because a "no finding" there is read as
//! an answer. chrM is not measured, so MT-RNR1 has no row.
//!
//! Each row also names the step that calls it with a method of its own: `parascopy` for the
//! genes of `assets/paralog_loci.tsv`, `pypgx` for the bam genes of
//! `assets/pgx_genes.tsv` callable without ALT contigs, `cn_loci:<locus>`
//! for a gene a gene row of `bin/cn_loci.tsv` names; `.` for none.
//!
//! It also writes `assets/callability_exons.tsv` (`--exons`, by default
//! beside `--out`): the coding exons of each listed gene with a position,
//! from its MANE Select transcript (GENCODE's `MANE_Select` tag), one row
//! per CDS record with 2 bases more on each side for the splice site, named
//! `GENE:exonN` by the record's `exon_number`. Step 16b measures them in
//! the same mosdepth pass as the genes, so a gene with an unread coding exon
//! is not passed on the share of its whole body. A gene with no MANE Select
//! CDS (a T-cell receptor segment, a gene MANE has not chosen) has no rows
//! and is judged on its body alone.
//!
//! `--work` holds the seven downloads `scripts/ci/build-callability.sh`
//! names. The GTF is read once, line by line; each interval file is merged
//! once per chromosome, so a gene's coverage is a binary search.

use super::gtf::Record;
use super::{Args, BuildError, CHROMS, Failure, chrom_index, each_line, each_raw_line, int};
use og_intervals::sets::Set;
use og_io::Utf8;
use og_summary::callability::CLINICAL_PANEL;
use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;
use std::io::Write;
use std::path::Path;

/// The reasons, in the order a row lists them.
const REASONS: [&str; 7] = [
    "CMRG",
    "segdup",
    "segdup_exon",
    "false_duplication",
    "collapsed",
    "ALT-only",
    CLINICAL_PANEL,
];
const CMRG: u8 = 1;
const SEGDUP: u8 = 1 << 1;
const SEGDUP_EXON: u8 = 1 << 2;
const FALSE_DUP: u8 = 1 << 3;
const COLLAPSED: u8 = 1 << 4;
const ALT_ONLY: u8 = 1 << 5;
const CLINICAL: u8 = 1 << 6;

/// The clinical lists whose genes are measured though they are not hard to
/// read.
const CLINICAL_LISTS: [&str; 2] = ["assets/acmg_sf.tsv", "assets/ownhealth/cpic_genes.tsv"];

/// A gene of GENCODE on chr1-22, X or Y: the first record of its HGNC id.
struct Gene {
    symbol: String,
    hgnc: String,
    chrom: usize,
    start: i64,
    end: i64,
    coding: bool,
}

/// What the GTF gives.
#[derive(Default)]
struct Genes {
    /// In the GTF's order.
    primary: Vec<Gene>,
    by_hgnc: HashMap<String, usize>,
    /// Every gene symbol on chr1-22, X, Y or M.
    on_primary: HashSet<String>,
    /// HGNC id -> (symbol, UCSC ALT scaffold name) of the first
    /// protein-coding ALT copy.
    alt: HashMap<String, (String, String)>,
    /// HGNC id -> the CDS records of its MANE Select transcript on chr1-22,
    /// X or Y, in the GTF's order (the first such transcript when there
    /// were two).
    mane: HashMap<String, Mane>,
}

/// A gene's MANE Select transcript and its CDS records.
struct Mane {
    transcript: String,
    /// (exon_number, 0-based start, end) of each CDS record.
    cds: Vec<(u32, i64, i64)>,
}

/// The splice-site bases added on each side of a coding exon.
pub const SPLICE_MARGIN: i64 = 2;

/// Whether the attribute column has the pair `tag "<tag>"` (a GTF repeats
/// `tag`, so the last value alone is not enough).
pub(super) fn has_tag(attrs: &[u8], tag: &[u8]) -> bool {
    attrs.split(|&b| b == b';').any(|pair| {
        pair.trim_ascii()
            .strip_prefix(b"tag \"")
            .and_then(|r| r.strip_suffix(b"\""))
            == Some(tag)
    })
}

/// The ALT scaffolds of NCBI's assembly report: GenBank accession -> UCSC
/// name (GENCODE names them by accession).
fn read_alt(path: &Path) -> Result<HashMap<String, String>, BuildError> {
    let mut alt = HashMap::new();
    each_line(path, Utf8::Strict, |line| {
        let c: Vec<&str> = line.split('\t').collect();
        if !line.starts_with('#') && c.len() >= 10 && c[1] == "alt-scaffold" {
            alt.insert(c[4].to_owned(), c[9].to_owned());
        }
        Ok(())
    })?;
    Ok(alt)
}

fn read_gtf(path: &Path, alt: &HashMap<String, String>) -> Result<Genes, BuildError> {
    let mut g = Genes::default();
    each_raw_line(path, |line| {
        let Some(r) = Record::parse(line)? else {
            return Ok(());
        };
        if r.feature == b"CDS" {
            return read_mane_cds(&r, line, &mut g.mane);
        }
        if r.feature != b"gene" {
            return Ok(());
        }
        let chrom = chrom_index(r.seq);
        if (chrom.is_some() || r.seq == b"chrM")
            && let Some(n) = r.attr("gene_name")?
        {
            g.on_primary.insert(n.to_owned());
        }
        let Some(h) = r.attr("hgnc_id")?.filter(|h| !h.is_empty()) else {
            return Ok(());
        };
        let need = |k: &str| {
            r.attr(k)?.ok_or_else(|| {
                BuildError::Input(format!(
                    "GTF: a gene with an HGNC id and no {k}: {:?}",
                    String::from_utf8_lossy(line)
                ))
            })
        };
        if need("gene_id")?.ends_with("_PAR_Y") {
            return Ok(());
        }
        let coding = r.attr("gene_type")? == Some("protein_coding");
        match chrom {
            Some(chrom) if !g.by_hgnc.contains_key(h) => {
                let (start, end) = r.span()?;
                g.by_hgnc.insert(h.to_owned(), g.primary.len());
                g.primary.push(Gene {
                    symbol: need("gene_name")?.to_owned(),
                    hgnc: h.to_owned(),
                    chrom,
                    start,
                    end,
                    coding,
                });
            }
            _ => {
                if let Some(name) = std::str::from_utf8(r.seq).ok().and_then(|s| alt.get(s))
                    && coding
                    && !g.alt.contains_key(h)
                {
                    g.alt
                        .insert(h.to_owned(), (need("gene_name")?.to_owned(), name.clone()));
                }
            }
        }
        Ok(())
    })?;
    Ok(g)
}

/// Keeps a CDS record of a MANE Select transcript on chr1-22, X or Y (not
/// a `_PAR_Y` copy) under its gene's HGNC id.
fn read_mane_cds(
    r: &Record,
    line: &[u8],
    mane: &mut HashMap<String, Mane>,
) -> Result<(), BuildError> {
    if chrom_index(r.seq).is_none() || !has_tag(r.attrs, b"MANE_Select") {
        return Ok(());
    }
    let Some(h) = r.attr("hgnc_id")?.filter(|h| !h.is_empty()) else {
        return Ok(());
    };
    let need = |k: &str| {
        r.attr(k)?.ok_or_else(|| {
            BuildError::Input(format!(
                "GTF: a MANE Select CDS with no {k}: {:?}",
                String::from_utf8_lossy(line)
            ))
        })
    };
    if need("gene_id")?.ends_with("_PAR_Y") {
        return Ok(());
    }
    let transcript = need("transcript_id")?;
    // exon_number is unquoted in some GTFs; GENCODE quotes it.
    let exon = super::gtf::attr(r.attrs, b"exon_number")
        .or_else(|| bare(r.attrs, b"exon_number"))
        .and_then(|v| std::str::from_utf8(v).ok()?.parse::<u32>().ok())
        .ok_or_else(|| {
            BuildError::Input(format!(
                "GTF: a MANE Select CDS with no exon_number: {:?}",
                String::from_utf8_lossy(line)
            ))
        })?;
    let (start, end) = r.span()?;
    let m = mane.entry(h.to_owned()).or_insert_with(|| Mane {
        transcript: transcript.to_owned(),
        cds: Vec::new(),
    });
    if m.transcript == transcript {
        m.cds.push((exon, start, end));
    }
    Ok(())
}

/// The value of an unquoted `key value` pair.
fn bare<'a>(attrs: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    attrs.split(|&b| b == b';').find_map(|pair| {
        pair.trim_ascii()
            .strip_prefix(key)?
            .strip_prefix(b" ")
            .filter(|v| !v.starts_with(b"\""))
    })
}

/// A BED file as a [`Set`] per sequence.
fn read_sets(paths: &[&Path]) -> Result<HashMap<String, Set>, BuildError> {
    let mut rows: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
    for path in paths {
        each_line(path, Utf8::Strict, |line| {
            let c: Vec<&str> = line.split('\t').collect();
            if c.len() >= 3
                && !(line.starts_with('#')
                    || line.starts_with("track")
                    || line.starts_with("browser"))
            {
                let s = u64::try_from(int(c[1], "BED start")?);
                let e = u64::try_from(int(c[2], "BED end")?);
                let (Ok(s), Ok(e)) = (s, e) else {
                    return Err(BuildError::Input(format!(
                        "{}: a negative position: {line:?}",
                        path.display()
                    )));
                };
                rows.entry(c[0].to_owned()).or_default().push((s, e));
            }
            Ok(())
        })?;
    }
    Ok(rows.into_iter().map(|(k, v)| (k, Set::new(v))).collect())
}

/// Bases of `[s, e)` on `chrom` inside `sets`.
fn covered(sets: &HashMap<String, Set>, chrom: usize, s: i64, e: i64) -> u64 {
    let (s, e) = (u64::try_from(s).unwrap_or(0), u64::try_from(e).unwrap_or(0));
    sets.get(CHROMS[chrom]).map_or(0, |set| set.covered(s, e))
}

/// The rows of a tab-separated table after its comment lines, as
/// `csv.DictReader` with `QUOTE_NONE` reads them: the first line is the
/// header; each row is handed to `f` with a cell getter.
fn each_row(
    path: &Path,
    mut f: impl FnMut(&dyn Fn(&str) -> Result<String, BuildError>) -> Result<(), BuildError>,
) -> Result<(), BuildError> {
    let mut header: Option<Vec<String>> = None;
    each_line(path, Utf8::Strict, |line| {
        if pycompat::text::strip(line, None).is_empty() || line.starts_with('#') {
            return Ok(());
        }
        let cells: Vec<&str> = line.split('\t').collect();
        let Some(h) = &header else {
            header = Some(cells.iter().map(|c| (*c).to_owned()).collect());
            return Ok(());
        };
        let get = |k: &str| {
            h.iter()
                .rposition(|n| n == k)
                .and_then(|i| cells.get(i))
                .map(|c| (*c).to_owned())
                .ok_or_else(|| {
                    BuildError::Input(format!("{}: no {k} cell in {line:?}", path.display()))
                })
        };
        f(&get)
    })
}

/// Who calls a gene with a method of its own.
struct Owners {
    parascopy: HashSet<String>,
    pypgx: HashSet<String>,
    /// A name a `bin/cn_loci.tsv` gene row reports -> its locus (the first
    /// row that names it).
    cn: HashMap<String, String>,
}

impl Owners {
    fn read(repo: &Path) -> Result<Owners, BuildError> {
        let mut parascopy = HashSet::new();
        each_row(&repo.join("assets/paralog_loci.tsv"), |get| {
            parascopy.extend(get("genes")?.split(',').map(str::to_owned));
            Ok(())
        })?;
        // A gene step 32 skips on the default no-ALT reference
        // (callable_without_alt no) has no caller there, and step 32
        // refuses a BAM with ALT contigs, so it is not pypgx's.
        let mut pypgx = HashSet::new();
        each_row(&repo.join("assets/pgx_genes.tsv"), |get| {
            if get("mode")? == "bam" && get("callable_without_alt")? != "no" {
                pypgx.insert(get("gene")?);
            }
            Ok(())
        })?;
        // A gene row reports the genes it names (its locus, as RHD, or LPA
        // for LPA_KIV2, or a target, as HBA1 and HBA2), not every gene whose
        // span holds one of its targets.
        let mut cn: HashMap<String, String> = HashMap::new();
        each_row(&repo.join("bin/cn_loci.tsv"), |get| {
            if get("kind")? != "gene" {
                return Ok(());
            }
            let locus = get("locus")?;
            let targets = get("targets")?;
            let mut names = vec![locus.as_str(), first(&locus, '_')];
            for part in targets.split(';') {
                let n = first(part, ':');
                names.extend([n, first(n, '_')]);
            }
            for n in names {
                cn.entry(n.to_owned()).or_insert_with(|| locus.clone());
            }
            Ok(())
        })?;
        Ok(Owners {
            parascopy,
            pypgx,
            cn,
        })
    }

    fn of(&self, symbol: &str) -> String {
        if let Some((_, owner)) = T1K_OWNERS.iter().find(|(g, _)| *g == symbol) {
            (*owner).to_owned()
        } else if self.parascopy.contains(symbol) {
            "parascopy".to_owned()
        } else if self.pypgx.contains(symbol) {
            "pypgx".to_owned()
        } else if let Some(locus) = self.cn.get(symbol) {
            format!("cn_loci:{locus}")
        } else {
            ".".to_owned()
        }
    }
}

/// ALT-only genes that step 08 types with T1K from the reads, though the
/// no-ALT reference cannot hold them: its HLA pass reports HLA-DRB3 and
/// HLA-DRB4, its opt-in KIR pass (KIR=true, --kir) the KIR genes of
/// IPD-KIR. No owner table names them, so they are listed here.
const T1K_OWNERS: [(&str, &str); 10] = [
    ("HLA-DRB3", "hla"),
    ("HLA-DRB4", "hla"),
    ("KIR2DL2", "kir"),
    ("KIR2DL5A", "kir"),
    ("KIR2DL5B", "kir"),
    ("KIR2DS1", "kir"),
    ("KIR2DS2", "kir"),
    ("KIR2DS3", "kir"),
    ("KIR2DS5", "kir"),
    ("KIR3DS1", "kir"),
];

/// The text before the first `sep`.
fn first(s: &str, sep: char) -> &str {
    s.split(sep).next().unwrap_or(s)
}

/// The reasons of each gene, by HGNC id.
fn reasons(work: &Path, repo: &Path, genes: &Genes) -> Result<HashMap<String, u8>, BuildError> {
    let mut why: HashMap<String, u8> = HashMap::new();
    let mut by_symbol: HashMap<&str, usize> = HashMap::new();
    for (i, g) in genes.primary.iter().enumerate() {
        by_symbol.insert(&g.symbol, i);
    }
    let cmrg = work.join("cmrg.bed");
    each_line(&cmrg, Utf8::Strict, |line| {
        let c: Vec<&str> = line.split('\t').collect();
        if c.len() < 4 {
            return Err(BuildError::Input(format!(
                "cmrg.bed: a row with under 4 columns: {line:?}"
            )));
        }
        let (chrom, sym) = (c[0], c[3]);
        let (s, e) = (int(c[1], "cmrg.bed start")?, int(c[2], "cmrg.bed end")?);
        let i = match by_symbol.get(sym) {
            Some(&i) => i,
            None => {
                // Renamed since CMRG v1.00: the protein-coding gene that
                // covers most of its span (the larger HGNC id on a tie).
                let best = genes
                    .primary
                    .iter()
                    .enumerate()
                    .filter(|(_, g)| g.coding && CHROMS[g.chrom] == chrom)
                    .map(|(i, g)| (e.min(g.end) - s.max(g.start), &g.hgnc, i))
                    .max_by(|a, b| (a.0, a.1).cmp(&(b.0, b.1)));
                match best {
                    Some((overlap, _, i)) if overlap > 0 => i,
                    _ => {
                        return Err(BuildError::Data(format!(
                            "CMRG gene {sym} ({chrom}:{s}-{e}) matches no GENCODE 50 gene"
                        )));
                    }
                }
            }
        };
        *why.entry(genes.primary[i].hgnc.clone()).or_default() |= CMRG;
        Ok(())
    })?;
    let segdups = read_sets(&[&work.join("segdups.bed.gz")])?;
    let collapsed = read_sets(&[&work.join("collapsed.bed.gz")])?;
    let falsedup = read_sets(&[
        &work.join("falsedup_correct.bed.gz"),
        &work.join("falsedup_incorrect.bed.gz"),
    ])?;
    for g in genes.primary.iter().filter(|g| g.coding) {
        let mut bits = 0;
        // Half or more: covered >= 0.5 * length, in whole numbers.
        if 2 * covered(&segdups, g.chrom, g.start, g.end)
            >= u64::try_from(g.end - g.start).unwrap_or(0)
        {
            bits |= SEGDUP;
        }
        // A coding exon with its splice margins, half or more in a segdup,
        // in whole numbers as above.
        if genes.mane.get(&g.hgnc).is_some_and(|m| {
            m.cds.iter().any(|&(_, s, e)| {
                let (s, e) = ((s - SPLICE_MARGIN).max(0), e + SPLICE_MARGIN);
                2 * covered(&segdups, g.chrom, s, e) >= u64::try_from(e - s).unwrap_or(0)
            })
        }) {
            bits |= SEGDUP_EXON;
        }
        if covered(&falsedup, g.chrom, g.start, g.end) > 0 {
            bits |= FALSE_DUP;
        }
        if covered(&collapsed, g.chrom, g.start, g.end) > 0 {
            bits |= COLLAPSED;
        }
        if bits != 0 {
            *why.entry(g.hgnc.clone()).or_default() |= bits;
        }
    }
    for (h, (sym, _)) in &genes.alt {
        if !genes.by_hgnc.contains_key(h) && !genes.on_primary.contains(sym) {
            *why.entry(h.clone()).or_default() |= ALT_ONLY;
        }
    }
    for list in CLINICAL_LISTS {
        each_row(&repo.join(list), |get| {
            let sym = get("gene")?;
            // Step 16b does not measure chrM.
            if sym.starts_with("MT-") && genes.on_primary.contains(&sym) {
                return Ok(());
            }
            let gene = by_symbol.get(sym.as_str()).map(|&i| &genes.primary[i]);
            let Some(g) = gene.filter(|g| genes.mane.contains_key(&g.hgnc)) else {
                return Err(BuildError::Data(format!(
                    "{list}: {sym} has no MANE Select coding exon in GENCODE 50 on chr1-22, X or Y"
                )));
            };
            why.entry(g.hgnc.clone()).or_insert(CLINICAL);
            Ok(())
        })?;
    }
    Ok(why)
}

/// A row of the catalog: its sort key (chrom order, start, symbol, HGNC
/// id; ALT-only genes last), its cells and its reasons.
type CatalogRow<'a> = ((usize, i64, &'a str, &'a str), [String; 7], u8);

/// What a build writes: the catalog, its summary line, the exon table and
/// its summary line.
pub struct Built {
    pub genes: String,
    pub summary: String,
    pub exons: String,
    pub exon_summary: String,
}

/// The catalog and its exon table, from the downloads in `work` and the
/// owner tables of `repo`.
pub fn build(work: &Path, repo: &Path) -> Result<Built, BuildError> {
    let alt = read_alt(&work.join("report.txt"))?;
    let genes = read_gtf(&work.join("gencode.gtf.gz"), &alt)?;
    let why = reasons(work, repo, &genes)?;
    let owners = Owners::read(repo)?;
    let mut rows: Vec<CatalogRow> = Vec::with_capacity(why.len());
    for (h, &bits) in &why {
        let (key, chrom, start, end, sym) = match genes.by_hgnc.get(h) {
            Some(&i) => {
                let g = &genes.primary[i];
                let key = (g.chrom, g.start, g.symbol.as_str(), h.as_str());
                (
                    key,
                    CHROMS[g.chrom].to_owned(),
                    g.start.to_string(),
                    g.end.to_string(),
                    &g.symbol,
                )
            }
            None => {
                let (sym, name) = &genes.alt[h];
                (
                    (CHROMS.len(), 0, sym.as_str(), h.as_str()),
                    name.clone(),
                    ".".to_owned(),
                    ".".to_owned(),
                    sym,
                )
            }
        };
        let listed: Vec<&str> = REASONS
            .iter()
            .enumerate()
            .filter(|(i, _)| bits & (1 << i) != 0)
            .map(|(_, r)| *r)
            .collect();
        let cells = [
            sym.clone(),
            h.clone(),
            chrom,
            start,
            end,
            listed.join(","),
            owners.of(sym),
        ];
        rows.push((key, cells, bits));
    }
    rows.sort_by(|a, b| a.0.cmp(&b.0));
    let mut seen: HashMap<&str, usize> = HashMap::new();
    for r in &rows {
        *seen.entry(r.0.2).or_default() += 1;
    }
    let mut dup: Vec<&str> = seen
        .into_iter()
        .filter(|&(_, n)| n > 1)
        .map(|(s, _)| s)
        .collect();
    if !dup.is_empty() {
        dup.sort_unstable();
        return Err(BuildError::Data(format!(
            "gene symbols listed twice: {}",
            dup.join(", ")
        )));
    }
    let counts: Vec<String> = REASONS
        .iter()
        .enumerate()
        .map(|(i, r)| {
            format!(
                "{r} {}",
                rows.iter().filter(|x| x.2 & (1 << i) != 0).count()
            )
        })
        .collect();
    let owned = rows.iter().filter(|r| r.1[6] != ".").count();
    let summary = format!(
        "Genes: {} ({}); with an owner: {owned}",
        rows.len(),
        counts.join(", ")
    );
    let mut text = String::from(
        "# assets/callability_genes.tsv: the genes where short reads are often not placed with confidence, so a\n\
         # 'no finding' there needs a reading of its own. Step 16b measures each gene on chr1-22, X and Y; the\n\
         # report lists the ones it could not read. The genes of the ACMG SF and CPIC lists with none of those\n\
         # reasons are here too, as clinical_panel: they are not hard to read, and are measured because a\n\
         # 'no finding' there is read as an answer. Written by scripts/ci/build-callability.sh, which says how the\n\
         # rows and the owners are chosen; rebuild it there, do not edit it by hand. start is 0-based and end\n\
         # 1-based, as in a BED file; an ALT-only gene has its ALT scaffold as chrom and '.' as start and end.\n\
         # Sources and terms: GIAB CMRG v1.00 and genome stratifications v3.6, from NIST, not subject to\n\
         # US copyright (notice and changes: assets/licences/NIST-GIAB-NOTICE.txt); GENCODE 50, open\n\
         # access; HGNC ids and the NCBI GRCh38 assembly report, no restriction on use.\n",
    );
    let _ = writeln!(text, "# {summary}.");
    text.push_str("gene\thgnc_id\tchrom\tstart\tend\treasons\towner\n");
    for r in &rows {
        text.push_str(&r.1.join("\t"));
        text.push('\n');
    }
    let (exons, exon_summary) = exon_table(&rows, &genes);
    Ok(Built {
        genes: text,
        summary,
        exons,
        exon_summary,
    })
}

/// `assets/callability_exons.tsv`: the MANE Select coding exons of each
/// catalog gene with a position, in the catalog's order and then by exon
/// number, each widened by [`SPLICE_MARGIN`] on both sides.
fn exon_table(rows: &[CatalogRow], genes: &Genes) -> (String, String) {
    let mut body = String::new();
    let (mut n_exons, mut n_genes, mut without) = (0usize, 0usize, 0usize);
    for r in rows.iter().filter(|r| r.0.0 < CHROMS.len()) {
        let [sym, h, chrom, ..] = &r.1;
        let Some(m) = genes.mane.get(h) else {
            without += 1;
            continue;
        };
        let mut cds = m.cds.clone();
        cds.sort_unstable();
        n_genes += 1;
        for (exon, s, e) in cds {
            n_exons += 1;
            let _ = writeln!(
                body,
                "{sym}:exon{exon}\t{sym}\t{}\t{chrom}\t{}\t{}",
                m.transcript,
                (s - SPLICE_MARGIN).max(0),
                e + SPLICE_MARGIN
            );
        }
    }
    let summary = format!(
        "Coding exons: {n_exons} of {n_genes} genes; {without} genes with a position have no MANE Select CDS"
    );
    let mut text = String::from(
        "# assets/callability_exons.tsv: the coding exons of the genes of assets/callability_genes.tsv, so step 16b\n\
         # can say a gene was not read when one of its coding exons was not, even when 90% of the whole gene was.\n\
         # Each row is one CDS record of the gene's MANE Select transcript in GENCODE 50, with 2 bases added on\n\
         # each side for the splice site; exon is GENE:exonN, N the transcript's exon number. A gene with no MANE\n\
         # Select CDS has no rows. Written by scripts/ci/build-callability.sh with the gene table; rebuild it\n\
         # there, do not edit it by hand. start is 0-based and end 1-based, as in a BED file. Source and terms:\n\
         # GENCODE 50 (MANE Select tags from NCBI and EMBL-EBI's MANE project), open access.\n",
    );
    let _ = writeln!(text, "# {summary}.");
    text.push_str("exon\tgene\ttranscript\tchrom\tstart\tend\n");
    text.push_str(&body);
    (text, summary)
}

pub(super) fn cli(args: &[String], err: &mut dyn Write) -> Result<u8, Failure> {
    let a = Args::parse(args, &["--work", "--repo", "--out", "--exons"], &[])?;
    let (work, repo, out) = (a.need("--work")?, a.need("--repo")?, a.need("--out")?);
    // The exon table goes beside the catalog unless --exons names it.
    let exons_at = a.get("--exons").map_or_else(
        || {
            Path::new(out)
                .parent()
                .unwrap_or(Path::new(""))
                .join("callability_exons.tsv")
        },
        |p| Path::new(p).to_owned(),
    );
    let b = build(Path::new(work), Path::new(repo))?;
    super::write_atomic(Path::new(out), b.genes.as_bytes())?;
    super::write_atomic(&exons_at, b.exons.as_bytes())?;
    let _ = writeln!(err, "{}", b.summary);
    let _ = writeln!(err, "{} ({})", b.exon_summary, exons_at.display());
    Ok(0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    /// A work folder and a repo folder with tiny inputs: A is a CMRG gene by
    /// symbol, OLD a CMRG gene GENCODE renamed to B, C sits in a segmental
    /// duplication, D over a false and a collapsed duplication, E is only on
    /// an ALT scaffold, F is on an ALT scaffold and chr1, P is a CMRG gene whose
    /// _PAR_Y copy comes first and must not move it to chrY, N is not protein-coding and has no reason.
    fn fixture(dir: &Path) -> (std::path::PathBuf, std::path::PathBuf) {
        let (work, repo) = (dir.join("work"), dir.join("repo"));
        fs::create_dir_all(&work).unwrap();
        fs::create_dir_all(repo.join("assets")).unwrap();
        fs::create_dir_all(repo.join("bin")).unwrap();
        let gene = |seq: &str, s: u32, e: u32, id: &str, ty: &str, name: &str, h: &str| {
            let hg = if h.is_empty() {
                String::new()
            } else {
                format!(" hgnc_id \"{h}\";")
            };
            format!(
                "{seq}\tX\tgene\t{s}\t{e}\t.\t+\t.\tgene_id \"{id}\"; gene_type \"{ty}\"; gene_name \"{name}\";{hg}\n"
            )
        };
        #[allow(clippy::too_many_arguments)]
        fn cds(
            seq: &str,
            s: u32,
            e: u32,
            id: &str,
            tx: &str,
            n: &str,
            h: &str,
            mane: bool,
        ) -> String {
            let tag = if mane { " tag \"MANE_Select\";" } else { "" };
            format!(
                "{seq}\tX\tCDS\t{s}\t{e}\t.\t-\t0\tgene_id \"{id}\"; transcript_id \"{tx}\"; hgnc_id \"{h}\"; exon_number {n}; tag \"basic\";{tag} tag \"CCDS\";\n"
            )
        }
        let gtf = [
            "##format: gtf\n".to_owned(),
            gene("chr1", 101, 200, "G1", "protein_coding", "A", "HGNC:1"),
            "chr1\tX\texon\t101\t150\t.\t+\t.\tgene_id \"G1\";\n".to_owned(),
            // A plain CDS first, then A's MANE Select CDS, exon 3 before
            // exon 2 (as on the minus strand), exon_number unquoted as
            // GENCODE writes it; the plain CDS and a second MANE-tagged
            // transcript are not read.
            cds("chr1", 101, 110, "G1", "T2", "1", "HGNC:1", false),
            cds("chr1", 181, 190, "G1", "T1", "3", "HGNC:1", true),
            cds("chr1", 121, 140, "G1", "T1", "2", "HGNC:1", true),
            cds("chr1", 151, 160, "G1", "T9", "4", "HGNC:1", true),
            // C's CDS starts at the first base: the margin stops at 0.
            cds("chr2", 1, 50, "G3", "T3", "\"1\"", "HGNC:3", true),
            // P's _PAR_Y copy is not read; its chrX copy is.
            cds(
                "chrY", 100_101, 100_200, "G6_PAR_Y", "T6", "5", "HGNC:6", true,
            ),
            cds("chrX", 100_101, 100_200, "G6", "T6", "5", "HGNC:6", true),
            // E is ALT-only: an ALT CDS gives no row.
            cds("KI1.1", 1, 50, "G8", "T8", "1", "HGNC:8", true),
            gene("chr1", 1001, 2000, "G2", "protein_coding", "B", "HGNC:2"),
            gene("chr2", 101, 1100, "G3", "protein_coding", "C", "HGNC:3"),
            gene("chr2", 5001, 6000, "G4", "protein_coding", "D", "HGNC:4"),
            gene("chr2", 9001, 9100, "G5", "lncRNA", "N", "HGNC:5"),
            gene(
                "chrY",
                100_001,
                100_500,
                "G6_PAR_Y",
                "protein_coding",
                "P",
                "HGNC:6",
            ),
            gene(
                "chrX",
                100_001,
                100_500,
                "G6",
                "protein_coding",
                "P",
                "HGNC:6",
            ),
            gene("chr1", 3001, 3100, "G7", "protein_coding", "F", "HGNC:7"),
            gene("KI1.1", 1, 100, "G8", "protein_coding", "E", "HGNC:8"),
            gene("KI1.1", 1, 100, "G9", "protein_coding", "F", "HGNC:9"),
            gene("chrM", 1, 50, "G10", "protein_coding", "MT", ""),
        ]
        .concat();
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(gtf.as_bytes()).unwrap();
        fs::write(work.join("gencode.gtf.gz"), gz.finish().unwrap()).unwrap();
        fs::write(
            work.join("report.txt"),
            "# report\nKI1\talt-scaffold\t1\tc\tKI1.1\t=\tx\ty\tz\tchr1_KI1v1_alt\r\n",
        )
        .unwrap();
        fs::write(
            work.join("cmrg.bed"),
            "chr1\t100\t200\tA\nchr1\t900\t1500\tOLD\nchrX\t100000\t100500\tP\n",
        )
        .unwrap();
        fs::write(
            work.join("segdups.bed.gz"),
            "chr2\t100\t400\nchr2\t350\t700\n",
        )
        .unwrap();
        fs::write(work.join("falsedup_correct.bed.gz"), "chr2\t5999\t6001\n").unwrap();
        fs::write(work.join("falsedup_incorrect.bed.gz"), "").unwrap();
        fs::write(work.join("collapsed.bed.gz"), "#c\nchr2\t5000\t5001\n").unwrap();
        fs::write(
            repo.join("assets/paralog_loci.tsv"),
            "# x\nlocus\tgenes\nl\tC,Z\n",
        )
        .unwrap();
        fs::write(
            repo.join("assets/pgx_genes.tsv"),
            "gene\tmode\tcallable_without_alt\nD\tbam\tyes\nA\tbam\tno\n",
        )
        .unwrap();
        fs::write(
            repo.join("bin/cn_loci.tsv"),
            "locus\tkind\ttargets\nA_x\tgene\tq_t1:1-2\nY\tinterval\tA:1-2\n",
        )
        .unwrap();
        fs::create_dir_all(repo.join("assets/ownhealth")).unwrap();
        fs::write(repo.join("assets/acmg_sf.tsv"), "# x\ngene\n").unwrap();
        fs::write(repo.join("assets/ownhealth/cpic_genes.tsv"), "gene\n").unwrap();
        (work, repo)
    }

    /// HLA-DRB3, HLA-DRB4 and the KIR genes that only ALT scaffolds hold
    /// are typed by step 08 (T1K), so they are not "no other step calls
    /// them".
    #[test]
    fn step_08_owns_the_alt_only_hla_and_kir_genes() {
        let owners = Owners {
            parascopy: HashSet::new(),
            pypgx: HashSet::new(),
            cn: HashMap::new(),
        };
        assert_eq!(owners.of("HLA-DRB3"), "hla");
        assert_eq!(owners.of("HLA-DRB4"), "hla");
        for kir in ["KIR2DL2", "KIR2DL5A", "KIR2DL5B", "KIR2DS1", "KIR3DS1"] {
            assert_eq!(owners.of(kir), "kir", "{kir}");
        }
        assert_eq!(owners.of("LILRA3"), ".");
    }

    #[test]
    fn the_tiny_catalog_has_every_reason_and_owner() {
        let dir = std::env::temp_dir().join(format!("og-callability-{}", std::process::id()));
        let (work, repo) = fixture(&dir);
        let Built {
            genes: text,
            summary,
            ..
        } = build(&work, &repo).unwrap();
        fs::remove_dir_all(&dir).unwrap();
        let body: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(
            body,
            [
                "gene\thgnc_id\tchrom\tstart\tend\treasons\towner",
                "A\tHGNC:1\tchr1\t100\t200\tCMRG\tcn_loci:A_x",
                "B\tHGNC:2\tchr1\t1000\t2000\tCMRG\t.",
                "C\tHGNC:3\tchr2\t100\t1100\tsegdup\tparascopy",
                "D\tHGNC:4\tchr2\t5000\t6000\tfalse_duplication,collapsed\tpypgx",
                "P\tHGNC:6\tchrX\t100000\t100500\tCMRG\t.",
                "E\tHGNC:8\tchr1_KI1v1_alt\t.\t.\tALT-only\t.",
            ]
        );
        assert_eq!(
            summary,
            "Genes: 6 (CMRG 3, segdup 1, segdup_exon 0, false_duplication 1, collapsed 1, ALT-only 1, clinical_panel 0); with an owner: 3"
        );
        assert!(text.contains(&format!("\n# {summary}.\n")));
    }

    #[test]
    fn the_exon_table_has_each_mane_select_coding_exon_with_its_margins() {
        let dir = std::env::temp_dir().join(format!("og-callability-exons-{}", std::process::id()));
        let (work, repo) = fixture(&dir);
        let b = build(&work, &repo).unwrap();
        fs::remove_dir_all(&dir).unwrap();
        let body: Vec<&str> = b.exons.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(
            body,
            [
                "exon\tgene\ttranscript\tchrom\tstart\tend",
                "A:exon2\tA\tT1\tchr1\t118\t142",
                "A:exon3\tA\tT1\tchr1\t178\t192",
                "C:exon1\tC\tT3\tchr2\t0\t52",
                "P:exon5\tP\tT6\tchrX\t100098\t100202",
            ]
        );
        assert_eq!(
            b.exon_summary,
            "Coding exons: 4 of 3 genes; 2 genes with a position have no MANE Select CDS"
        );
        assert!(b.exons.contains(&format!("\n# {}.\n", b.exon_summary)));
    }

    #[test]
    fn the_cli_writes_the_exon_table_beside_the_catalog() {
        let dir = std::env::temp_dir().join(format!("og-callability-cli-{}", std::process::id()));
        let (work, repo) = fixture(&dir);
        let out = dir.join("out/callability_genes.tsv");
        fs::create_dir_all(out.parent().unwrap()).unwrap();
        let args: Vec<String> = [
            "--work",
            work.to_str().unwrap(),
            "--repo",
            repo.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
        ]
        .map(str::to_owned)
        .to_vec();
        let mut err = Vec::new();
        assert_eq!(cli(&args, &mut err).ok(), Some(0));
        let beside = fs::read_to_string(dir.join("out/callability_exons.tsv")).unwrap();
        let named = dir.join("named.tsv");
        let mut more = args.clone();
        more.extend(["--exons".to_owned(), named.to_str().unwrap().to_owned()]);
        assert_eq!(cli(&more, &mut Vec::new()).ok(), Some(0));
        let named = fs::read_to_string(&named).unwrap();
        fs::remove_dir_all(&dir).unwrap();
        assert!(beside.contains("\nA:exon2\tA\tT1\tchr1\t118\t142\n"));
        assert_eq!(beside, named);
        assert!(
            String::from_utf8(err)
                .unwrap()
                .contains("Coding exons: 4 of 3 genes")
        );
    }

    /// `segdup_exon`: a MANE Select coding exon (with its splice margins)
    /// half or more in a segmental duplication lists a gene whose body is
    /// mostly outside one; under half, or a CDS of another transcript, does
    /// not.
    #[test]
    fn a_coding_exon_in_a_segdup_lists_the_gene() {
        let dir =
            std::env::temp_dir().join(format!("og-callability-exon-segdup-{}", std::process::id()));
        let (work, repo) = fixture(&dir);
        let gene = |s: u32, e: u32, id: &str, name: &str, h: &str| {
            format!(
                "chr2\tX\tgene\t{s}\t{e}\t.\t+\t.\tgene_id \"{id}\"; gene_type \"protein_coding\"; gene_name \"{name}\"; hgnc_id \"{h}\";\n"
            )
        };
        let cds = |s: u32, e: u32, id: &str, n: u32, h: &str, tag: &str| {
            format!(
                "chr2\tX\tCDS\t{s}\t{e}\t.\t+\t0\tgene_id \"{id}\"; transcript_id \"T{id}\"; hgnc_id \"{h}\"; exon_number {n};{tag}\n"
            )
        };
        let mane = " tag \"MANE_Select\";";
        let gtf = [
            // K: 10 kb body, its last coding exon wholly in a segdup (2%).
            gene(20_001, 30_000, "GK", "K", "HGNC:20"),
            cds(20_001, 20_100, "GK", 1, "HGNC:20", mane),
            cds(29_001, 29_100, "GK", 2, "HGNC:20", mane),
            // H: 49 of its exon's 104 bases (margins in) in a segdup.
            gene(40_001, 41_000, "GH", "H", "HGNC:21"),
            cds(40_501, 40_600, "GH", 1, "HGNC:21", mane),
            // J: 52 of 104, exactly half.
            gene(50_001, 51_000, "GJ", "J", "HGNC:22"),
            cds(50_501, 50_600, "GJ", 1, "HGNC:22", mane),
            // M: the whole body and its exon in a segdup: both reasons.
            gene(60_001, 60_100, "GM", "M", "HGNC:23"),
            cds(60_011, 60_050, "GM", 1, "HGNC:23", mane),
            // Q: a CDS of a transcript MANE did not select, in a segdup.
            gene(70_001, 80_000, "GQ", "Q", "HGNC:24"),
            cds(79_001, 79_100, "GQ", 1, "HGNC:24", ""),
        ]
        .concat();
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(gtf.as_bytes()).unwrap();
        fs::write(work.join("gencode.gtf.gz"), gz.finish().unwrap()).unwrap();
        fs::write(work.join("cmrg.bed"), "").unwrap();
        fs::write(
            work.join("segdups.bed.gz"),
            "chr2\t28990\t29200\nchr2\t40498\t40547\nchr2\t50498\t50550\nchr2\t60000\t60100\nchr2\t78990\t79200\n",
        )
        .unwrap();
        let b = build(&work, &repo).unwrap();
        fs::remove_dir_all(&dir).unwrap();
        let rows: Vec<&str> = b
            .genes
            .lines()
            .filter(|l| !l.starts_with('#') && !l.starts_with("gene\t"))
            .collect();
        assert_eq!(
            rows,
            [
                "K\tHGNC:20\tchr2\t20000\t30000\tsegdup_exon\t.",
                "J\tHGNC:22\tchr2\t50000\t51000\tsegdup_exon\t.",
                "M\tHGNC:23\tchr2\t60000\t60100\tsegdup,segdup_exon\t.",
            ]
        );
        // The listed genes' exons go to the exon table, so step 16b reads them.
        assert!(b.exons.contains("\nK:exon2\tK\tTGK\tchr2\t28998\t29102\n"));
    }

    /// A clinical gene with no reason of its own is measured under a tag that
    /// does not call it hard to read; one with a reason keeps that alone, and
    /// a listed gene that cannot be measured stops the build.
    #[test]
    fn a_clinical_gene_is_listed_apart_from_the_hard_ones() {
        let dir = std::env::temp_dir().join(format!("og-callability-panel-{}", std::process::id()));
        let (work, repo) = fixture(&dir);
        let gene = |seq: &str, s: u32, id: &str, name: &str, h: &str| {
            format!(
                "{seq}\tX\tgene\t{s}\t{}\t.\t+\t.\tgene_id \"{id}\"; gene_type \"protein_coding\"; gene_name \"{name}\"; hgnc_id \"{h}\";\n",
                s + 999
            )
        };
        let gtf = [
            gene("chr1", 101, "GA", "A", "HGNC:1"),
            "chr1\tX\tCDS\t121\t140\t.\t+\t0\tgene_id \"GA\"; transcript_id \"TA\"; hgnc_id \"HGNC:1\"; exon_number 2; tag \"MANE_Select\";\n".to_owned(),
            gene("chr3", 5001, "GL", "L", "HGNC:30"),
            "chr3\tX\tCDS\t5101\t5200\t.\t+\t0\tgene_id \"GL\"; transcript_id \"TL\"; hgnc_id \"HGNC:30\"; exon_number 4; tag \"MANE_Select\";\n".to_owned(),
            gene("chr3", 9001, "GU", "UNLISTED", "HGNC:31"),
            gene("chrM", 1, "GM", "MT-R", "HGNC:32"),
        ]
        .concat();
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(gtf.as_bytes()).unwrap();
        fs::write(work.join("gencode.gtf.gz"), gz.finish().unwrap()).unwrap();
        fs::write(work.join("cmrg.bed"), "chr1\t100\t200\tA\n").unwrap();
        fs::write(repo.join("assets/acmg_sf.tsv"), "# x\ngene\nA\nL\n").unwrap();
        let cpic = repo.join("assets/ownhealth/cpic_genes.tsv");
        fs::write(&cpic, "gene\nL\nMT-R\n").unwrap();
        let b = build(&work, &repo).unwrap();
        fs::write(&cpic, "gene\nUNLISTED\n").unwrap();
        let e = build(&work, &repo).err().unwrap();
        fs::remove_dir_all(&dir).unwrap();
        let rows: Vec<&str> = b
            .genes
            .lines()
            .filter(|l| !l.starts_with('#') && !l.starts_with("gene\t"))
            .collect();
        assert_eq!(
            rows,
            [
                "A\tHGNC:1\tchr1\t100\t1100\tCMRG\tcn_loci:A_x",
                "L\tHGNC:30\tchr3\t5000\t6000\tclinical_panel\t.",
            ]
        );
        assert!(b.exons.contains("\nL:exon4\tL\tTL\tchr3\t5098\t5202\n"));
        assert_eq!(
            e.to_string(),
            "assets/ownhealth/cpic_genes.tsv: UNLISTED has no MANE Select coding exon in GENCODE 50 on chr1-22, X or Y"
        );
    }

    #[test]
    fn a_tag_is_matched_whole() {
        assert!(has_tag(
            b"tag \"basic\"; tag \"MANE_Select\";",
            b"MANE_Select"
        ));
        assert!(!has_tag(b"tag \"MANE_Plus_Clinical\";", b"MANE_Select"));
        assert!(!has_tag(b"xtag \"MANE_Select\";", b"MANE_Select"));
        assert_eq!(
            bare(b"level 2; exon_number 7;", b"exon_number"),
            Some(&b"7"[..])
        );
        assert_eq!(bare(b"exon_number \"7\";", b"exon_number"), None);
    }

    #[test]
    fn the_header_names_each_source_and_its_terms() {
        let dir = std::env::temp_dir().join(format!("og-callability-terms-{}", std::process::id()));
        let (work, repo) = fixture(&dir);
        let text = build(&work, &repo).unwrap().genes;
        fs::remove_dir_all(&dir).unwrap();
        let header: String = text
            .lines()
            .take_while(|l| l.starts_with("# "))
            .map(|l| &l[2..])
            .collect::<Vec<_>>()
            .join(" ");
        for want in [
            "GIAB CMRG v1.00 and genome stratifications v3.6, from NIST, not subject to US copyright",
            "(notice and changes: assets/licences/NIST-GIAB-NOTICE.txt)",
            "GENCODE 50, open access",
            "HGNC ids and the NCBI GRCh38 assembly report, no restriction on use",
        ] {
            assert!(
                header.contains(want),
                "{want:?} not in the header: {header}"
            );
        }
        let notice = fs::read_to_string(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../../assets/licences/NIST-GIAB-NOTICE.txt"
        ))
        .unwrap();
        assert!(notice.contains("works of NIST employees are not subject to copyright protection"));
    }

    #[test]
    fn a_cmrg_gene_with_no_gencode_gene_stops_the_build() {
        let dir = std::env::temp_dir().join(format!("og-callability-cmrg-{}", std::process::id()));
        let (work, repo) = fixture(&dir);
        fs::write(work.join("cmrg.bed"), "chr3\t1\t2\tGONE\n").unwrap();
        let e = build(&work, &repo).err().unwrap();
        fs::remove_dir_all(&dir).unwrap();
        assert_eq!(
            e.to_string(),
            "CMRG gene GONE (chr3:1-2) matches no GENCODE 50 gene"
        );
        assert!(matches!(e, BuildError::Data(_)));
    }

    #[test]
    fn a_symbol_listed_twice_stops_the_build() {
        let dir = std::env::temp_dir().join(format!("og-callability-dup-{}", std::process::id()));
        let (work, repo) = fixture(&dir);
        // Two genes named A, both CMRG (the second by its span).
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(b"chr1\tX\tgene\t101\t200\t.\t+\t.\tgene_id \"G1\"; gene_type \"protein_coding\"; gene_name \"A\"; hgnc_id \"HGNC:1\";\nchr1\tX\tgene\t901\t1500\t.\t+\t.\tgene_id \"G2\"; gene_type \"protein_coding\"; gene_name \"A\"; hgnc_id \"HGNC:2\";\n").unwrap();
        fs::write(work.join("gencode.gtf.gz"), gz.finish().unwrap()).unwrap();
        fs::write(
            work.join("cmrg.bed"),
            "chr1\t100\t200\tX1\nchr1\t900\t1500\tX2\n",
        )
        .unwrap();
        let e = build(&work, &repo).err().unwrap();
        fs::remove_dir_all(&dir).unwrap();
        assert_eq!(e.to_string(), "gene symbols listed twice: A");
    }

    #[test]
    fn coverage_is_union_coverage() {
        let sets = HashMap::from([(
            "chr2".to_owned(),
            Set::new([(100, 400), (350, 700), (900, 950)]),
        )]);
        assert_eq!(covered(&sets, 1, 100, 1100), 650);
        assert_eq!(covered(&sets, 0, 100, 1100), 0);
    }
}
