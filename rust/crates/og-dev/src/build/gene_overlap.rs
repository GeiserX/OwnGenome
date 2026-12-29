//! `og dev build gene-overlap`: `assets/gene_overlap_exons.tsv`, the coding
//! exons that tell which of two overlapping genes a variant changes
//! (`og_summary::gene_place` reads it).
//!
//! ClinVar's `GENEINFO` names every gene a variant falls in, and not the one
//! it classified the variant for. A gene of `assets/acmg_sf.tsv` or
//! `assets/carrier_genes.tsv` has rows here when another gene has MANE
//! Select coding sequence inside its span:
//!
//! - one row for the gene itself: the coding exons of every transcript that
//!   GENCODE 50 or NCBI RefSeq RS_2025_08 gives it, merged, so a variant
//!   that any known transcript of the gene explains stays with the gene;
//! - one row for each such other gene: its MANE Select coding exons that
//!   reach into the span.
//!
//! The span is the gene's in either annotation, whichever reaches further.
//! Coding exons include the stop codon and have `SPLICE_MARGIN` bases more
//! on each side for the splice site; the other gene's row has none beyond its
//! start and stop codon, where there is no splice site. Genes are joined by HGNC id, and MANE's by Ensembl gene id.

use super::gtf::Record;
use super::{Args, BuildError, CHROMS, Failure, chrom_index, each_line, each_raw_line};
use og_io::Utf8;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt::Write as _;
use std::io::Write;
use std::path::Path;

/// The splice site's bases on each side of an exon: the two intron bases of
/// a donor (GT) or an acceptor (AG).
const SPLICE_MARGIN: i64 = 2;

/// A gene by its HGNC id and the index of its chromosome.
type Id = (String, usize);
/// Closed, 1-based intervals.
type Spans = Vec<(i64, i64)>;

#[derive(Default)]
struct Gene {
    symbol: String,
    span: Option<(i64, i64)>,
    coding: Spans,
}

impl Gene {
    fn read(&mut self, feature: &[u8], (s, e): (i64, i64)) {
        if feature == b"gene" {
            self.span = Some(reach(self.span, (s, e)));
        } else {
            self.coding.push((s - SPLICE_MARGIN, e + SPLICE_MARGIN));
        }
    }
}

/// The interval from the first base of the two to the last.
fn reach(seen: Option<(i64, i64)>, (s, e): (i64, i64)) -> (i64, i64) {
    let (a, b) = seen.unwrap_or((s, e));
    (a.min(s), b.max(e))
}

/// The gene, CDS and stop codon records of a GTF, with 1-based closed
/// positions. A GTF's CDS ends before the stop codon.
fn records(
    path: &Path,
    mut f: impl FnMut(&Record<'_>, (i64, i64)) -> Result<(), BuildError>,
) -> Result<(), BuildError> {
    each_raw_line(path, |line| {
        let Some(r) = Record::parse(line)? else {
            return Ok(());
        };
        if !matches!(r.feature, b"gene" | b"CDS" | b"stop_codon") {
            return Ok(());
        }
        let (s, e) = r.span()?;
        f(&r, (s + 1, e))
    })
}

fn need(r: &Record<'_>, key: &str) -> Result<String, BuildError> {
    r.attr(key)?
        .map(str::to_owned)
        .ok_or_else(|| BuildError::Input(format!("GTF: a record without {key}")))
}

/// An Ensembl id without its version.
fn unversioned(id: &str) -> String {
    id.split('.').next().unwrap_or(id).to_owned()
}

/// The index of a primary chromosome from its RefSeq accession
/// (`NC_000023.11` is chrX).
fn refseq_chrom(seq: &[u8]) -> Option<usize> {
    let n: usize = std::str::from_utf8(seq)
        .ok()?
        .strip_prefix("NC_0000")?
        .split_once('.')?
        .0
        .parse()
        .ok()?;
    (1..=CHROMS.len()).contains(&n).then(|| n - 1)
}

/// The HGNC id of a RefSeq record (`db_xref "HGNC:HGNC:7329"`), in
/// GENCODE's form (`HGNC:7329`). `db_xref` is given once per database.
fn refseq_hgnc(attrs: &[u8]) -> Option<String> {
    attrs.split(|&b| b == b';').find_map(|pair| {
        let id = pair
            .trim_ascii()
            .strip_prefix(b"db_xref \"HGNC:")?
            .strip_suffix(b"\"")?;
        std::str::from_utf8(id).ok().map(str::to_owned)
    })
}

/// The sorted intervals with those that overlap or touch joined.
fn merged(mut v: Spans) -> Spans {
    v.sort_unstable();
    let mut out: Spans = Vec::with_capacity(v.len());
    for (s, e) in v {
        match out.last_mut() {
            Some(last) if s <= last.1 + 1 => last.1 = last.1.max(e),
            _ => out.push((s, e)),
        }
    }
    out
}

/// The genes of a list under `assets/`: its first column, under a header row.
fn listed(path: &Path, into: &mut HashSet<String>) -> Result<(), BuildError> {
    let mut header = false;
    each_line(path, Utf8::Strict, |l| {
        if l.starts_with('#') || l.trim().is_empty() {
            return Ok(());
        }
        let gene = l.split('\t').next().unwrap_or("");
        if !header {
            header = true;
            return if gene == "gene" {
                Ok(())
            } else {
                Err(BuildError::Input(format!(
                    "{}: its first column is not gene",
                    path.display()
                )))
            };
        }
        into.insert(gene.to_owned());
        Ok(())
    })
}

/// The table's text and one line that sums it up.
fn build(
    mane: &Path,
    gencode: &Path,
    refseq: &Path,
    repo: &Path,
) -> Result<(String, String), BuildError> {
    let mut lists = HashSet::new();
    listed(&repo.join("assets/acmg_sf.tsv"), &mut lists)?;
    listed(&repo.join("assets/carrier_genes.tsv"), &mut lists)?;
    let mut genes: HashMap<Id, Gene> = HashMap::new();
    let mut by_ensembl: HashMap<(String, usize), Id> = HashMap::new();
    records(gencode, |r, span| {
        let (Some(c), Some(hgnc)) = (chrom_index(r.seq), r.attr("hgnc_id")?) else {
            return Ok(());
        };
        let id = (hgnc.to_owned(), c);
        let g = genes.entry(id.clone()).or_default();
        if g.symbol.is_empty() {
            g.symbol = need(r, "gene_name")?;
        }
        g.read(r.feature, span);
        if r.feature == b"gene" {
            by_ensembl.insert((unversioned(&need(r, "gene_id")?), c), id);
        }
        Ok(())
    })?;
    // GENCODE names the genes; RefSeq adds its transcripts of the same ones.
    let mut joined = 0usize;
    records(refseq, |r, span| {
        let (Some(c), Some(hgnc)) = (refseq_chrom(r.seq), refseq_hgnc(r.attrs)) else {
            return Ok(());
        };
        if let Some(g) = genes.get_mut(&(hgnc, c)) {
            joined += 1;
            g.read(r.feature, span);
        }
        Ok(())
    })?;
    if joined == 0 {
        return Err(BuildError::Data(
            "no RefSeq record has the HGNC id of a GENCODE gene".to_owned(),
        ));
    }
    let found: HashSet<&str> = genes.values().map(|g| g.symbol.as_str()).collect();
    let mut lost: Vec<&str> = lists
        .iter()
        .map(String::as_str)
        .filter(|g| !found.contains(g))
        .collect();
    if !lost.is_empty() {
        lost.sort_unstable();
        return Err(BuildError::Data(format!(
            "listed genes GENCODE does not have: {}",
            lost.join(", ")
        )));
    }
    // MANE Select: one transcript per gene. `span` is its coding sequence.
    let mut selected: BTreeMap<(usize, String), Gene> = BTreeMap::new();
    records(mane, |r, span| {
        let Some(c) = chrom_index(r.seq) else {
            return Ok(());
        };
        if r.feature != b"gene" && super::callability::has_tag(r.attrs, b"MANE_Select") {
            let id = unversioned(&need(r, "gene_id")?);
            let g = selected.entry((c, id)).or_default();
            if g.symbol.is_empty() {
                g.symbol = need(r, "gene_name")?;
            }
            g.span = Some(reach(g.span, span));
            g.read(r.feature, span);
        }
        Ok(())
    })?;
    let mut on: Vec<Vec<(&str, &str, Spans)>> = vec![Vec::new(); CHROMS.len()];
    for ((c, id), g) in &selected {
        let mut spans = merged(g.coding.clone());
        if let (Some((start, end)), [first, ..]) = (g.span, spans.as_mut_slice()) {
            first.0 = start;
            if let Some(last) = spans.last_mut() {
                last.1 = end;
            }
        }
        on[*c].push((id, &g.symbol, spans));
    }
    // (gene, chromosome, whether another gene, that gene) to its exons.
    let mut rows: BTreeMap<(&str, usize, bool, &str), Spans> = BTreeMap::new();
    let mut n_genes = 0usize;
    for (id, g) in &genes {
        let (Some((start, end)), false) = (g.span, g.coding.is_empty()) else {
            continue;
        };
        if !lists.contains(&g.symbol) {
            continue;
        }
        let before = rows.len();
        for (ensembl, symbol, spans) in &on[id.1] {
            // GENCODE and MANE can give one gene two Ensembl ids (CAST).
            if *symbol == g.symbol || by_ensembl.get(&((*ensembl).to_owned(), id.1)) == Some(id) {
                continue;
            }
            let inside: Spans = spans
                .iter()
                .copied()
                .filter(|&(s, e)| s <= end && start <= e)
                .collect();
            if !inside.is_empty() {
                rows.insert((&g.symbol, id.1, true, symbol), inside);
            }
        }
        if rows.len() > before {
            n_genes += 1;
            rows.insert(
                (&g.symbol, id.1, false, &g.symbol),
                merged(g.coding.clone()),
            );
        }
    }
    let intervals: usize = rows.values().map(Vec::len).sum();
    let summary = format!(
        "Listed genes with another gene's coding exons in their span: {n_genes}, in {} rows with {intervals} intervals",
        rows.len()
    );
    let mut text = String::from(
        "# assets/gene_overlap_exons.tsv: which of two overlapping genes a variant changes (og_summary::gene_place).\n\
         # A gene of assets/acmg_sf.tsv or assets/carrier_genes.tsv is here when another gene has MANE Select coding\n\
         # sequence inside its span. Its row with exons_of = gene holds the coding exons of every transcript of the\n\
         # gene in GENCODE 50 and NCBI RefSeq RS_2025_08, merged. Its other rows hold the MANE Select coding exons\n\
         # of each other gene that reach into the span. The stop codon is included, and each exon has 2 bases more on\n\
         # each side for the splice site, but not beyond the start and stop codon of another gene.\n\
         # exons: start-end, GRCh38, 1-based, both ends included. Written by scripts/ci/build-gene-overlap.sh;\n\
         # rebuild it there, do not edit it by hand. Sources and terms: MANE v1.5 (NCBI and EMBL-EBI) and\n\
         # GENCODE 50, open access; NCBI RefSeq RS_2025_08, no restriction on use.\n",
    );
    let _ = writeln!(text, "# {summary}.");
    text.push_str("gene\texons_of\tchrom\texons\n");
    for ((gene, c, _, of), spans) in &rows {
        let exons: Vec<String> = spans.iter().map(|(s, e)| format!("{s}-{e}")).collect();
        let _ = writeln!(text, "{gene}\t{of}\t{}\t{}", CHROMS[*c], exons.join(","));
    }
    Ok((text, summary))
}

pub(super) fn cli(args: &[String], err: &mut dyn Write) -> Result<u8, Failure> {
    let a = Args::parse(
        args,
        &["--mane", "--gencode", "--refseq", "--repo", "--out"],
        &["--check"],
    )?;
    let p = |f: &str| a.need(f).map(Path::new);
    let out = p("--out")?;
    let (text, summary) = build(p("--mane")?, p("--gencode")?, p("--refseq")?, p("--repo")?)?;
    if a.has("--check") {
        let old = std::fs::read(out).map_err(|e| super::input_error(out, &e))?;
        if old != text.as_bytes() {
            let _ = writeln!(
                err,
                "ERROR: {} is not what the downloads give; rebuild it with scripts/ci/build-gene-overlap.sh",
                out.display()
            );
            return Ok(1);
        }
        let _ = writeln!(
            err,
            "{} is what the downloads give. {summary}",
            out.display()
        );
        return Ok(0);
    }
    super::write_atomic(out, text.as_bytes())?;
    let _ = writeln!(err, "{summary}");
    Ok(0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::path::PathBuf;

    /// A (listed) has a coding exon at 100-200 in GENCODE's transcript and
    /// one at 300-320 only in RefSeq's. B's MANE exons are 180-190 and
    /// 310-400 inside A's span, and 900-950 outside. C lies apart; D (listed)
    /// has B's neighbour E only as a gene without MANE coding sequence.
    fn inputs(dir: &Path) -> [PathBuf; 4] {
        let g = |seq: &str, kind: &str, s: i64, e: i64, attrs: &str| {
            format!("{seq}\tx\t{kind}\t{s}\t{e}\t.\t+\t.\t{attrs}\n")
        };
        let gen_ = |n: u32, name: &str| {
            format!("gene_id \"ENSG{n}.3\"; gene_name \"{name}\"; hgnc_id \"HGNC:{n}\";")
        };
        let ref_ = |n: u32, name: &str| {
            format!(
                "gene_id \"{name}\"; db_xref \"GeneID:9\"; db_xref \"HGNC:HGNC:{n}\"; gene \"{name}\";"
            )
        };
        let mane = |n: u32, name: &str, tag: &str| {
            format!("gene_id \"ENSG{n}.3\"; gene_name \"{name}\"; tag \"{tag}\";")
        };
        let gencode = [
            g("chr2", "gene", 50, 500, &gen_(1, "A")),
            g("chr2", "CDS", 100, 200, &gen_(1, "A")),
            g("chr2", "stop_codon", 201, 203, &gen_(1, "A")),
            g("chr2", "gene", 170, 990, &gen_(2, "B")),
            g("chr2", "CDS", 180, 190, &gen_(2, "B")),
            g("chr3", "gene", 1, 900, &gen_(3, "C")),
            g("chr3", "CDS", 10, 20, &gen_(3, "C")),
            g("chr4", "gene", 1, 900, &gen_(4, "D")),
            g("chr4", "CDS", 10, 20, &gen_(4, "D")),
            g("chr4", "gene", 5, 50, &gen_(5, "E")),
        ]
        .concat();
        let refseq = [
            g("NC_000002.12", "gene", 50, 600, &ref_(1, "A")),
            g("NC_000002.12", "CDS", 300, 320, &ref_(1, "A")),
            g("NT_187361.1", "CDS", 1, 2, &ref_(1, "A")),
        ]
        .concat();
        let mane = [
            g("chr2", "CDS", 100, 200, &mane(1, "A", "MANE_Select")),
            // A second Ensembl id of A, as MANE has for CAST.
            g("chr2", "CDS", 110, 120, &mane(7, "A", "MANE_Select")),
            g("chr2", "CDS", 180, 190, &mane(2, "B", "MANE_Select")),
            g("chr2", "CDS", 310, 400, &mane(2, "B", "MANE_Select")),
            g("chr2", "CDS", 595, 600, &mane(2, "B", "MANE_Select")),
            g("chr2", "CDS", 900, 950, &mane(2, "B", "MANE_Select")),
            g("chr2", "stop_codon", 177, 179, &mane(2, "B", "MANE_Select")),
            g("chr2", "CDS", 60, 70, &mane(2, "B", "MANE_Plus_Clinical")),
        ]
        .concat();
        fs::create_dir_all(dir.join("assets")).unwrap();
        fs::write(dir.join("assets/acmg_sf.tsv"), "# x\ngene\ty\nA\t.\n").unwrap();
        fs::write(
            dir.join("assets/carrier_genes.tsv"),
            "gene\ty\nC\t.\nD\t.\n",
        )
        .unwrap();
        let put = |n: &str, t: String| {
            let p = dir.join(n);
            fs::write(&p, t).unwrap();
            p
        };
        [
            put("mane", mane),
            put("gencode", gencode),
            put("refseq", refseq),
            dir.to_owned(),
        ]
    }

    #[test]
    fn a_listed_gene_keeps_every_transcript_and_the_others_mane_exons_in_its_span() {
        let dir = og_io::scratch::new_dir("og-gene-overlap");
        let [m, g, r, repo] = inputs(&dir);
        let (text, summary) = build(&m, &g, &r, &repo).unwrap();
        let body: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
        // RefSeq's longer span (to 600) takes in the exon at 595. A stop codon
        // is coding; B's row has no splice site beyond its own (177).
        assert_eq!(
            body,
            [
                "gene\texons_of\tchrom\texons",
                "A\tA\tchr2\t98-205,298-322",
                "A\tB\tchr2\t177-192,308-402,593-602",
            ]
        );
        assert!(
            summary.contains(": 1, in 2 rows with 5 intervals"),
            "{summary}"
        );
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn check_goes_red_on_an_edited_table() {
        let dir = og_io::scratch::new_dir("og-gene-overlap-check");
        let paths = inputs(&dir);
        let out = dir.join("out.tsv");
        let args = |check: bool| {
            let mut v: Vec<String> = ["--mane", "--gencode", "--refseq", "--repo", "--out"]
                .iter()
                .zip(paths.iter().chain([&out]))
                .flat_map(|(f, p)| [(*f).to_owned(), p.to_string_lossy().into_owned()])
                .collect();
            v.extend(check.then(|| "--check".to_owned()));
            v
        };
        let run = |check| cli(&args(check), &mut Vec::new()).ok();
        assert_eq!(run(false), Some(0));
        assert_eq!(run(true), Some(0));
        let text = fs::read_to_string(&out).unwrap();
        fs::write(&out, text.replace("177-192", "177-193")).unwrap();
        assert_eq!(run(true), Some(1));
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_listed_gene_that_gencode_lacks_stops_the_build() {
        let dir = og_io::scratch::new_dir("og-gene-overlap-lost");
        let [m, g, r, repo] = inputs(&dir);
        fs::write(dir.join("assets/acmg_sf.tsv"), "gene\ty\nA\t.\nNOPE\t.\n").unwrap();
        let e = build(&m, &g, &r, &repo).unwrap_err();
        assert!(
            matches!(&e, BuildError::Data(m) if m.ends_with(": NOPE")),
            "{e}"
        );
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn refseq_accessions_name_the_primary_chromosomes_only() {
        assert_eq!(refseq_chrom(b"NC_000001.11"), Some(0));
        assert_eq!(refseq_chrom(b"NC_000024.10"), Some(23));
        for other in ["NC_012920.1", "NC_000025.1", "NC_000000.1", "NT_187361.1"] {
            assert_eq!(refseq_chrom(other.as_bytes()), None, "{other}");
        }
    }
}
