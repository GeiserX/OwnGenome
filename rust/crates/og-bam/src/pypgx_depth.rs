//! `og pgx pypgx-depth --bam BAM --genes "G ..." --out CHECK.tsv`: is the
//! depth fit for the copy-number call pypgx makes for each of these genes
//! (step 32's `bam` genes other than CYP2D6, which has its own check, see
//! [`crate::cyp2d6`])?
//!
//! pypgx calls copy number from the read depth over a gene's region, scaled
//! by the depth over a control gene, VDR. So the check reads both from the
//! BAM: each gene's region and VDR's, as pypgx 0.26.0 defines them
//! (`pypgx/api/data/gene-table.csv`, column `GRCh38Region`), for all reads
//! and for MAPQ >= 1, and judges them with the CYP2D6 rule
//! ([`crate::cyp2d6::assess`]), VDR in the place of the flanks:
//!
//! - VDR under 10x at MAPQ >= 1: too few reads for a copy-number call;
//! - more than 40% of the reads at VDR, or at the gene (when the gene holds
//!   at least 0.15 of VDR's depth), at MAPQ 0: multi-mapped.
//!
//! The depth floor is on VDR, not on the gene: a real whole-gene deletion
//! (GSTM1, UGT2B17) empties the gene's own region.
//!
//! The depth is mosdepth's: the reads mosdepth skips by default (unmapped,
//! secondary, QC-failed, duplicate) are left out, and the two mates of a
//! proper pair count once where they overlap. Like mosdepth, only a proper
//! pair (flag 0x2) that is not supplementary is corrected: the mates of an
//! improper pair, and a supplementary piece, count in full. Writes one row
//! per gene; exit 0 whatever the verdict, 2 on unreadable input.

use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use pycompat::fmt::{fixed, fixed_below};

use crate::args::Args;
use crate::cyp2d6::{Depths, MIN_FLANK_DEPTH, Verdict, assess};
use crate::{Bam, blocks};

/// A region of pypgx 0.26.0's gene table: name, contig, 0-based half-open
/// start and end (the table's 1-based `GRCh38Region` start minus one).
type Region = (&'static str, &'static str, i64, i64);

/// The control gene pypgx scales depth by (`compute-control-statistics VDR`).
pub const CONTROL: Region = ("VDR", "chr12", 47_838_535, 47_907_994);

/// The genes pypgx 0.26.0 calls copy number for (`SV` = `TRUE`), but
/// CYP2D6.
pub const REGIONS: [Region; 12] = [
    ("CYP2A6", "chr19", 40_833_539, 40_890_447),
    ("CYP2B6", "chr19", 40_921_280, 41_028_398),
    ("CYP2E1", "chr10", 133_517_361, 133_549_123),
    ("CYP4F2", "chr19", 15_863_021, 15_913_074),
    ("G6PD", "chrX", 154_528_388, 154_550_018),
    ("GSTM1", "chr1", 109_684_815, 109_696_745),
    ("GSTT1", "chr22_KI270879v1_alt", 267_306, 281_486),
    ("SLC22A2", "chr6", 160_206_753, 160_268_821),
    ("SULT1A1", "chr16", 28_590_585, 28_625_044),
    ("UGT1A4", "chr2", 233_715_734, 233_776_300),
    ("UGT2B15", "chr4", 68_640_595, 68_676_652),
    ("UGT2B17", "chr4", 68_534_182, 68_571_527),
];

/// The status of a gene whose depth was not measured.
pub const NOT_MEASURED: &str = "not measured";

/// The reads mosdepth leaves out by default (its -F 1796).
const SKIP_FLAGS: u16 = 0x4 | 0x100 | 0x200 | 0x400;

/// A proper pair, the only pairs whose mate overlap mosdepth corrects.
const PROPER_PAIR: u16 = 0x2;

/// A supplementary alignment, which mosdepth never merges with its mate.
const SUPPLEMENTARY: u16 = 0x800;

/// The file's columns.
pub const HEADER: &str =
    "gene\tstatus\tmessage\tdepth_all\tdepth_mapq1\tcontrol_depth_all\tcontrol_depth_mapq1";

/// One read: its name, flag, MAPQ and aligned blocks.
pub struct Read {
    pub name: Vec<u8>,
    pub flag: u16,
    pub mapq: u8,
    pub blocks: Vec<(i64, i64)>,
}

/// Mean depth over `[start, end)` of the reads at `min_mapq` or more, as
/// mosdepth counts it: without the reads it skips, and the two mates of a
/// proper, non-supplementary pair (one name) once where they overlap. Every
/// other read counts in full, as mosdepth leaves it uncorrected.
pub fn mean_depth(reads: &[Read], start: i64, end: i64, min_mapq: u8) -> f64 {
    let clip = |&(s, e): &(i64, i64)| (s.max(start), e.min(end));
    let mut by_name: HashMap<&[u8], Vec<(i64, i64)>> = HashMap::new();
    let mut total = 0i64;
    for r in reads
        .iter()
        .filter(|r| r.flag & SKIP_FLAGS == 0 && r.mapq >= min_mapq)
    {
        if r.flag & PROPER_PAIR != 0 && r.flag & SUPPLEMENTARY == 0 {
            by_name
                .entry(r.name.as_slice())
                .or_default()
                .extend(r.blocks.iter().map(clip));
        } else {
            total += covered(&mut r.blocks.iter().map(clip).collect());
        }
    }
    for blocks in by_name.values_mut() {
        total += covered(blocks);
    }
    total as f64 / (end - start) as f64
}

/// The bases the blocks cover, each once.
fn covered(blocks: &mut Vec<(i64, i64)>) -> i64 {
    blocks.retain(|&(s, e)| e > s);
    blocks.sort_unstable();
    let mut total = 0;
    let mut cur: Option<(i64, i64)> = None;
    for &(s, e) in blocks.iter() {
        cur = match cur {
            Some((cs, ce)) if s <= ce => Some((cs, ce.max(e))),
            Some((cs, ce)) => {
                total += ce - cs;
                Some((s, e))
            }
            None => Some((s, e)),
        };
    }
    if let Some((cs, ce)) = cur {
        total += ce - cs;
    }
    total
}

/// The verdict and its message for one gene.
pub fn verdict(gene: &str, all: Depths, q1: Depths) -> (&'static str, String) {
    let v = assess(all, q1);
    let message = match v {
        Verdict::Ok => format!("{gene} depth is fit for a copy-number call"),
        Verdict::MultiMapped => format!(
            "{gene} copy number unreliable: reads at {gene} or at VDR, the control gene pypgx \
             scales its depth by, are multi-mapped (was this BAM aligned to a reference with ALT \
             contigs?)"
        ),
        Verdict::NoFlankDepth => format!(
            "{gene} copy number unreliable: no reads at VDR, the control gene pypgx scales its \
             depth by, so its depth cannot be compared"
        ),
        Verdict::ShallowFlanks => format!(
            "{gene} copy number unreliable (depth): VDR, the control gene pypgx scales its depth \
             by, has under 10x at MAPQ >= 1, too few reads for a copy-number call"
        ),
    };
    (v.status(), message)
}

/// The contig of a region as the BAM names it (`chr12` or `12`).
fn contig(b: &Bam, name: &str) -> Option<String> {
    [name, name.strip_prefix("chr").unwrap_or(name)]
        .into_iter()
        .find(|c| b.tid(c).is_some())
        .map(str::to_owned)
}

/// Mean depth over a region, all reads and MAPQ >= 1, or `None` when the
/// BAM has no such contig.
fn region_depth(b: &mut Bam, bam: &str, r: &Region) -> Result<Option<(f64, f64)>, String> {
    let Some(chrom) = contig(b, r.1) else {
        return Ok(None);
    };
    let mut reads = Vec::new();
    for rec in b
        .fetch(&chrom, r.2, r.3)
        .map_err(|e| format!("{bam}: {e}"))?
    {
        let rec = rec.map_err(|e| format!("{bam}: {e}"))?;
        reads.push(Read {
            name: rec.qname().to_vec(),
            flag: rec.flags(),
            mapq: rec.mapq(),
            blocks: blocks(&rec),
        });
    }
    Ok(Some((
        mean_depth(&reads, r.2, r.3, 0),
        mean_depth(&reads, r.2, r.3, 1),
    )))
}

/// The control gene's depth at MAPQ >= 1, the one the verdict compares with
/// [`MIN_FLANK_DEPTH`]: a depth under it never reads as it.
fn control_cell(depth: Option<f64>) -> String {
    depth.map_or_else(
        || NOT_MEASURED.to_owned(),
        |d| fixed_below(d, 2, MIN_FLANK_DEPTH),
    )
}

fn check(bam: &str, genes: &str, out: &str) -> Result<String, String> {
    let mut b = Bam::open(Path::new(bam)).map_err(|e| format!("{bam}: {e}"))?;
    let control = region_depth(&mut b, bam, &CONTROL)?;
    let mut text = format!("{HEADER}\n");
    let mut said = String::new();
    for gene in genes.split_whitespace() {
        let region = REGIONS.iter().find(|r| r.0 == gene);
        let depth = match region {
            Some(r) => region_depth(&mut b, bam, r)?,
            None => None,
        };
        let (status, message, d) = match (region, depth, control) {
            (None, _, _) => (
                NOT_MEASURED,
                format!("{gene} copy number not checked: og has no region for {gene}"),
                None,
            ),
            (Some(r), None, _) => (
                NOT_MEASURED,
                format!("{gene} copy number not checked: the BAM has no {}", r.1),
                None,
            ),
            (Some(_), Some(_), None) => (
                NOT_MEASURED,
                format!(
                    "{gene} copy number not checked: the BAM has no {}",
                    CONTROL.1
                ),
                None,
            ),
            (Some(_), Some(g), Some(c)) => {
                let (s, m) = verdict(
                    gene,
                    Depths {
                        gene: g.0,
                        flank: c.0,
                    },
                    Depths {
                        gene: g.1,
                        flank: c.1,
                    },
                );
                (s, m, Some(g))
            }
        };
        let cell = |v: Option<f64>| v.map_or_else(|| NOT_MEASURED.to_owned(), |v| fixed(v, 2));
        text.push_str(&format!(
            "{gene}\t{status}\t{message}\t{}\t{}\t{}\t{}\n",
            cell(d.map(|d| d.0)),
            cell(d.map(|d| d.1)),
            cell(control.map(|c| c.0)),
            control_cell(control.map(|c| c.1)),
        ));
        said.push_str(&format!("  {gene}: {status}: {message}\n"));
    }
    og_io::write_atomic(out, text.as_bytes()).map_err(|e| format!("cannot write {out}: {e}"))?;
    Ok(format!("pypgx depth check:\n{said}"))
}

/// `og pgx pypgx-depth ARGS`.
pub fn cli(argv: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let run = || -> Result<String, String> {
        let a = Args::parse(argv, &["--bam", "--genes", "--out"], &[])?;
        check(
            a.required("--bam")?,
            a.required("--genes")?,
            a.required("--out")?,
        )
    };
    match run() {
        Ok(text) => {
            let _ = out.write_all(text.as_bytes());
            0
        }
        Err(e) => {
            let _ = writeln!(
                err,
                "usage: og pgx pypgx-depth --bam BAM --genes \"GENE ...\" --out OUT\nog: error: {e}"
            );
            2
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(name: &str, flag: u16, mapq: u8, blocks: &[(i64, i64)]) -> Read {
        Read {
            name: name.as_bytes().to_vec(),
            flag,
            mapq,
            blocks: blocks.to_vec(),
        }
    }

    #[test]
    fn overlapping_mates_count_once_and_skipped_reads_not_at_all() {
        let reads = [
            read("a", 0x3, 60, &[(0, 10)]),
            read("a", 0x3, 60, &[(5, 15)]),
            read("b", 0, 0, &[(0, 10)]),
            read("c", 0x400, 60, &[(0, 10)]),
            read("d", 0x100, 60, &[(0, 10)]),
        ];
        // a: 15 bases over [0, 20); b at MAPQ 0 only.
        assert_eq!(mean_depth(&reads, 0, 20, 0), 25.0 / 20.0);
        assert_eq!(mean_depth(&reads, 0, 20, 1), 15.0 / 20.0);
        // Clipped to the region.
        assert_eq!(mean_depth(&reads, 10, 20, 1), 5.0 / 10.0);
    }

    #[test]
    fn improper_mates_and_supplementary_pieces_count_in_full() {
        let reads = [
            // An improper pair (no 0x2) whose mates overlap over [5, 10).
            read("e", 0x41, 60, &[(0, 10)]),
            read("e", 0x91, 60, &[(5, 15)]),
            // A proper pair's primary and a supplementary piece of one mate.
            read("f", 0x63, 60, &[(0, 10)]),
            read("f", 0x803, 60, &[(5, 15)]),
        ];
        // Like mosdepth, neither is merged: 4 x 10 bases.
        assert_eq!(mean_depth(&reads, 0, 20, 0), 40.0 / 20.0);
        // A proper pair still counts once where its mates overlap.
        let proper = [
            read("g", 0x63, 60, &[(0, 10)]),
            read("g", 0x93, 60, &[(5, 15)]),
        ];
        assert_eq!(mean_depth(&proper, 0, 20, 0), 15.0 / 20.0);
    }

    #[test]
    fn a_shallow_control_makes_every_gene_unreliable() {
        let d = |gene, flank| Depths { gene, flank };
        let (s, m) = verdict("CYP2B6", d(30.0, 6.0), d(30.0, 6.0));
        assert_eq!(s, "unreliable");
        assert!(m.contains("under 10x at MAPQ >= 1"), "{m}");
        // Just under the floor: the verdict and the depth beside it agree.
        assert_eq!(
            verdict("CYP2B6", d(30.0, 30.0), d(29.0, 9.996)).0,
            "unreliable"
        );
        assert_eq!(control_cell(Some(9.996)), "9.99");
        assert_eq!(control_cell(Some(10.0)), "10.00");
        assert_eq!(control_cell(None), NOT_MEASURED);
        // A whole-gene deletion: no reads at the gene, VDR fine.
        assert_eq!(verdict("GSTM1", d(0.0, 30.0), d(0.0, 29.0)).0, "ok");
        // Multi-mapped reads at the gene itself.
        let (s, m) = verdict("UGT2B17", d(30.0, 30.0), d(12.0, 29.0));
        assert_eq!(s, "unreliable");
        assert!(m.contains("multi-mapped"), "{m}");
        assert_eq!(verdict("CYP2B6", d(31.0, 30.0), d(30.0, 29.0)).0, "ok");
    }

    /// A sorted, indexed BAM with chr12 and chr19 and 100 bp reads over
    /// VDR's region, one starting every `step` bases.
    fn bam_with_vdr(dir: &std::path::Path, step: usize) -> String {
        use rust_htslib::bam::record::{Cigar, CigarString};
        use rust_htslib::bam::{Format, Header, Writer, header::HeaderRecord};
        let mut h = Header::new();
        for (sn, ln) in [("chr12", 133_275_309_i64), ("chr19", 58_617_616)] {
            let mut sq = HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", sn).push_tag(b"LN", ln);
            h.push_record(&sq);
        }
        let path = dir.join(format!("vdr-{step}.bam"));
        {
            let mut w = Writer::from_path(&path, &h, Format::Bam).unwrap();
            let cigar = CigarString(vec![Cigar::Match(100)]);
            let seq = vec![b'A'; 100];
            let qual = vec![30u8; 100];
            for (i, pos) in (CONTROL.2..CONTROL.3 - 100).step_by(step).enumerate() {
                let mut r = rust_htslib::bam::Record::new();
                r.set(format!("r{i}").as_bytes(), Some(&cigar), &seq, &qual);
                r.set_tid(0);
                r.set_pos(pos);
                r.set_mapq(60);
                r.set_mtid(-1);
                r.set_mpos(-1);
                r.set_flags(0);
                w.write(&r).unwrap();
            }
        }
        rust_htslib::bam::index::build(&path, None, rust_htslib::bam::index::Type::Bai, 1).unwrap();
        path.to_string_lossy().into_owned()
    }

    #[test]
    fn the_check_reads_the_bam() {
        let dir = std::env::temp_dir().join(format!("og-pypgx-depth-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let out = dir.join("check.tsv");
        let o = out.to_str().unwrap();
        let rows = |bam: &str| {
            check(bam, "CYP2B6 GSTT1 NOPE", o).unwrap();
            std::fs::read_to_string(&out)
                .unwrap()
                .lines()
                .skip(1)
                .map(|l| l.split('\t').take(2).collect::<Vec<_>>().join(" "))
                .collect::<Vec<_>>()
        };
        // About 4x at VDR: too few reads for any gene.
        assert_eq!(
            rows(&bam_with_vdr(&dir, 25)),
            [
                "CYP2B6 unreliable",
                "GSTT1 not measured",
                "NOPE not measured"
            ]
        );
        // About 12.5x at VDR; no reads at CYP2B6 (a deletion) still passes.
        assert_eq!(rows(&bam_with_vdr(&dir, 8))[0], "CYP2B6 ok");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A sorted, indexed BAM over VDR's region: a uniquely mapped 100 bp
    /// read (MAPQ 60, unpaired) every 3 bases, about 33x, and an improper
    /// pair at MAPQ 0 every 6 bases whose two mates lie on each other
    /// (flags 0x41 and 0x91), about 33x more when each mate counts.
    fn bam_with_improper_pairs(dir: &std::path::Path) -> String {
        use rust_htslib::bam::record::{Cigar, CigarString};
        use rust_htslib::bam::{Format, Header, Writer, header::HeaderRecord};
        let mut h = Header::new();
        for (sn, ln) in [("chr12", 133_275_309_i64), ("chr19", 58_617_616)] {
            let mut sq = HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", sn).push_tag(b"LN", ln);
            h.push_record(&sq);
        }
        let path = dir.join("vdr-improper.bam");
        {
            let mut w = Writer::from_path(&path, &h, Format::Bam).unwrap();
            let cigar = CigarString(vec![Cigar::Match(100)]);
            let seq = vec![b'A'; 100];
            let qual = vec![30u8; 100];
            let mut put = |name: String, pos: i64, flag: u16, mapq: u8, mate: i64| {
                let mut r = rust_htslib::bam::Record::new();
                r.set(name.as_bytes(), Some(&cigar), &seq, &qual);
                r.set_tid(0);
                r.set_pos(pos);
                r.set_mapq(mapq);
                r.set_mtid(if mate < 0 { -1 } else { 0 });
                r.set_mpos(mate);
                r.set_flags(flag);
                w.write(&r).unwrap();
            };
            for pos in CONTROL.2..CONTROL.3 - 100 {
                let at = pos - CONTROL.2;
                if at % 3 == 0 {
                    put(format!("u{pos}"), pos, 0, 60, -1);
                }
                if at % 6 == 0 {
                    put(format!("m{pos}"), pos, 0x41, 0, pos);
                    put(format!("m{pos}"), pos, 0x91, 0, pos);
                }
            }
        }
        rust_htslib::bam::index::build(&path, None, rust_htslib::bam::index::Type::Bai, 1).unwrap();
        path.to_string_lossy().into_owned()
    }

    /// Improper pairs at MAPQ 0 are what a multi-mapped region gives. Their
    /// mates count in full in the all-reads depth, as in mosdepth: about 33x
    /// of 67x at VDR is at MAPQ >= 1, a share under 0.6, so CYP2B6 is
    /// unreliable. Merged as one read each, the all-reads depth would read
    /// about 50x and the share 0.67, and the check would pass the gene.
    #[test]
    fn improper_multi_mapped_pairs_at_vdr_make_the_gene_unreliable() {
        let dir = std::env::temp_dir().join(format!("og-pypgx-improper-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let bam = bam_with_improper_pairs(&dir);
        let mut b = Bam::open(Path::new(&bam)).unwrap();
        let (all, q1) = region_depth(&mut b, &bam, &CONTROL).unwrap().unwrap();
        assert!((q1 - 33.3).abs() < 0.5, "MAPQ >= 1: {q1}");
        assert!((all - 66.6).abs() < 1.0, "all reads: {all}");
        let out = dir.join("check.tsv");
        check(&bam, "CYP2B6", out.to_str().unwrap()).unwrap();
        let text = std::fs::read_to_string(&out).unwrap();
        let row: Vec<&str> = text.lines().nth(1).unwrap().split('\t').collect();
        assert_eq!(row[..2], ["CYP2B6", "unreliable"], "{text}");
        assert!(row[2].contains("multi-mapped"), "{text}");
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn the_regions_are_pypgx_genes_but_cyp2d6_once_each() {
        let mut names: Vec<&str> = REGIONS.iter().map(|r| r.0).collect();
        names.sort_unstable();
        names.dedup();
        assert_eq!(names.len(), REGIONS.len());
        assert!(!names.contains(&"CYP2D6"));
        assert!(REGIONS.iter().all(|r| r.2 < r.3));
    }
}
