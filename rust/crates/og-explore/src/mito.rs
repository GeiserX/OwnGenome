//! The mitochondrial genome: the variants step 20 kept, the rCRS genes
//! (`data/rcrs_genes.tsv`, compiled in) and the mt haplogroup.
//!
//! Variants are the PASS records of `mito/<run>_chrM_filtered.vcf.gz`
//! (Mutect2 in mitochondrial mode), one row per alternate allele: `pos`
//! 1-based as in the VCF, and `af`, the share of reads carrying it (the
//! heteroplasmy; 1 is homoplasmic), from the sample's `AF`.

use crate::input;
use crate::{Ctx, Layer, State, vcf};
use std::sync::LazyLock;

/// Step 20's calls under GENOME_DIR. A row of the contract.
pub const PATH: &str = "{sample}/mito/{sample}_chrM_filtered.vcf.gz";

/// The rCRS length.
pub const LEN: u64 = 16_569;

const STEP: &str = "20";
const NAME: &str = "Mitochondrial genome";
const CAVEAT: &str = "Heteroplasmy is the share of reads with the change in this sample's \
     blood or saliva; other tissues can carry a different share. Sites near the start and end \
     of the circle and in the poly-C tracts are the least sure.";

/// One gene of the rCRS table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MtGene {
    pub name: String,
    /// 0-based start and exclusive end.
    pub s: u64,
    pub e: u64,
    pub strand: char,
    /// `protein`, `rRNA`, `tRNA` or `control`.
    pub kind: String,
}

/// The rCRS genes, by start.
pub static RCRS: LazyLock<Vec<MtGene>> = LazyLock::new(|| {
    include_str!("../data/rcrs_genes.tsv")
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            MtGene {
                name: f[0].to_owned(),
                s: f[1].parse().expect("rcrs_genes.tsv: a start"),
                e: f[2].parse().expect("rcrs_genes.tsv: an end"),
                strand: f[3].chars().next().unwrap_or('.'),
                kind: f[4].to_owned(),
            }
        })
        .collect()
});

/// The genes at 1-based `pos` (two where they overlap), by start.
pub fn genes_at(pos: u64) -> Vec<&'static MtGene> {
    RCRS.iter().filter(|g| g.s < pos && pos <= g.e).collect()
}

#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    /// 1-based, as in the VCF.
    pub pos: u64,
    pub reference: String,
    pub alt: String,
    /// The share of reads with the allele.
    pub af: Option<f64>,
    pub depth: Option<u64>,
    /// The rCRS genes the change touches, `,`-joined, or null in none.
    pub gene: Option<String>,
    pub veil: Option<u32>,
}

impl Row {
    /// The row of a gated result at `pos`: its place and its tag.
    fn gated(pos: u64, veil: Option<u32>) -> Row {
        Row {
            pos,
            reference: String::new(),
            alt: String::new(),
            af: None,
            depth: None,
            gene: None,
            veil,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Mito {
    pub layer: Layer,
    pub rows: Vec<Row>,
    /// The mt haplogroup step 12 placed, from the summary.
    pub haplogroup: Option<String>,
}

/// Reads the layer.
pub fn read(ctx: &Ctx<'_>) -> Mito {
    let haplogroup = input::section(ctx.summary, "haplogroup")
        .ok()
        .and_then(|(_, d)| input::text(d, "haplogroup").map(str::to_owned));
    let rel = ctx.rel(PATH);
    let found = match ctx.file(PATH) {
        Ok(f) => f,
        Err(note) => {
            let mut l = crate::unreadable(STEP, NAME, rel, note);
            l.caveat = CAVEAT.to_owned();
            return Mito {
                layer: l,
                rows: Vec::new(),
                haplogroup,
            };
        }
    };
    let Some(abs) = found else {
        let mut l = crate::missing(
            STEP,
            NAME,
            rel,
            "step 20 has not called the mitochondrial variants yet".to_owned(),
        );
        l.caveat = CAVEAT.to_owned();
        return Mito {
            layer: l,
            rows: Vec::new(),
            haplogroup,
        };
    };
    let file = abs
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let mut rows = Vec::new();
    let mut all = 0usize;
    let read = vcf::records(&abs, &file, |f| {
        if !vcf::passed(f[6]) || !matches!(f[0], "chrM" | "MT" | "M") {
            return Ok(());
        }
        let pos = vcf::pos(f[1], "POS")?;
        let sample = vcf::sample(f);
        let afs: Vec<Option<f64>> = sample
            .get("AF")
            .map(|v| {
                v.split(',')
                    .map(|x| pycompat::num::parse_float(x).ok().filter(|a| a.is_finite()))
                    .collect()
            })
            .unwrap_or_default();
        let depth = sample.get("DP").and_then(|d| d.parse().ok());
        let span_end = pos + f[3].len().saturating_sub(1) as u64;
        let gene = {
            let names: Vec<&str> = RCRS
                .iter()
                .filter(|g| g.s < span_end && pos <= g.e)
                .map(|g| g.name.as_str())
                .collect();
            (!names.is_empty()).then(|| names.join(","))
        };
        for (i, alt) in f[4].split(',').enumerate() {
            if alt == "*" || alt == "." {
                continue;
            }
            let veil = ctx.veil.tag_chrm((pos - 1, span_end));
            // Every number counts untagged rows only.
            all += usize::from(veil.is_none());
            // A row a gated result tags keeps only its place and its tag, as
            // the map keeps the gated APOE finding: no allele, no share of
            // copies, no depth, no gene (a long REF would say how far it
            // reaches); and one row per place, so no count says how many.
            if ctx.veil.is_gated(veil) {
                let row = Row::gated(pos, veil);
                if !rows.contains(&row) {
                    rows.push(row);
                }
                continue;
            }
            rows.push(Row {
                pos,
                reference: f[3].to_owned(),
                alt: alt.to_owned(),
                af: afs.get(i).copied().flatten(),
                depth,
                gene: gene.clone(),
                veil,
            });
        }
        Ok(())
    });
    if let Err(note) = read {
        let mut l = crate::unreadable(STEP, NAME, rel, note);
        l.caveat = CAVEAT.to_owned();
        return Mito {
            layer: l,
            rows: Vec::new(),
            haplogroup,
        };
    }
    rows.sort_by(|a, b| (a.pos, &a.alt).cmp(&(b.pos, &b.alt)));
    let tagged = rows.iter().filter(|r| r.veil.is_some()).count();
    let mut layer = Layer::new(STEP, NAME);
    layer.state = State::Ok;
    layer.source = rel;
    layer.caveat = CAVEAT.to_owned();
    layer.count = rows.len() - tagged;
    layer.totals = Some((all, rows.len() - tagged));
    layer.empty = Some("Step 20 kept no mitochondrial variant.".to_owned());
    Mito {
        layer,
        rows,
        haplogroup,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_rcrs_table() {
        assert_eq!(RCRS.len(), 39);
        assert_eq!(RCRS.last().unwrap().e, LEN);
        // MELAS m.3243 is in MT-TL1; m.8527 lies in both MT-ATP8 and MT-ATP6.
        let at = |p| {
            genes_at(p)
                .iter()
                .map(|g| g.name.as_str())
                .collect::<Vec<_>>()
        };
        assert_eq!(at(3243), ["MT-TL1"]);
        assert_eq!(at(8527), ["MT-ATP8", "MT-ATP6"]);
        assert_eq!(at(16569), ["MT-CR"]);
        assert_eq!(at(1), ["MT-CR"]);
        for w in RCRS.windows(2) {
            assert!(w[0].s <= w[1].s, "{} {}", w[0].name, w[1].name);
        }
    }
}
