//! Repeat loci: ExpansionHunter's calls, as Stranger annotated them.
//!
//! Read from Stranger's VCF (step 09b, `expansion_hunter/<run>_eh_stranger.vcf`),
//! else ExpansionHunter's own (step 09, `expansion_hunter/<run>.vcf`). One
//! row per locus on chr1-22, X or Y: `POS` is the base before the repeat
//! and `END` its last base, so the span is `[POS, END)` 0-based. The allele
//! sizes are the sample's `REPCN` (one for a single X or Y), in repeat
//! units; the thresholds and status are Stranger's (`STR_NORMAL_MAX`,
//! `STR_PATHOLOGIC_MIN`, `STR_STATUS`), null where it gives none.

use crate::{Ctx, Layer, State, vcf};
use og_map::reference::chrom_index;

/// Where the calls are, in the order tried. Rows of the contract.
pub const PATHS: [&str; 2] = [
    "{sample}/expansion_hunter/{sample}_eh_stranger.vcf",
    "{sample}/expansion_hunter/{sample}.vcf",
];

const CAVEAT: &str = "Short reads size a repeat only up to about their length; a longer allele \
     is a lower bound. A status is Stranger's reading of the size against its catalogue, not a \
     diagnosis.";

#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    pub chrom: usize,
    pub s: u64,
    pub e: u64,
    /// The catalogue's locus id (`REPID`).
    pub locus: String,
    /// The GENCODE gene the locus is named after, else the one it lies on.
    pub gene: Option<String>,
    /// The repeat unit (`RU`).
    pub unit: String,
    /// The reference's count of units (`REF`).
    pub ref_units: Option<u64>,
    /// The sample's two allele sizes; the second is null on a single X or Y.
    pub a1: Option<u64>,
    pub a2: Option<u64>,
    pub normal_max: Option<u64>,
    pub path_min: Option<u64>,
    pub status: Option<String>,
    pub veil: Option<u32>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Repeats {
    pub layer: Layer,
    pub rows: Vec<Row>,
}

fn int(v: Option<&&str>) -> Option<u64> {
    v.and_then(|x| x.trim().parse::<u64>().ok())
}

/// Reads the layer.
pub fn read(ctx: &Ctx<'_>) -> Repeats {
    let (step, name) = ("09b", "Repeat loci");
    // The first file there; one that leads out of the run's folder is not
    // read, and the next is not tried in its place.
    let found = PATHS
        .iter()
        .map(|p| (ctx.rel(p), ctx.file(p)))
        .find(|(_, f)| !matches!(f, Ok(None)));
    let found = match found {
        Some((rel, Err(note))) => {
            let mut l = crate::unreadable(step, name, rel, note);
            l.caveat = CAVEAT.to_owned();
            return Repeats {
                layer: l,
                rows: Vec::new(),
            };
        }
        Some((rel, Ok(Some(abs)))) => Some((rel, abs)),
        _ => None,
    };
    let Some((rel, abs)) = found else {
        let mut l = crate::missing(
            step,
            name,
            ctx.rel(PATHS[0]),
            "step 09 has not sized the repeats yet (no ExpansionHunter VCF)".to_owned(),
        );
        l.caveat = CAVEAT.to_owned();
        return Repeats {
            layer: l,
            rows: Vec::new(),
        };
    };
    let step = if rel.ends_with("_eh_stranger.vcf") {
        "09b"
    } else {
        "09"
    };
    let file = abs
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let mut rows = Vec::new();
    let mut all = 0usize;
    let mut unresolved = false;
    let read = vcf::records(&abs, &file, |f| {
        all += 1;
        let Some(chrom) = chrom_index(f[0]) else {
            return Ok(());
        };
        let pos = vcf::pos(f[1], "POS")?;
        let info = vcf::info(f[7]);
        let end = match info.get("END") {
            Some(e) => vcf::pos(e, "END")?,
            None => pos,
        };
        let locus = info
            .get("REPID")
            .or_else(|| info.get("VARID"))
            .map_or_else(|| format!("{}:{pos}", f[0]), |x| (*x).to_owned());
        // The catalogue names most loci after their gene, and a promoter
        // repeat (UGT1A1's TA) lies outside the gene's own span: a locus
        // that is an installed gene on this chromosome is that gene.
        let (gene, on) = match ctx.genes {
            Some(g) => {
                let (label, on) = g.label(chrom, pos, end.max(pos + 1));
                let named = match g.span(&locus) {
                    Some((c, _, _)) if c == chrom => Some(locus.clone()),
                    _ => label,
                };
                (named, on.into_iter().map(|x| x.name.clone()).collect())
            }
            None => (None, Vec::new()),
        };
        // With the secondary findings off: withheld when the locus, its gene
        // or any gene across its span is secondary-only, and when no GENCODE
        // release can say which genes it lies on.
        if !ctx.secondary
            && (ctx.genes.is_none()
                || ctx.withheld(&locus)
                || gene.as_deref().is_some_and(|g| ctx.withheld(g))
                || on.iter().any(|g: &String| ctx.withheld(g)))
        {
            all -= 1;
            unresolved |= ctx.genes.is_none();
            return Ok(());
        }
        let sample = vcf::sample(f);
        let mut sizes = sample
            .get("REPCN")
            .map(|x| {
                x.split('/')
                    .map(|a| a.trim().parse::<u64>().ok())
                    .collect::<Vec<_>>()
            })
            .unwrap_or_default()
            .into_iter();
        rows.push(Row {
            chrom,
            s: pos,
            e: end.max(pos + 1),
            locus,
            gene,
            unit: info.get("RU").map_or_else(String::new, |x| (*x).to_owned()),
            ref_units: int(info.get("REF")),
            a1: sizes.next().flatten(),
            a2: sizes.next().flatten(),
            normal_max: int(info.get("STR_NORMAL_MAX")),
            path_min: int(info.get("STR_PATHOLOGIC_MIN")),
            status: info
                .get("STR_STATUS")
                .filter(|x| !x.is_empty() && **x != ".")
                .map(|x| (*x).to_owned()),
            veil: None,
        });
        Ok(())
    });
    if let Err(note) = read {
        let mut l = crate::unreadable(step, name, rel, note);
        l.caveat = CAVEAT.to_owned();
        return Repeats {
            layer: l,
            rows: Vec::new(),
        };
    }
    rows.sort_by(|a, b| (a.chrom, a.s, a.e, &a.locus).cmp(&(b.chrom, b.s, b.e, &b.locus)));
    for r in &mut rows {
        r.veil = ctx.veil.tag(r.chrom, (r.s, r.e));
        // A row a gated result tags keeps only its place and its tag, as the
        // map keeps the gated APOE finding: no locus, gene, unit, sizes,
        // thresholds or status.
        if ctx.veil.is_gated(r.veil) {
            *r = Row {
                chrom: r.chrom,
                s: r.s,
                e: r.e,
                locus: String::new(),
                gene: None,
                unit: String::new(),
                ref_units: None,
                a1: None,
                a2: None,
                normal_max: None,
                path_min: None,
                status: None,
                veil: r.veil,
            };
        }
    }
    let tagged = rows.iter().filter(|r| r.veil.is_some()).count();
    let mut layer = Layer::new(step, name);
    layer.state = State::Ok;
    layer.source = rel;
    layer.caveat = CAVEAT.to_owned();
    layer.count = rows.len() - tagged;
    layer.totals = Some((all - tagged, rows.len() - tagged));
    layer.empty = Some("ExpansionHunter sized no repeat.".to_owned());
    if unresolved {
        layer.note = Some(
            "the secondary findings are off and no GENCODE release is installed to check the \
             repeats' genes with, so none is drawn"
                .to_owned(),
        );
    }
    Repeats { layer, rows }
}
