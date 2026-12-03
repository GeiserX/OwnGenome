//! Structural variants: the calls the report already trusts.
//!
//! - The PASS calls of step 22's consensus (`sv_merged/<run>_sv_consensus.vcf.gz`,
//!   SURVIVOR's merge of the callers), on chr1-22, X and Y. A symbolic
//!   allele's `POS` is the base before the event and `END` its last base,
//!   so the span is `[POS, END)` 0-based; an insertion is the point at
//!   `POS`; a breakend (`BND`, SURVIVOR's `TRA`) is its own base
//!   `[POS - 1, POS)` with its mate in `chrom2`/`pos2` (1-based).
//! - AnnotSV's class 4 and 5 calls (step 05), as the summary keeps them
//!   (`sections.annotsv.data.rows`): a consensus call with the same
//!   chromosome, `POS` and `END` takes its class and AnnotSV's gene; a
//!   classified call the consensus does not hold is a row of its own.
//! - Each row's gene is the first protein-coding GENCODE gene it lies on
//!   (else the first gene), unless AnnotSV named one.
//! - With the secondary findings off, a call on any gene reported only as
//!   a secondary finding is withheld, and with no GENCODE release to tell,
//!   only AnnotSV's calls (already filtered in the summary) are kept.
//! - At most [`CAP`] rows: every classified call, then the longest.

use crate::input::{self, get, list, text};
use crate::veil::first;
use crate::{Ctx, Layer, State, vcf};
use og_map::reference::chrom_index;
use std::collections::HashMap;

/// Step 22's consensus under GENOME_DIR. A row of the contract.
pub const PATH: &str = "{sample}/sv_merged/{sample}_sv_consensus.vcf.gz";

/// The most rows the explorer draws.
pub const CAP: usize = 20_000;

const STEP: &str = "22";
const NAME: &str = "Structural variants";
const CAVEAT: &str = "Short reads see deletions and duplications best; insertions and \
     breakends are often imprecise. Only calls two callers agree on (step 22) and AnnotSV's \
     class 4 and 5 calls are drawn.";

#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    /// Index into CHROMS.
    pub chrom: usize,
    pub s: u64,
    pub e: u64,
    /// DEL, DUP, INV, INS, BND, or the caller's word.
    pub kind: String,
    /// The length in bases, `None` for a breakend.
    pub len: Option<u64>,
    /// A breakend's mate.
    pub chrom2: Option<String>,
    pub pos2: Option<u64>,
    pub gene: Option<String>,
    /// How many GENCODE genes the call lies on.
    pub n_genes: usize,
    /// AnnotSV's ACMG class, when it classified the call 4 or 5.
    pub class: Option<String>,
    /// `het`, `hom`, `hemi` or `unknown`.
    pub zyg: &'static str,
    /// The step the row comes from: 22, or 05 for an AnnotSV call alone.
    pub step: &'static str,
    pub veil: Option<u32>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Sv {
    pub layer: Layer,
    pub rows: Vec<Row>,
}

/// A consensus call before it is placed: (chrom, POS, END) for AnnotSV's key.
type Key = (usize, u64, u64);

fn kind_of(info: &HashMap<&str, &str>, alt: &str) -> String {
    let k = info
        .get("SVTYPE")
        .map(|s| s.to_ascii_uppercase())
        .or_else(|| {
            alt.strip_prefix('<')
                .and_then(|a| a.strip_suffix('>'))
                .map(|a| a.split(':').next().unwrap_or(a).to_ascii_uppercase())
        })
        .unwrap_or_else(|| "BND".to_owned());
    if k == "TRA" { "BND".to_owned() } else { k }
}

/// A breakend's mate from its ALT (`N[chr2:123[`) or INFO (CHR2 and POS2 or END).
fn mate(info: &HashMap<&str, &str>, alt: &str) -> (Option<String>, Option<u64>) {
    if let Some(i) = alt.find(['[', ']']) {
        let inner = &alt[i + 1..];
        if let Some(j) = inner.find(['[', ']'])
            && let Some((c, p)) = inner[..j].rsplit_once(':')
        {
            return (Some(c.to_owned()), p.parse().ok());
        }
    }
    let pos = info.get("POS2").or_else(|| info.get("END"));
    (
        info.get("CHR2").map(|c| (*c).to_owned()),
        pos.and_then(|p| p.parse().ok()),
    )
}

/// Reads the consensus: its rows on the map's chromosomes keyed for
/// AnnotSV, and the PASS calls read on any contig.
fn consensus(path: &std::path::Path, name: &str) -> Result<(Vec<(Key, Row)>, usize), String> {
    let mut rows = Vec::new();
    let mut all = 0usize;
    vcf::records(path, name, |f| {
        if !vcf::passed(f[6]) {
            return Ok(());
        }
        all += 1;
        let Some(chrom) = chrom_index(f[0]) else {
            return Ok(());
        };
        let pos = vcf::pos(f[1], "POS")?;
        let info = vcf::info(f[7]);
        let kind = kind_of(&info, f[4]);
        let end = match info.get("END") {
            Some(e) if kind != "BND" => vcf::pos(e, "END")?,
            _ => pos,
        };
        let (s, e, len, chrom2, pos2) = match kind.as_str() {
            "BND" => {
                let (c2, p2) = mate(&info, f[4]);
                (pos - 1, pos, None, c2, p2)
            }
            "INS" => {
                let len = info
                    .get("SVLEN")
                    .and_then(|l| l.trim_start_matches('-').parse().ok());
                (pos, pos, len, None, None)
            }
            _ => {
                let e = end.max(pos + 1);
                let len = info
                    .get("SVLEN")
                    .and_then(|l| l.trim_start_matches('-').parse().ok())
                    .unwrap_or(e - pos);
                (pos, e, Some(len), None, None)
            }
        };
        let gt = vcf::sample(f).get("GT").copied();
        rows.push((
            (chrom, pos, end),
            Row {
                chrom,
                s,
                e,
                kind,
                len,
                chrom2,
                pos2,
                gene: None,
                n_genes: 0,
                class: None,
                zyg: og_map::findings::zygosity(gt),
                step: STEP,
                veil: None,
            },
        ));
        Ok(())
    })?;
    Ok((rows, all))
}

/// One AnnotSV call: its key, its row and the genes AnnotSV names.
type Classified = (Key, Row, Vec<String>);

/// AnnotSV's classified calls from the summary, and their source.
fn classified(ctx: &Ctx<'_>) -> (Vec<Classified>, Option<String>) {
    let Ok((source, data)) = input::section(ctx.summary, "annotsv") else {
        return (Vec::new(), None);
    };
    let mut out = Vec::new();
    for r in list(data, "rows") {
        let Some(place) = text(r, "sv") else { continue };
        let Some((chrom, span)) = place.split_once(':') else {
            continue;
        };
        let Some((a, b)) = span.split_once('-') else {
            continue;
        };
        let (Some(c), Ok(a), Ok(b)) = (chrom_index(chrom), a.parse::<u64>(), b.parse::<u64>())
        else {
            continue;
        };
        let genes: Vec<String> = list(r, "genes")
            .iter()
            .filter_map(|g| match g {
                pycompat::json::Value::Str(s) if !s.is_empty() => Some(s.clone()),
                _ => None,
            })
            .collect();
        let kind = text(r, "type").unwrap_or("SV").to_ascii_uppercase();
        let e = b.max(a + 1);
        let class = match get(r, "acmg_class") {
            Some(pycompat::json::Value::Str(s)) if !s.is_empty() => Some(s.clone()),
            Some(pycompat::json::Value::Int(i)) => Some(i.to_string()),
            _ => None,
        };
        let row = Row {
            chrom: c,
            s: a,
            e,
            len: Some(e - a),
            kind,
            chrom2: None,
            pos2: None,
            gene: genes.first().cloned(),
            n_genes: genes.len(),
            class,
            zyg: og_map::findings::zygosity(text(r, "gt")),
            step: "05",
            veil: None,
        };
        out.push(((c, a, b), row, genes));
    }
    (out, Some(source))
}

/// Reads the layer.
pub fn read(ctx: &Ctx<'_>) -> Sv {
    let rel = ctx.rel(PATH);
    let abs = ctx.abs(PATH);
    let (annot, annot_source) = classified(ctx);
    let mut notes: Vec<String> = Vec::new();
    let mut layer = Layer::new(STEP, NAME);
    layer.caveat = CAVEAT.to_owned();
    layer.source = rel.clone();
    // Withheld with the secondary findings off and nothing to check genes with.
    let blind = !ctx.secondary && ctx.genes.is_none();
    let (mut rows, mut all) = if blind {
        notes.push(
            "the secondary findings are off and no GENCODE release is installed to check \
             the calls' genes with, so only AnnotSV's classified calls are drawn"
                .to_owned(),
        );
        (Vec::new(), 0)
    } else if abs.is_file() {
        let name = abs
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        match consensus(&abs, &name) {
            Ok(x) => x,
            Err(note) => {
                return Sv {
                    layer: crate::unreadable(STEP, NAME, rel, note),
                    rows: Vec::new(),
                };
            }
        }
    } else if annot.is_empty() {
        let mut l = crate::missing(
            STEP,
            NAME,
            rel,
            "step 22 has not merged the structural variants yet (no consensus file)".to_owned(),
        );
        l.caveat = CAVEAT.to_owned();
        return Sv {
            layer: l,
            rows: Vec::new(),
        };
    } else {
        notes.push(
            "step 22's consensus is not there: only AnnotSV's classified calls are drawn"
                .to_owned(),
        );
        layer.source = annot_source
            .clone()
            .map_or(rel, |s| format!("{}/{s}", ctx.run));
        (Vec::new(), 0)
    };
    // Genes, and the calls withheld with the secondary findings.
    let mut kept: Vec<(Key, Row)> = Vec::with_capacity(rows.len());
    for (key, mut r) in rows.drain(..) {
        if let Some(g) = ctx.genes {
            let (label, on) = g.label(r.chrom, r.s, r.e);
            if on.iter().any(|x| ctx.withheld(&x.name)) {
                all -= 1;
                continue;
            }
            r.n_genes = on.len();
            r.gene = label;
        }
        kept.push((key, r));
    }
    let mut by_key: HashMap<Key, usize> = HashMap::new();
    for (i, (k, _)) in kept.iter().enumerate() {
        by_key.entry(*k).or_insert(i);
    }
    let mut rows: Vec<Row> = kept.into_iter().map(|(_, r)| r).collect();
    for (key, r, genes) in annot {
        if genes.iter().any(|g| ctx.withheld(g)) {
            continue;
        }
        match by_key.get(&key) {
            Some(&i) => {
                rows[i].class = r.class;
                if r.gene.is_some() {
                    rows[i].gene = r.gene;
                }
            }
            None => {
                all += 1;
                rows.push(r);
            }
        }
    }
    if rows.len() > CAP {
        rows.sort_by(|a, b| {
            (a.class.is_none(), std::cmp::Reverse(a.len), a.chrom, a.s).cmp(&(
                b.class.is_none(),
                std::cmp::Reverse(b.len),
                b.chrom,
                b.s,
            ))
        });
        let left = rows.len() - CAP;
        rows.truncate(CAP);
        notes.push(format!(
            "the explorer draws at most {CAP} calls: the {left} shortest unclassified ones are left off"
        ));
    }
    rows.sort_by(|a, b| (a.chrom, a.s, a.e, &a.kind).cmp(&(b.chrom, b.s, b.e, &b.kind)));
    for r in &mut rows {
        let own = ctx.veil.tag(r.chrom, (r.s, r.e));
        let mate = match (r.chrom2.as_deref().and_then(chrom_index), r.pos2) {
            (Some(c), Some(p)) if p >= 1 => ctx.veil.tag(c, (p - 1, p)),
            _ => None,
        };
        r.veil = first(own, mate);
    }
    let tagged = rows.iter().filter(|r| r.veil.is_some()).count();
    let count = rows.len() - tagged;
    layer.state = State::Ok;
    layer.count = count;
    layer.totals = Some((all.saturating_sub(tagged), count));
    layer.empty = Some("No structural variant passed the consensus.".to_owned());
    if !notes.is_empty() {
        layer.note = Some(notes.join("; "));
    }
    Sv { layer, rows }
}
