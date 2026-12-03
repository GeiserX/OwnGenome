//! Pharmacogenes: step 27's CPIC table, as the summary holds it
//! (`sections.cpic.data.genes`: gene, diplotype, phenotype, status), each
//! placed on its gene's span in the installed GENCODE release (a chrM gene
//! on the rCRS table), with the drugs whose CPIC recommendation PharmCAT
//! matched to the call (`pharmcat/<run>.report.json`, read by `og_pgx`, the
//! parser step 27 runs).

use crate::input::{self, text};
use crate::mito::RCRS;
use crate::{Ctx, Layer, State};
use og_map::reference::CHROMS;
use og_pgx::guidance::{self, Source};
use og_pgx::report::{self, Parsed};
use pycompat::json;
use std::collections::BTreeSet;

/// PharmCAT's report under GENOME_DIR. A row of the contract.
pub const REPORT_PATH: &str = "{sample}/pharmcat/{sample}.report.json";

const STEP: &str = "27";
const NAME: &str = "Pharmacogenes";
const CAVEAT: &str = "A diplotype is PharmCAT's call from short reads; CYP2D6 and the HLA genes \
     come from their own callers. A drug listed is one with a CPIC recommendation for this \
     call: what it says is on the person's page, and only a prescriber acts on it.";

#[derive(Debug, Clone, PartialEq)]
pub struct Row {
    pub gene: String,
    /// `chr1`..`chrY`, or `chrM`; `None` with no span to place it on.
    pub chrom: Option<&'static str>,
    pub s: Option<u64>,
    pub e: Option<u64>,
    pub diplotype: String,
    pub phenotype: String,
    /// `normal`, `non-normal`, `ambiguous`, `not called` or `unclassified`.
    pub status: String,
    /// The drugs with a CPIC recommendation matched to the call, by name.
    pub drugs: Vec<String>,
    pub veil: Option<u32>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Pgx {
    pub layer: Layer,
    pub rows: Vec<Row>,
}

/// The CPIC drugs PharmCAT matched to each gene's call, or why there are none.
fn cpic_drugs(ctx: &Ctx<'_>) -> Result<std::collections::HashMap<String, Vec<String>>, String> {
    let rel = ctx.rel(REPORT_PATH);
    let Some(path) = ctx.file(REPORT_PATH)? else {
        return Err(format!("{rel} is not there, so no drug is listed"));
    };
    let text = std::fs::read_to_string(path).map_err(|e| format!("{rel}: {e}"))?;
    let data = json::loads(&text).map_err(|e| format!("{rel}: {e}"))?;
    let Parsed::Ok(calls) = report::parse_genes(&data) else {
        return Err(format!("{rel}: no gene call PharmCAT's layouts hold"));
    };
    let guide = guidance::drug_guidance(&data);
    let mut out = std::collections::HashMap::new();
    for call in calls.iter().filter(|c| !c.labels.is_empty()) {
        let Some(entries) = guide.get(&call.gene) else {
            continue;
        };
        let drugs: BTreeSet<String> = guidance::matching(call, entries)
            .into_iter()
            .filter(|g| g.source == Source::Cpic)
            .map(|g| g.drug.clone())
            .collect();
        out.insert(call.gene.clone(), drugs.into_iter().collect());
    }
    Ok(out)
}

/// Reads the layer.
pub fn read(ctx: &Ctx<'_>) -> Pgx {
    let fallback = ctx.rel("{sample}/cpic/{sample}_phenotypes.tsv");
    let (source, data) = match input::section(ctx.summary, "cpic") {
        Ok(x) => x,
        Err(why) => {
            let note = if why.is_empty() {
                ctx.summary_note.unwrap_or("no summary").to_owned()
            } else {
                why
            };
            let mut l = crate::missing(STEP, NAME, fallback, note);
            l.caveat = CAVEAT.to_owned();
            return Pgx {
                layer: l,
                rows: Vec::new(),
            };
        }
    };
    let (drugs, note) = match cpic_drugs(ctx) {
        Ok(d) => (d, None),
        Err(why) => (Default::default(), Some(why)),
    };
    let mut rows = Vec::new();
    for g in input::list(data, "genes") {
        let Some(gene) = text(g, "gene") else {
            continue;
        };
        if ctx.withheld(gene) {
            continue;
        }
        let nuclear = ctx.genes.and_then(|ix| ix.span(gene));
        let mito = RCRS.iter().find(|m| m.name == gene);
        let (chrom, s, e, tag) = match (nuclear, mito) {
            (Some((c, s, e)), _) => (Some(CHROMS[c]), Some(s), Some(e), ctx.veil.tag(c, (s, e))),
            (None, Some(m)) => (
                Some("chrM"),
                Some(m.s),
                Some(m.e),
                ctx.veil.tag_chrm((m.s, m.e)),
            ),
            (None, None) => (None, None, None, None),
        };
        // A gated finding on the gene comes first, whatever its index.
        let veil = ctx.veil.pick(tag, ctx.veil.tag_gene(gene));
        // A row a gated result tags carries no call: the map never carries
        // a gated result's text.
        let call = |k: &str| {
            if ctx.veil.is_gated(veil) {
                String::new()
            } else {
                text(g, k).unwrap_or("").to_owned()
            }
        };
        rows.push(Row {
            gene: gene.to_owned(),
            chrom,
            s,
            e,
            diplotype: call("diplotype"),
            phenotype: call("phenotype"),
            status: call("status"),
            drugs: if ctx.veil.is_gated(veil) {
                Vec::new()
            } else {
                drugs.get(gene).cloned().unwrap_or_default()
            },
            veil,
        });
    }
    let order = |r: &Row| {
        (
            r.chrom.map_or(usize::MAX, |c| {
                CHROMS.iter().position(|x| *x == c).unwrap_or(CHROMS.len())
            }),
            r.s.unwrap_or(0),
            r.gene.clone(),
        )
    };
    rows.sort_by_key(order);
    let tagged = rows.iter().filter(|r| r.veil.is_some()).count();
    // Counted from the untagged rows only, as every number of the document.
    let unplaced = rows
        .iter()
        .filter(|r| r.chrom.is_none() && r.veil.is_none())
        .count();
    let mut notes: Vec<String> = note.into_iter().collect();
    if unplaced > 0 {
        notes.push(match ctx.genes {
            Some(_) => format!("{unplaced} genes have no span in the installed GENCODE release"),
            None => "no GENCODE release is installed, so the genes have no place".to_owned(),
        });
    }
    let mut layer = Layer::new(STEP, NAME);
    layer.state = State::Ok;
    layer.source = format!("{}/{source}", ctx.run);
    layer.caveat = CAVEAT.to_owned();
    layer.count = rows.len() - tagged;
    layer.totals = Some((rows.len() - tagged, rows.len() - tagged));
    layer.empty = Some("Step 27 called no pharmacogene.".to_owned());
    if !notes.is_empty() {
        layer.note = Some(notes.join("; "));
    }
    Pgx { layer, rows }
}
