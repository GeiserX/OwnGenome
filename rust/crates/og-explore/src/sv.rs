//! Structural variants: the calls the report already trusts.
//!
//! - The PASS calls of step 22's consensus (`sv_merged/<run>_sv_consensus.vcf.gz`,
//!   SURVIVOR's merge of the callers), on chr1-22, X and Y. A symbolic
//!   allele's `POS` is the base before the event and `END` its last base,
//!   so the span is `[POS, END)` 0-based; an insertion is the point at
//!   `POS`; a breakend (`BND`, SURVIVOR's `TRA`) is its own base
//!   `[POS - 1, POS)` with its mate in `chrom2`/`pos2` (1-based). The mate
//!   is SURVIVOR's validated INFO (`CHR2`, and `POS2` else `END`, as step
//!   22's consensus check reads a record), else the ALT's `N[chr:pos[`.
//! - The copies: step 22's sample columns are its callers. A call is on one
//!   copy (`het`), both (`hom`) or the single copy (`hemi`: chrY, and a
//!   male's chrX, outside the pseudoautosomal regions, where `1` and `1/1`
//!   both mean that copy) only when every caller that gives a genotype gives
//!   the same one; callers that differ give `disagree` (a haploid `1` beside
//!   a `1/1` on two copies too), and none at all `unknown`.
//! - AnnotSV's class 4 and 5 calls (step 05), as the summary keeps them
//!   (`sections.annotsv.data.rows`): a consensus call with the same
//!   chromosome, `POS` and `END` takes its class and AnnotSV's gene; a
//!   classified call the consensus does not hold is a row of its own.
//! - Each row's gene is the first protein-coding GENCODE gene it lies on
//!   (else the first gene), unless AnnotSV named one.
//! - With the secondary findings off, a call on any gene reported only as
//!   a secondary finding is withheld (a breakend by either of its ends),
//!   and with no GENCODE release to tell, only AnnotSV's calls (already
//!   filtered in the summary) are kept. An AnnotSV call is checked the same
//!   way (its genes, and every GENCODE gene across its span), and one with
//!   the key and kind of a withheld consensus call (or a kind no kept call
//!   at that key has) is withheld with it.
//! - A row a gated result (APOE) tags keeps only its place and its tag,
//!   one row per place; a breakend tagged by its mate alone is placed there.
//! - Rows are tagged first; then at most [`CAP`] untagged rows are kept
//!   (every classified call, then the longest), so a tagged row never takes
//!   a visible row's place and no count includes one.

use crate::input::{self, get, list, text};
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
    /// `het`, `hom`, `hemi`, `disagree` (the callers give different
    /// genotypes) or `unknown`.
    pub zyg: &'static str,
    /// The step the row comes from: 22, or 05 for an AnnotSV call alone.
    pub step: &'static str,
    pub veil: Option<u32>,
}

impl Row {
    /// The row of a gated result: its place and its tag, nothing of the call.
    fn gated(chrom: usize, s: u64, e: u64, veil: Option<u32>) -> Row {
        Row {
            chrom,
            s,
            e,
            kind: String::new(),
            len: None,
            chrom2: None,
            pos2: None,
            gene: None,
            n_genes: 0,
            class: None,
            zyg: "",
            step: "",
            veil,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Sv {
    pub layer: Layer,
    pub rows: Vec<Row>,
}

/// A consensus call before it is placed: (chrom, POS, END) for AnnotSV's key.
type Key = (usize, u64, u64);

/// What a call is at its key besides its place: its kind (as [`same_kind`]
/// compares it) and a breakend's mate.
type Event = (String, Option<String>, Option<u64>);

/// A kind as AnnotSV and the consensus both spell it: SURVIVOR's `TRA` is
/// a breakend, and `DUP:TANDEM` a duplication.
fn same_kind(kind: &str) -> String {
    let k = kind.split(':').next().unwrap_or(kind).to_ascii_uppercase();
    if k == "TRA" { "BND".to_owned() } else { k }
}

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

/// A breakend's mate: SURVIVOR's INFO (`CHR2`, and `POS2` else `END`) when
/// it names a chromosome of the map and a 1-based position, as step 22's
/// consensus check reads it; else the ALT's `N[chr2:123[`.
fn mate(info: &HashMap<&str, &str>, alt: &str) -> (Option<String>, Option<u64>) {
    let at = |p: &str| p.trim().parse::<u64>().ok().filter(|&p| p >= 1);
    if let Some(c) = info.get("CHR2").filter(|c| chrom_index(c).is_some())
        && let Some(p) = info
            .get("POS2")
            .or_else(|| info.get("END"))
            .and_then(|p| at(p))
    {
        return (Some((*c).to_owned()), Some(p));
    }
    if let Some(i) = alt.find(['[', ']']) {
        let inner = &alt[i + 1..];
        if let Some(j) = inner.find(['[', ']'])
            && let Some((c, p)) = inner[..j].rsplit_once(':')
        {
            return (Some(c.to_owned()), at(p));
        }
    }
    (None, None)
}

/// GRCh38's pseudoautosomal regions, 0-based (`assets/par_grch38.bed`):
/// two copies there, a male's too.
const PAR: [(&str, u64, u64); 4] = [
    ("chrX", 10_000, 2_781_479),
    ("chrX", 155_701_382, 156_030_895),
    ("chrY", 10_000, 2_781_479),
    ("chrY", 56_887_902, 57_217_415),
];

/// True where the genome has one copy at 0-based `s`: chrY outside the
/// pseudoautosomal regions, and a male's chrX outside them.
fn one_copy(chrom: &str, s: u64, sex: og_map::facts::Sex) -> bool {
    let par = PAR.iter().any(|&(c, a, b)| c == chrom && a <= s && s < b);
    !par && (chrom == "chrY" || (chrom == "chrX" && sex == og_map::facts::Sex::Male))
}

/// One caller's genotype: `het`, `hom`, `hemi` (the one copy carries it),
/// `one` (a one-copy `1` where the genome has two), or `None` for no call
/// and the reference alone. Where there is one copy, `1/1` is that copy.
fn genotype(gt: Option<&str>, single: bool) -> Option<&'static str> {
    let g = gt.unwrap_or("").trim();
    if !g.contains(['/', '|']) {
        let alt = g.parse::<u32>().is_ok_and(|a| a >= 1);
        return alt.then_some(if single { "hemi" } else { "one" });
    }
    match og_map::findings::zygosity(Some(g)) {
        "unknown" => None,
        "hom" if single => Some("hemi"),
        z => Some(z),
    }
}

/// The copies a call is on, from every sample column (step 22's are its
/// callers): one answer when every caller with a genotype gives it, each
/// caller's GT read as it is (a haploid `1` too).
fn copies(f: &[&str], single: bool) -> &'static str {
    let Some(keys) = f.get(8) else {
        return "unknown";
    };
    let Some(gt) = keys.split(':').position(|k| k == "GT") else {
        return "unknown";
    };
    let mut seen: Option<&'static str> = None;
    for col in f.iter().skip(9) {
        let Some(z) = genotype(col.split(':').nth(gt), single) else {
            continue;
        };
        match seen {
            None => seen = Some(z),
            Some(x) if x == z => {}
            Some(_) => return "disagree",
        }
    }
    // A one-copy call where the genome has two says nothing of the copies.
    match seen {
        Some("one") | None => "unknown",
        Some(z) => z,
    }
}

/// Reads the consensus: its rows on the map's chromosomes keyed for
/// AnnotSV, and the PASS calls read on any contig.
fn consensus(
    path: &std::path::Path,
    name: &str,
    sex: og_map::facts::Sex,
) -> Result<(Vec<(Key, Row)>, usize), String> {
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
                zyg: copies(f, one_copy(og_map::reference::CHROMS[chrom], s, sex)),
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
    } else if let Some(abs) = match ctx.file(PATH) {
        Ok(f) => f,
        Err(note) => {
            let mut l = crate::unreadable(STEP, NAME, rel, note);
            l.caveat = CAVEAT.to_owned();
            return Sv {
                layer: l,
                rows: Vec::new(),
            };
        }
    } {
        let name = abs
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        match consensus(&abs, &name, ctx.sex) {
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
    // Genes, and the calls withheld with the secondary findings. A withheld
    // call's key, kind and mate are kept: AnnotSV's row of the same call
    // must not bring it back, and another call at the same place (an
    // insertion beside a breakend) keeps its class.
    let mut rejected: HashMap<Key, Vec<Event>> = HashMap::new();
    let mut kept: Vec<(Key, Row)> = Vec::with_capacity(rows.len());
    for (key, mut r) in rows.drain(..) {
        if let Some(g) = ctx.genes {
            let (label, on) = g.label(r.chrom, r.s, r.e);
            // A breakend's other end lies on genes too.
            let other = match (r.chrom2.as_deref().and_then(chrom_index), r.pos2) {
                (Some(c), Some(p)) => g.overlapping(c, p - 1, p),
                _ => Vec::new(),
            };
            if on.iter().chain(&other).any(|x| ctx.withheld(&x.name)) {
                all -= 1;
                rejected.entry(key).or_default().push((
                    same_kind(&r.kind),
                    r.chrom2.clone(),
                    r.pos2,
                ));
                continue;
            }
            r.n_genes = on.len();
            r.gene = label;
        }
        kept.push((key, r));
    }
    let mut by_key: HashMap<Key, usize> = HashMap::new();
    let mut by_kind: HashMap<(Key, String), usize> = HashMap::new();
    for (i, (k, r)) in kept.iter().enumerate() {
        by_key.entry(*k).or_insert(i);
        by_kind.entry((*k, same_kind(&r.kind))).or_insert(i);
    }
    let mut rows: Vec<Row> = kept.into_iter().map(|(_, r)| r).collect();
    for (key, r, genes) in annot {
        // The same check as a consensus call's: AnnotSV's genes, and every
        // GENCODE gene across its span.
        let on_withheld = ctx.genes.is_some_and(|g| {
            g.overlapping(r.chrom, r.s, r.e)
                .iter()
                .any(|x| ctx.withheld(&x.name))
        });
        // AnnotSV's row is a withheld call's when the kinds agree (and the
        // mates, when the row names one); a row whose kind matches no kept
        // call at a place where one was withheld may be that call too.
        let kind = same_kind(&r.kind);
        let same = by_kind.get(&(key, kind.clone())).copied();
        let was_withheld = rejected.get(&key).is_some_and(|events| {
            same.is_none()
                || events.iter().any(|(k, c2, p2)| {
                    *k == kind && (r.chrom2.is_none() || (&r.chrom2, r.pos2) == (c2, *p2))
                })
        });
        if was_withheld || on_withheld || genes.iter().any(|g| ctx.withheld(g)) {
            continue;
        }
        match same.or_else(|| by_key.get(&key).copied()) {
            Some(i) => {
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
    for r in &mut rows {
        let own = ctx.veil.tag(r.chrom, (r.s, r.e));
        let mate_at = match (r.chrom2.as_deref().and_then(chrom_index), r.pos2) {
            (Some(c), Some(p)) if p >= 1 => Some((c, p - 1, p)),
            _ => None,
        };
        let mate = mate_at.and_then(|(c, s, e)| ctx.veil.tag(c, (s, e)));
        r.veil = ctx.veil.pick(own, mate);
        // A row a gated result tags keeps only its place and its tag, as the
        // map keeps the gated APOE finding. A breakend tagged by its mate
        // alone is placed on the mate, so it names no other place either.
        if ctx.veil.is_gated(r.veil) {
            let (chrom, s, e) = match mate_at {
                Some(m) if own != r.veil => m,
                _ => (r.chrom, r.s, r.e),
            };
            *r = Row::gated(chrom, s, e, r.veil);
        }
    }
    // The cap counts and drops untagged rows only: a tagged row is never
    // drawn while closed, so it must not push a visible row out. (The page
    // caps what it draws again once it knows which tags are open.)
    let (mut rows, mut tagged_rows): (Vec<Row>, Vec<Row>) =
        rows.into_iter().partition(|r| r.veil.is_none());
    let all = all.saturating_sub(tagged_rows.len());
    // One gated row per place: no count says how many calls lie there.
    tagged_rows.sort_by(|a, b| (a.chrom, a.s, a.e, a.veil).cmp(&(b.chrom, b.s, b.e, b.veil)));
    tagged_rows.dedup_by(|a, b| a == b && ctx.veil.is_gated(a.veil));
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
            "{left} calls not drawn (the explorer draws at most {CAP}; classified calls and the longest first)"
        ));
    }
    let tagged = tagged_rows.len();
    rows.extend(tagged_rows);
    rows.sort_by(|a, b| (a.chrom, a.s, a.e, &a.kind).cmp(&(b.chrom, b.s, b.e, &b.kind)));
    let count = rows.len() - tagged;
    layer.state = State::Ok;
    layer.count = count;
    layer.totals = Some((all, count));
    layer.empty = Some("No structural variant passed the consensus.".to_owned());
    if !notes.is_empty() {
        layer.note = Some(notes.join("; "));
    }
    Sv { layer, rows }
}
