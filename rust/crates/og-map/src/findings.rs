//! The findings layer: each finding of the results body with a place on
//! the map.
//!
//! - A finding's `viewer` (`chrom:pos` or `chrom:start-end`, 1-based, the
//!   page's reads link) places it: a position is `[pos - 1, pos)`, a span
//!   `[start - 1, end)`. The `chr` prefix may be left out.
//! - Without a usable `viewer`, a finding that names a gene is placed on
//!   that gene's span, read from the GENCODE genes file the gene layer
//!   reads (`genes::parse_gtf`): medicine genes, HLA, LPA, a gene-level
//!   result. A name on several chromosomes takes the first in map order.
//! - A finding with neither is not on the map. The layer note counts those
//!   that no closed result hides; a closable one is left out of every count.
//! - The layer's count and totals take the rows with no veil tag only: a
//!   closable finding, and an open one over a closable one's span, are in
//!   no number.
//! - `zyg` comes from the finding's own `Genotype` evidence, else `unknown`:
//!   no VCF is read for a label.

use crate::facts::{self, Facts, Finding, Sex};
use crate::genes;
use crate::reference::{CHROMS, Reference, chrom_index};
use crate::veil::{self, Veil};
use crate::{Layer, State, text};
use std::collections::{HashMap, HashSet};
use std::path::Path;

/// One finding on the map.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Row {
    /// Its index in the page's order of the findings.
    pub order: usize,
    pub finding: Finding,
    /// Index into [`CHROMS`].
    pub chrom: usize,
    /// The 1-based position of a finding placed at one base, else `None`.
    pub pos: Option<u64>,
    /// 0-based start.
    pub s: u64,
    /// Exclusive end.
    pub e: u64,
    /// `het`, `hom`, `hemi` or `unknown`; `het-caller`, `hom-caller`,
    /// `hemi-caller` or `caller` (copy number unresolved) for a caller's
    /// call to confirm ([`copy_word`]).
    pub zyg: &'static str,
}

impl Row {
    /// The place as the reads viewer takes it: 1-based and inclusive.
    pub fn reads(&self) -> String {
        match self.pos {
            Some(p) => format!("{}:{p}", CHROMS[self.chrom]),
            None => format!("{}:{}-{}", CHROMS[self.chrom], self.s + 1, self.e),
        }
    }

    /// The finding's page, relative to the person's page.
    pub fn href(&self) -> String {
        format!("finding/{}/", self.finding.id)
    }

    /// The sentence the map shows for it.
    pub fn phrase(&self) -> String {
        let f = &self.finding;
        match (&f.gate, &f.gene) {
            (Some(_), Some(g)) => text::gated_phrase(g, CHROMS[self.chrom]),
            _ => text::finding_phrase(&f.level, &f.title, CHROMS[self.chrom]),
        }
    }
}

impl veil::Span for Row {
    fn chrom(&self) -> usize {
        self.chrom
    }
    fn span(&self) -> (u64, u64) {
        (self.s, self.e)
    }
}

/// The layer, its rows sorted by chromosome and start, and the veil of
/// its closable findings.
#[derive(Debug, Clone, PartialEq)]
pub struct Placed {
    pub layer: Layer,
    pub rows: Vec<Row>,
    pub veil: Veil,
}

/// `chrom:pos` or `chrom:start-end` (1-based, commas and spaces ignored)
/// as (chromosome, 0-based start, end, the position of a single base).
pub fn locus(v: &str) -> Option<(usize, u64, u64, Option<u64>)> {
    let v: String = v.chars().filter(|c| !matches!(c, ',' | ' ')).collect();
    let (chrom, at) = v.split_once(':')?;
    let chrom = if chrom.starts_with("chr") {
        chrom_index(chrom)
    } else {
        chrom_index(&format!("chr{chrom}"))
    }?;
    let num = |x: &str| x.parse::<u64>().ok().filter(|&n| n >= 1);
    match at.split_once('-') {
        Some((a, b)) => {
            let (a, b) = (num(a)?, num(b)?);
            (b >= a).then_some((chrom, a - 1, b, None))
        }
        None => {
            let p = num(at)?;
            Some((chrom, p - 1, p, Some(p)))
        }
    }
}

/// The regions of a `scope.intervals` on the map, as DeepVariant's
/// `--regions` takes them, separated by spaces (`chr17`,
/// `chr17:7,661,779-7,687,538`, 1-based and inclusive). `None` when there
/// are none, or when one is not a chromosome of the map or a span on one (a
/// BED file, another contig): then the map cannot tell which stretches were
/// called. The mitochondrion is left out, as it has no row on the map.
pub fn parse_intervals(list: &str, reference: &Reference) -> Option<Vec<(usize, u64, u64)>> {
    let mut out = Vec::new();
    for region in list.split_whitespace() {
        // The chromosome comes before any `:`, so a span on the
        // mitochondrion (`chrM:1-100`) is left out like the whole contig.
        let bare = region.trim_start_matches("chr");
        if matches!(bare.split(':').next(), Some("M" | "MT")) {
            continue;
        }
        let (c, s, e) = if region.contains(':') {
            let (c, s, e, _) = locus(region)?;
            (c, s, e)
        } else {
            (chrom_index(&format!("chr{bare}"))?, 0, u64::MAX)
        };
        let len = reference.chroms.get(c)?.len;
        if s >= len {
            return None;
        }
        out.push((c, s, e.min(len)));
    }
    if out.is_empty() {
        return None;
    }
    out.sort_unstable();
    Some(out)
}

/// Use the reports' span and genotype rule for SVs. Keep the unconfirmed
/// caller label even when no single copy count follows from the call.
pub fn copy_word(f: &Finding, sex: Sex) -> &'static str {
    use og_io::SvGenotype::*;
    if !f.genotype_caveat {
        return zygosity(f.genotype.as_deref());
    }
    let copies = f.viewer.as_deref().and_then(|v| sv_copies(v, sex));
    match og_io::sv_genotype(f.genotype.as_deref().unwrap_or_default(), copies) {
        Heterozygous => "het-caller",
        Hemizygous => "hemi-caller",
        Homozygous => "hom-caller",
        NotCalled | NoAlt => "unknown",
        Single | Partial | DifferentAlts | Unresolved => "caller",
    }
}

/// The copies a person carries over an SV whose viewer place is
/// `chrom:SV_start-SV_end`: SV_start is the VCF POS, the base before the
/// event, so the event spans SV_start + 1 to SV_end.
fn sv_copies(viewer: &str, sex: Sex) -> Option<u8> {
    let (chrom, s0, e, _) = locus(viewer)?;
    let (lo, hi) = (s0 + 2, e.max(s0 + 2));
    let male = match sex {
        Sex::Male => Some(true),
        Sex::Female => Some(false),
        Sex::Unknown => None,
    };
    og_io::copies(CHROMS[chrom].as_bytes(), lo, hi, male)
}

/// The zygosity word of a genotype as the results body writes it.
pub fn zygosity(genotype: Option<&str>) -> &'static str {
    let g = genotype.unwrap_or("").trim().to_ascii_lowercase();
    match g.as_str() {
        "het" | "heterozygous" | "0/1" | "0|1" | "1|0" | "1/0" => "het",
        "hom" | "homozygous" | "1/1" | "1|1" => "hom",
        "hemi" | "hemizygous" => "hemi",
        _ => "unknown",
    }
}

/// The span of each gene in `names`, from the highest installed GENCODE
/// release under `root`. Empty when it is not installed or cannot be read:
/// those findings then stay off the map, counted in the note.
fn gene_spans(root: &Path, names: &HashSet<&str>) -> HashMap<String, (usize, u64, u64)> {
    let mut out = HashMap::new();
    if names.is_empty() {
        return out;
    }
    let Ok(inputs) = genes::locate(root) else {
        return out;
    };
    let name = inputs
        .gtf
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let Ok(input) = og_io::open(&inputs.gtf) else {
        return out;
    };
    let Ok(parsed) = genes::parse_gtf(input, &name) else {
        return out;
    };
    // Sorted by chromosome then start: the first one kept is first in map order.
    for g in parsed {
        if names.contains(g.name.as_str()) {
            out.entry(g.name).or_insert((g.chrom, g.s, g.e));
        }
    }
    out
}

/// Places the findings of the results body on the map, with the intervals
/// of the scope given beside them. `sex` is the person's, as the map reads
/// it (`facts::sex_file`, else the results body): it decides the copies over
/// an SV's span.
pub fn read(facts: &Facts, root: &Path, run: &str, reference: &Reference, sex: Sex) -> Placed {
    let mut layer = Layer::new("24", "Findings");
    layer.caveat = text::FINDINGS_CAVEAT.to_owned();
    layer.source = "{sample}/summary.json".replace("{sample}", run);
    let list = match &facts.findings {
        facts::Findings::Missing => {
            layer.note = Some(text::FINDINGS_MISSING.to_owned());
            return Placed {
                layer,
                rows: Vec::new(),
                veil: Veil::default(),
            };
        }
        facts::Findings::Unreadable(why) => {
            layer.state = State::Unreadable;
            layer.note = Some(why.clone());
            return Placed {
                layer,
                rows: Vec::new(),
                veil: Veil::default(),
            };
        }
        facts::Findings::Read(list) => list,
    };
    let within = |(c, s, e, p): (usize, u64, u64, Option<u64>)| {
        let len = reference.chroms[c].len;
        (s < len).then_some((c, s, e.min(len), p))
    };
    let at_viewer: Vec<_> = list
        .iter()
        .map(|f| f.viewer.as_deref().and_then(locus).and_then(within))
        .collect();
    let wanted: HashSet<&str> = list
        .iter()
        .zip(&at_viewer)
        .filter(|(_, at)| at.is_none())
        .filter_map(|(f, _)| f.gene.as_deref())
        .collect();
    let spans = gene_spans(root, &wanted);
    let mut rows = Vec::with_capacity(list.len());
    let mut open_unplaced = 0usize;
    for (order, (f, at)) in list.iter().zip(at_viewer).enumerate() {
        let place = at.or_else(|| {
            let &(c, s, e) = spans.get(f.gene.as_deref()?)?;
            within((c, s, e, None))
        });
        let Some((chrom, s, e, pos)) = place else {
            if !veil::closable(f) {
                open_unplaced += 1;
            }
            continue;
        };
        rows.push(Row {
            order,
            finding: f.clone(),
            chrom,
            pos,
            s,
            e,
            zyg: copy_word(f, sex),
        });
    }
    rows.sort_by_key(|r| (r.chrom, r.s, r.e, r.order));
    // Gated findings first, then the page's order: a row over both a gated
    // finding and an act finding carries the gated one, which every page
    // keeps closed.
    let veil = Veil::new(rows.iter().filter(|r| veil::closable(&r.finding)).map(|r| {
        let key = (r.finding.gate.is_none(), r.order);
        (key, r.finding.id.as_str(), r.chrom, (r.s, r.e))
    }));
    // A row of an open finding over a closable one's span is tagged too, so
    // the counts take the untagged rows only.
    let kept = veil::untagged(&veil.tags(&rows));
    layer.state = State::Ok;
    layer.count = kept;
    layer.totals = Some((kept + open_unplaced, kept));
    layer.empty = Some(text::FINDINGS_EMPTY.to_owned());
    layer.intervals = facts
        .intervals
        .as_deref()
        .and_then(|list| parse_intervals(list, reference));
    if layer.intervals.is_some() {
        layer.outside = Some(text::FINDINGS_OUTSIDE.to_owned());
    }
    if open_unplaced > 0 {
        layer.note = Some(text::findings_unplaced(open_unplaced));
    }
    Placed { layer, rows, veil }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn loci() {
        let c = |n: &str| chrom_index(n).unwrap();
        assert_eq!(
            locus("chr13:32,340,000"),
            Some((c("chr13"), 32_339_999, 32_340_000, Some(32_340_000)))
        );
        assert_eq!(locus("17:100-200"), Some((c("chr17"), 99, 200, None)));
        assert_eq!(locus("chrX:5-5"), Some((c("chrX"), 4, 5, None)));
        for bad in [
            "chrM:5",
            "chr1:0",
            "chr1:9-3",
            "chr1",
            "chr1:x",
            "chr22_KI270879v1_alt:100-900",
        ] {
            assert_eq!(locus(bad), None, "{bad}");
        }
    }

    /// A structural variant's genotype carries a caveat in the results body
    /// (the caller's call from short reads): its copy word says the count
    /// is unconfirmed. Controls: a no-call stays unknown, and a genotype
    /// without the caveat keeps its plain word.
    #[test]
    fn a_caller_genotype_with_its_caveat_has_an_unconfirmed_copy_word() {
        let body = r#"{"results":{"findings":[
            {"id":"sv-het","level":"review","title":"Large DEL","viewer":"chr1:1000-5000",
             "evidence":[["Genotype","0/1"],["Genotype caveat","Genotype: the SV caller's call from short reads."]]},
            {"id":"sv-hom","level":"review","title":"Large DEL","viewer":"chr1:1000-5000",
             "evidence":[["Genotype","1/1"],["Genotype caveat","Genotype: the SV caller's call from short reads."]]},
            {"id":"sv-none","level":"review","title":"Large DEL","viewer":"chr1:1000-5000",
             "evidence":[["Genotype","./."],["Genotype caveat",null]]},
            {"id":"snv","level":"act","title":"T","viewer":"chr13:5",
             "evidence":[["Genotype","0/1"]]}]}}"#;
        let facts::Findings::Read(list) = facts::parse(body.as_bytes()).unwrap().findings else {
            panic!("no findings");
        };
        let words: Vec<_> = list.iter().map(|f| copy_word(f, Sex::Unknown)).collect();
        assert_eq!(words, ["het-caller", "hom-caller", "unknown", "het"]);
    }

    /// A caller's 1/1 (or haploid) call on chrX reads by the copies over the
    /// SV's span, as both reports read it: the only copy for a man outside
    /// the PARs, unresolved across a PAR boundary or with no known sex.
    /// The viewer is `SV_start-SV_end`, SV_start the base before the event.
    #[test]
    fn a_caller_call_on_x_reads_by_the_copies_over_its_span() {
        let sv = |viewer: &str, gt: &str| Finding {
            id: "sv".into(),
            viewer: Some(viewer.into()),
            genotype: Some(gt.into()),
            genotype_caveat: true,
            ..Finding::default()
        };
        let word = |viewer: &str, gt: &str, sex: Sex| copy_word(&sv(viewer, gt), sex);
        // a man, outside the PARs: the only copy, also for a haploid call
        assert_eq!(
            word("chrX:100000000-100003000", "1/1", Sex::Male),
            "hemi-caller"
        );
        assert_eq!(
            word("chrX:100000000-100003000", "1", Sex::Male),
            "hemi-caller"
        );
        // the same start entering PAR2 at 155701383: unresolved
        assert_eq!(word("chrX:155700000-155703000", "1/1", Sex::Male), "caller");
        // ending on the base before PAR2, and starting on PAR1's last base
        // (the deleted bases begin past it): the only copy
        assert_eq!(
            word("chrX:155700000-155701382", "1/1", Sex::Male),
            "hemi-caller"
        );
        assert_eq!(
            word("chrX:2781479-2790000", "1/1", Sex::Male),
            "hemi-caller"
        );
        // inside PAR2: two copies
        assert_eq!(
            word("chrX:155701383-155703000", "1/1", Sex::Male),
            "hom-caller"
        );
        // a woman's X: two copies; a haploid call there is unresolved
        assert_eq!(
            word("chrX:100000000-100003000", "1/1", Sex::Female),
            "hom-caller"
        );
        assert_eq!(word("chrX:100000000-100003000", "1", Sex::Female), "caller");
        // no known sex off the PARs: unresolved
        assert_eq!(
            word("chrX:100000000-100003000", "1/1", Sex::Unknown),
            "caller"
        );
        // Diploid words need two copies over the entire span.
        assert_eq!(word("chr1:1000-5000", "1/1", Sex::Male), "hom-caller");
        for gt in ["0/1", "1|0", "0/2", "1/2", "2|1"] {
            assert_eq!(word("chrX:100000000-100003000", gt, Sex::Male), "caller");
            assert_eq!(word("chrX:155700000-155703000", gt, Sex::Male), "caller");
            assert_eq!(word("chrX:100000000-100003000", gt, Sex::Unknown), "caller");
        }
        assert_eq!(
            word("chrX:100000000-100003000", "0/1", Sex::Female),
            "het-caller"
        );
        assert_eq!(word("chrX:1000000-1005000", "0/1", Sex::Male), "het-caller");
        assert_eq!(
            word("chrX:155701382-155703000", "1|0", Sex::Male),
            "het-caller"
        );
    }

    /// The live map's Copy column has a label for every copy word, and each
    /// caller word says the count is unconfirmed (assets/live/map.js COPY).
    #[test]
    fn the_live_map_labels_every_copy_word() {
        let js = std::fs::read_to_string(
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../assets/live/map.js"),
        )
        .unwrap();
        let copy = &js[js.find("var COPY = {").expect("the COPY table")..];
        let copy = &copy[..copy.find('}').unwrap()];
        let caller = &copy[copy.find("caller: '").expect("the unresolved caller word")..];
        assert!(
            caller.contains("copy number unresolved") && caller.contains("unconfirmed"),
            "{caller}"
        );
        for word in ["het", "hom", "hemi"] {
            assert!(copy.contains(&format!("{word}: '")), "{word}: {copy}");
            let caller = format!("'{word}-caller': '");
            let at = copy
                .find(&caller)
                .unwrap_or_else(|| panic!("{caller}: {copy}"));
            let label = &copy[at + caller.len()..];
            let label = &label[..label
                .find("',")
                .or_else(|| label.find("' "))
                .unwrap_or(label.len())];
            assert!(label.ends_with("unconfirmed"), "{word}-caller: {label}");
        }
    }

    #[test]
    fn run_intervals() {
        let assets = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../assets");
        let r = Reference::load(&assets).unwrap();
        let c = |n: &str| chrom_index(n).unwrap();
        assert_eq!(
            parse_intervals("chr17:100-200  17:50-60 chrMT", &r),
            Some(vec![(c("chr17"), 49, 60), (c("chr17"), 99, 200)])
        );
        // A span past the end is cut at the chromosome's end.
        assert_eq!(
            parse_intervals("chr21:46000001-99000000", &r),
            Some(vec![(c("chr21"), 46_000_000, r.chroms[c("chr21")].len)])
        );
        // Nothing the map can place, or one region it cannot read: no answer.
        for unknown in [
            "",
            "chrM",
            "/data/panel.bed",
            "chr17 chr22_KI270879v1_alt",
            "chr1:900000000-900000100",
            "chr1:0-5",
        ] {
            assert_eq!(parse_intervals(unknown, &r), None, "{unknown:?}");
        }
    }

    #[test]
    fn zygosity_words() {
        assert_eq!(zygosity(Some("0/1")), "het");
        assert_eq!(zygosity(Some("HOM")), "hom");
        assert_eq!(zygosity(Some("hemizygous")), "hemi");
        assert_eq!(zygosity(Some("./.")), "unknown");
        assert_eq!(zygosity(None), "unknown");
    }
}
