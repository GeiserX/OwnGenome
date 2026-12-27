//! `og setup capture-bed BED EXONS [NAME]`: is the capture BED of an exome on
//! GRCh38? Steps 03 and 16b and the Nextflow run call it before DeepVariant
//! calls the regions of BED and mosdepth measures them.
//!
//! A BED does not say its build, and a GRCh37 one with `chr` names runs to
//! the end: the calls cover other regions than the kit read, and the
//! coverage is measured over those same regions, so the report looks healthy.
//! The names and the coordinates show it in three ways:
//!
//! - a contig that is not one of GRCh38's 3,622 (`grch38_contigs.tsv`): a name
//!   without `chr` among names with it, `chrMT`, a name of hg19
//!   (`chr6_apd_hap1`, `chrUn_gl000211`), a typing error. The regions on it
//!   would be left out without a word;
//! - a row that ends past the end of its GRCh38 contig;
//! - the kit's intervals miss the exons. EXONS is
//!   `assets/callability_exons.tsv`, the coding exons of 2,576 genes (2,482
//!   when the shares here were measured). Of the
//!   merged intervals of BED that lie inside the coding span of one of those
//!   genes, a GRCh38 exome kit has 79% to 99% on a coding exon (30 files) and
//!   the GRCh37 file of a kit 18% to 25% (31 files), measured on the kits of
//!   UCSC's `exomeProbesets` tracks. Under [`MIN_PERCENT`] the BED is refused.
//!
//! With fewer than [`MIN_INSIDE`] such intervals (a small panel, a test BED)
//! the share says little: that is said, and the BED is not refused for it.
//! BED may be `-` (standard input) or gzip-compressed; NAME is what the
//! messages call it. Exit 0 when nothing speaks against GRCh38, 1 when BED is
//! refused or cannot be read, 2 on wrong arguments.

use og_intervals::bed::merge;
use og_intervals::sets::Set;
use std::collections::{BTreeMap, HashMap};
use std::io::{self, BufRead, Write};
use std::sync::LazyLock;

/// The least share of the intervals inside gene spans that must hit an exon.
/// It lies between the two groups of kits, nearer the wrong ones, so a kit
/// with more intron probes than the measured ones still passes.
pub const MIN_PERCENT: u64 = 40;
/// The least number of intervals inside gene spans for the share to count.
pub const MIN_INSIDE: u64 = 50;

/// GRCh38's contigs and their lengths, by the names of the references and of
/// UCSC. The file says where they come from.
static GRCH38: LazyLock<HashMap<&str, u64>> = LazyLock::new(|| {
    include_str!("grch38_contigs.tsv")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .filter_map(|l| l.split_once('\t'))
        .filter_map(|(name, len)| Some((name, len.parse().ok()?)))
        .collect()
});

/// What to do about a BED on another build.
const FIX: &str = "Use the kit's GRCh38 BED, or convert this one with UCSC liftOver (docs/wes-guide.md). Adding or removing 'chr' does not convert it.";

/// Half-open intervals per chromosome.
type Rows = BTreeMap<String, Vec<(u64, u64)>>;
/// Merged intervals per chromosome.
type Sets = HashMap<String, Set>;

/// What the coordinates of a BED show.
#[derive(Debug, PartialEq, Eq)]
pub struct Evidence {
    /// Merged intervals inside the coding span of a gene of the exon table.
    pub inside: u64,
    /// Those that overlap a coding exon.
    pub on_exon: u64,
}

impl Evidence {
    fn percent(&self) -> f64 {
        #[allow(clippy::cast_precision_loss)] // counts of BED rows
        let share = 100.0 * self.on_exon as f64 / self.inside.max(1) as f64;
        share
    }
}

/// The length of a contig. A chromosome counts without `chr` too, so that a
/// GRCh37 BED with such names is refused for the row that shows its build.
fn grch38_length(name: &str) -> Option<u64> {
    let length = |n: &str| GRCH38.get(n).copied();
    length(name).or_else(|| match name.strip_prefix("chr").unwrap_or(name) {
        "MT" => length("chrM"),
        bare => length(&format!("chr{bare}")),
    })
}

/// The rows of BED, or what is wrong with it.
fn read_bed(input: impl BufRead) -> Result<Rows, String> {
    let mut rows = Rows::new();
    let mut past = Vec::new();
    let mut n_past = 0_u64;
    for (i, line) in input.lines().enumerate() {
        let n = i + 1;
        let line = line.map_err(|e| format!("cannot be read: {e}"))?;
        let line = line.trim_end_matches('\r');
        if line.trim().is_empty()
            || ["#", "track", "browser"]
                .iter()
                .any(|p| line.starts_with(p))
        {
            continue;
        }
        let mut f = line.split_whitespace();
        let (name, start, end) = (f.next(), f.next(), f.next());
        let number = |v: Option<&str>| {
            v.filter(|v| v.bytes().all(|b| b.is_ascii_digit()))
                .and_then(|v| v.parse::<u64>().ok())
        };
        let (Some(name), Some(start), Some(end)) = (name, number(start), number(end)) else {
            return Err(format!(
                "line {n} is not a BED row (chromosome, start and end): {line}"
            ));
        };
        if end < start {
            return Err(format!("line {n} ends before it starts: {line}"));
        }
        if let Some(len) = grch38_length(name)
            && end > len
        {
            n_past += 1;
            if past.len() < 3 {
                past.push(format!(
                    "line {n}, {name}:{start}-{end} ({name} has {len} bases)"
                ));
            }
        }
        rows.entry(name.to_owned()).or_default().push((start, end));
    }
    if n_past > 0 {
        return Err(format!(
            "is not on GRCh38: {n_past} row(s) end past the end of the GRCh38 contig: {}. {FIX}",
            past.join("; ")
        ));
    }
    if rows.values().flatten().all(|(s, e)| s == e) {
        return Err("holds no region".to_owned());
    }
    if !rows.keys().any(|k| k.starts_with("chr")) {
        let names: Vec<&str> = rows.keys().take(3).map(String::as_str).collect();
        return Err(format!(
            "names no chromosome as the reference does (it has {}; the reference has chr1, chr2, ...). Add 'chr' (sed 's/^/chr/'; chrMT is chrM) only if the BED is on GRCh38. A GRCh37 BED must be converted with UCSC liftOver (docs/wes-guide.md).",
            names.join(", ")
        ));
    }
    let unknown: Vec<&str> = rows
        .keys()
        .map(String::as_str)
        .filter(|k| !GRCH38.contains_key(k))
        .collect();
    if !unknown.is_empty() {
        return Err(format!(
            "has {} contig name(s) that GRCh38 does not have: {}{}. The regions on them would be left out. GRCh38 has chr1 to chr22, chrX, chrY and chrM (not chrMT), and names like chr1_KI270706v1_random. {FIX}",
            unknown.len(),
            unknown[..unknown.len().min(5)].join(", "),
            if unknown.len() > 5 { ", ..." } else { "" }
        ));
    }
    Ok(rows)
}

/// The coding exons per chromosome, and the coding span of each gene.
fn read_exons(input: impl BufRead) -> Result<(Sets, Sets), String> {
    let mut exons: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
    let mut spans: HashMap<(String, String), (u64, u64)> = HashMap::new();
    let mut columns: Option<[usize; 4]> = None;
    for line in input.lines() {
        let line = line.map_err(|e| e.to_string())?;
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let Some([gene, chrom, start, end]) = columns else {
            let at = |name: &str| {
                f.iter()
                    .position(|c| *c == name)
                    .ok_or_else(|| format!("no column '{name}'"))
            };
            columns = Some([at("gene")?, at("chrom")?, at("start")?, at("end")?]);
            continue;
        };
        let field = |i: usize| {
            f.get(i)
                .copied()
                .ok_or_else(|| format!("short row: {line}"))
        };
        let number = |i: usize| field(i)?.parse::<u64>().map_err(|e| format!("{e}: {line}"));
        let (gene, chrom, start, end) = (field(gene)?, field(chrom)?, number(start)?, number(end)?);
        exons
            .entry(chrom.to_owned())
            .or_default()
            .push((start, end));
        spans
            .entry((chrom.to_owned(), gene.to_owned()))
            .and_modify(|s| *s = (s.0.min(start), s.1.max(end)))
            .or_insert((start, end));
    }
    if exons.is_empty() {
        return Err("holds no exon".to_owned());
    }
    let mut by_chrom: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
    for ((chrom, _), span) in spans {
        by_chrom.entry(chrom).or_default().push(span);
    }
    let sets = |m: HashMap<String, Vec<(u64, u64)>>| {
        m.into_iter().map(|(k, v)| (k, Set::new(v))).collect()
    };
    Ok((sets(exons), sets(by_chrom)))
}

fn evidence(bed: &Rows, exons: &Sets, spans: &Sets) -> Evidence {
    let mut found = Evidence {
        inside: 0,
        on_exon: 0,
    };
    for (chrom, rows) in bed {
        let (Some(exons), Some(spans)) = (exons.get(chrom), spans.get(chrom)) else {
            continue;
        };
        for (start, end) in merge(rows) {
            if spans.overlaps(start, end) {
                found.inside += 1;
                found.on_exon += u64::from(exons.overlaps(start, end));
            }
        }
    }
    found
}

/// Checks BED against EXONS: the evidence, or why BED is refused.
pub fn check(bed: impl BufRead, exons: impl BufRead) -> Result<Evidence, String> {
    let bed = read_bed(bed)?;
    let (exons, spans) =
        read_exons(exons).map_err(|e| format!("cannot be checked: the exon table {e}"))?;
    let found = evidence(&bed, &exons, &spans);
    if found.inside >= MIN_INSIDE && found.on_exon * 100 < found.inside * MIN_PERCENT {
        return Err(format!(
            "is not on GRCh38: of its {} intervals inside known genes only {} ({:.1}%) touch a GRCh38 coding exon. A GRCh38 exome kit has 79% or more there, a GRCh37 one about 20%. {FIX}",
            found.inside,
            found.on_exon,
            found.percent()
        ));
    }
    Ok(found)
}

/// `og setup capture-bed BED EXONS [NAME]`.
pub fn cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    let (bed, exons, name) = match args {
        [bed, exons] => (bed, exons, bed),
        [bed, exons, name] => (bed, exons, name),
        _ => {
            let _ = writeln!(err, "Usage: og setup capture-bed BED EXONS [NAME]");
            return 2;
        }
    };
    let input: io::Result<Box<dyn BufRead>> = if bed == "-" {
        og_io::reader(io::stdin())
    } else {
        og_io::open(bed)
    };
    let table = og_io::open(exons);
    let result = match (input, table) {
        (Err(e), _) => Err(format!("cannot be read: {e}")),
        (_, Err(e)) => Err(format!("cannot be checked: {exons}: {e}")),
        (Ok(input), Ok(table)) => check(input, table),
    };
    match result {
        Ok(found) if found.inside < MIN_INSIDE => {
            let _ = writeln!(
                out,
                "NOTE: capture BED {name}: only {} of its intervals lie inside the genes of the exon table, too few to show whether it is on GRCh38. Check it yourself (docs/wes-guide.md).",
                found.inside
            );
            0
        }
        Ok(found) => {
            let _ = writeln!(
                out,
                "Capture BED {name}: {:.1}% of its {} intervals inside known genes touch a GRCh38 coding exon.",
                found.percent(),
                found.inside
            );
            0
        }
        Err(why) => {
            let _ = writeln!(err, "ERROR: capture BED {name}: {why}");
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fmt::Write as _;

    // Read when the tests run: a table that is compiled in is one of the
    // binary's own (EMBEDDED_ASSETS of rust/og.sh), and this one is not.
    static EXONS: LazyLock<String> = LazyLock::new(|| {
        let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");
        std::fs::read_to_string(format!("{root}/assets/callability_exons.tsv")).unwrap()
    });

    /// One 120 bp target on each of the first N exons, moved by SHIFT bases.
    fn kit(n: usize, shift: u64) -> String {
        let mut bed = String::from("browser position chr1\ntrack name=kit\n# targets\n");
        for row in EXONS
            .lines()
            .filter(|l| !l.starts_with('#'))
            .skip(1)
            .take(n)
        {
            let f: Vec<&str> = row.split('\t').collect();
            let start: u64 = f[4].parse().unwrap();
            writeln!(
                bed,
                "{}\t{}\t{}\tt",
                f[3],
                start + shift,
                start + shift + 120
            )
            .unwrap();
        }
        bed
    }

    fn run(bed: &str) -> Result<Evidence, String> {
        check(bed.as_bytes(), EXONS.as_bytes())
    }

    #[test]
    fn a_kit_on_grch38_exons_passes_and_a_shifted_one_is_refused() {
        let good = run(&kit(2000, 0)).unwrap();
        assert!(
            good.inside > 1000 && good.on_exon == good.inside,
            "{good:?}"
        );
        // GRCh37 and GRCh38 differ by such a shift over most of a chromosome.
        let e = run(&kit(2000, 61_000)).unwrap_err();
        assert!(e.starts_with("is not on GRCh38: of its "), "{e}");
        assert!(
            e.contains("liftOver") && e.contains("does not convert"),
            "{e}"
        );
    }

    #[test]
    fn a_small_bed_is_too_little_evidence_not_a_refusal() {
        for shift in [0, 61_000] {
            let found = run(&kit(20, shift)).unwrap();
            assert!(found.inside < MIN_INSIDE, "{found:?}");
        }
        assert_eq!(run("chr1\t1000\t2000\n").unwrap().inside, 0);
    }

    #[test]
    fn a_row_past_the_chromosome_end_is_refused_and_named() {
        // GRCh37's chr1 is longer than GRCh38's: 249,250,621.
        let e = run("chr1\t10\t20\nchr1\t249000000\t249250621\n").unwrap_err();
        assert!(
            e.contains("1 row(s) end past") && e.contains("line 2, chr1:249000000-249250621"),
            "{e}"
        );
        // The last base is still inside, on every contig.
        assert!(run("chr1\t248956421\t248956422\nchr1_KI270706v1_random\t0\t175055\n").is_ok());
        assert!(
            run("chr1\t5\t9\nchr1_KI270706v1_random\t0\t175056\n")
                .unwrap_err()
                .contains("chr1_KI270706v1_random has 175055 bases")
        );
        // GRCh37's chrM (NC_001807) is two bases longer.
        assert!(
            run("chrM\t0\t16571\n")
                .unwrap_err()
                .contains("chrM has 16569 bases")
        );
        assert!(run("1\t249000000\t249250621\nchr2\t1\t2\n").is_err());
    }

    /// GRCh38DH's contigs and UCSC's patches, each once and with a length.
    #[test]
    fn the_contig_table_is_whole() {
        let rows = include_str!("grch38_contigs.tsv")
            .lines()
            .filter(|l| !l.starts_with('#'))
            .count();
        assert_eq!((rows, GRCH38.len()), (3622, 3622));
        let of = |end: &str| GRCH38.keys().filter(|k| k.ends_with(end)).count();
        assert_eq!(
            [of("_alt"), of("_random"), of("_fix"), of("_decoy")],
            [351, 42, 166, 2385]
        );
        assert_eq!(GRCH38.keys().filter(|k| k.starts_with("HLA-")).count(), 525);
        assert_eq!((GRCH38["chr1"], GRCH38["chrM"]), (248_956_422, 16_569));
    }

    #[test]
    fn a_contig_grch38_does_not_have_is_refused_and_named() {
        for name in [
            "chr22",
            "chrX",
            "chrM",
            "chrEBV",
            "chr1_KI270706v1_random",
            "chr1_GL383518v1_alt",
            "chr1_KN196472v1_fix",
            "chrUn_KI270302v1",
            "chrUn_JTFH01000001v1_decoy",
            "HLA-A*01:01:01:01",
        ] {
            assert!(
                run(&format!("chr1\t5\t9\n{name}\t5\t9\n")).is_ok(),
                "{name}"
            );
        }
        for name in [
            "1",
            "MT",
            "chrMT",
            "chr23",
            "chrNotReal",
            "Chr2",
            "chr",
            "chrUn_kit",
            "chr6_apd_hap1",
            "chr1_gl000191_random",
            "chrUn_gl000211",
            "chr1_KI270706_random",
            "chr1_KI270706v1",
            // Written like one, and none.
            "HLA-NOTREAL",
            "HLA-A*01:01:01:99",
            "chrUn_ABC000000v1",
            "chrUn_JTFH01001999v1_decoy",
            "chr1_X0v0_alt",
            "chr2_KI270706v1_random",
            "chr1_KI270706v2_random",
        ] {
            let e = run(&format!("chr1\t5\t9\n{name}\t5\t9\n")).unwrap_err();
            assert!(
                e.starts_with(&format!(
                    "has 1 contig name(s) that GRCh38 does not have: {name}. "
                )),
                "{name}: {e}"
            );
        }
        // Names without chr beside chrM: chrM alone would be called.
        let e =
            run("1\t5\t9\n2\t5\t9\n3\t5\t9\n4\t5\t9\n5\t5\t9\n6\t5\t9\nchrM\t5\t9\n").unwrap_err();
        assert!(
            e.starts_with("has 6 contig name(s) that GRCh38 does not have: 1, 2, 3, 4, 5, .... ")
                && e.contains("liftOver"),
            "{e}"
        );
    }

    #[test]
    fn a_bed_the_reference_cannot_match_or_read_is_refused() {
        for (bed, want) in [
            ("", "holds no region"),
            ("track name=x\n#c\n", "holds no region"),
            ("chr1\t5\t5\n", "holds no region"),
            (
                "1\t5\t9\n2\t5\t9\n",
                "names no chromosome as the reference does (it has 1, 2;",
            ),
            ("chr1\t9\t5\n", "line 1 ends before it starts"),
            ("chr1\t5\n", "line 1 is not a BED row"),
            ("chr1\tstart\tend\n", "line 1 is not a BED row"),
            ("chr1\t-5\t9\n", "line 1 is not a BED row"),
            ("chr1\t+5\t9\n", "line 1 is not a BED row"),
        ] {
            let e = run(bed).unwrap_err();
            assert!(e.contains(want), "{bed:?}: {e}");
        }
        assert!(
            check("chr1\t5\t9\n".as_bytes(), "gene\tchrom\n".as_bytes())
                .unwrap_err()
                .contains("no column 'start'")
        );
    }

    #[test]
    fn the_command_names_the_bed_and_its_usage() {
        let (mut out, mut err) = (Vec::new(), Vec::new());
        assert_eq!(cli(&["x".to_owned()], &mut out, &mut err), 2);
        assert!(String::from_utf8_lossy(&err).starts_with("Usage: og setup capture-bed"));
        err.clear();
        let args = ["/nonexistent/kit.bed", "/nonexistent/exons.tsv", "kit.bed"].map(str::to_owned);
        assert_eq!(cli(&args, &mut out, &mut err), 1);
        assert!(
            String::from_utf8_lossy(&err).starts_with("ERROR: capture BED kit.bed: cannot be read")
        );
    }
}
