//! The records of one region of a VCF, through the index og built for it
//! when it has one, else by streaming the whole file and keeping only that
//! region.

use crate::Error;
use crate::query::norm_chrom;
use og_io::{Lines, Utf8, tabix};
use std::io::Write;
use std::path::Path;

/// Alleles that stand for "any other allele", not a variant.
const SYMBOLIC: [&str; 3] = ["<*>", "<NON_REF>", "*"];

/// The CSQ field names of VEP's header line, in order, and whether VEP's
/// `ClinVar` custom source is the pipeline's P/LP-only subset
/// (`clinvar_pathogenic_chr.vcf.gz`, which setup builds with only the
/// Pathogenic and Likely_pathogenic records).
#[derive(Debug, Clone, Default)]
pub struct Csq(pub Vec<String>, pub bool);

impl Csq {
    /// The names from the first `##INFO=<ID=CSQ,...Format: a|b|c">` line
    /// among `header`, or none; and whether a `ClinVar` custom field's
    /// header names the P/LP subset (VEP writes the source file's name in
    /// it, "... field from [PATH]/clinvar_pathogenic_chr.vcf.gz").
    pub fn from_header<'a>(header: impl IntoIterator<Item = &'a str>) -> Csq {
        let mut names = None;
        let mut plp_only = false;
        for h in header {
            if names.is_none()
                && let Some(rest) = h.strip_prefix("##INFO=<ID=CSQ,")
                && let Some(at) = rest.find("Format: ")
            {
                let tail = &rest[at + "Format: ".len()..];
                // `[^"]+"`: at least one character, then a quote.
                if let Some(q) = tail.find('"').filter(|&q| q > 0) {
                    let n = pycompat::text::strip(&tail[..q], None);
                    names = Some(n.split('|').map(str::to_owned).collect());
                }
            }
            plp_only |= h.starts_with("##INFO=<ID=ClinVar") && h.contains("clinvar_pathogenic");
        }
        Csq(names.unwrap_or_default(), plp_only)
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// One CSQ entry: its `|`-separated values, read by field name as
/// `dict(zip(fields, values))` reads them (the last field of a repeated
/// name wins; a field past the end of the values is missing).
#[derive(Debug, Clone)]
pub struct Entry<'a> {
    fields: &'a Csq,
    values: Vec<&'a str>,
}

impl<'a> Entry<'a> {
    /// The value of `name`, or `""` when the entry has none.
    pub fn get(&self, name: &str) -> &'a str {
        let n = self.fields.0.len().min(self.values.len());
        (0..n)
            .rev()
            .find(|&i| self.fields.0[i] == name)
            .map_or("", |i| self.values[i])
    }
}

/// A data line of a VCF.
#[derive(Debug, Clone)]
pub struct Rec {
    /// The chromosome, normalised ([`norm_chrom`]).
    pub chrom: String,
    pub pos: u64,
    pub id: String,
    pub ref_: String,
    pub alts: Vec<String>,
    pub qual: String,
    pub filter: String,
    /// INFO items in order; a flag has no value.
    info: Vec<(String, Option<String>)>,
    /// FORMAT keys paired with the first sample's values.
    fmt: Vec<(String, String)>,
    /// The last base: INFO/END when it is a number; else, for a reference
    /// block (an ALT `<*>` or `<NON_REF>`), the larger of the last base of
    /// REF and the last base of the sample's FORMAT/LEN (VCF 4.5, which
    /// counts POS); else the last base of REF.
    pub end: u64,
    /// Whether GT may open with a phase indicator (VCF 4.4 and later).
    pub leading_phase: bool,
}

impl Rec {
    /// Reads the tab-separated columns of a line (8 at least).
    pub fn parse(c: &[&str]) -> Result<Rec, Error> {
        if c.len() < 8 {
            return Err(Error::other(format!(
                "a VCF line has {} columns, fewer than 8",
                c.len()
            )));
        }
        let pos = int(c[1])?;
        let pos = u64::try_from(pos)
            .map_err(|_| Error::value(format!("a negative position: {}", c[1])))?;
        let info: Vec<(String, Option<String>)> = c[7]
            .split(';')
            .map(|kv| match kv.split_once('=') {
                Some((k, v)) => (k.to_owned(), Some(v.to_owned())),
                None => (kv.to_owned(), None),
            })
            .collect();
        let fmt = if c.len() >= 10 {
            c[8].split(':')
                .zip(c[9].split(':'))
                .map(|(k, v)| (k.to_owned(), v.to_owned()))
                .collect()
        } else {
            Vec::new()
        };
        let mut r = Rec {
            chrom: norm_chrom(c[0]),
            pos,
            id: c[2].to_owned(),
            ref_: c[3].to_owned(),
            alts: if c[4] == "." {
                Vec::new()
            } else {
                c[4].split(',').map(str::to_owned).collect()
            },
            qual: c[5].to_owned(),
            filter: c[6].to_owned(),
            info,
            fmt,
            end: 0,
            leading_phase: false,
        };
        r.end = match r.info_str("END") {
            Some(e) if !e.is_empty() && e.bytes().all(|b| b.is_ascii_digit()) => {
                e.parse().unwrap_or(u64::MAX)
            }
            _ => {
                let by_ref = pos + (r.ref_.chars().count().max(1) as u64) - 1;
                match r.block_len() {
                    Some(len) => by_ref.max(pos.saturating_add(len - 1)),
                    None => by_ref,
                }
            }
        };
        Ok(r)
    }

    /// The sample's FORMAT/LEN of a reference block: VCF 4.5 gives a
    /// block's length there, POS included, when an ALT is `<*>` or
    /// `<NON_REF>`. `None` for any other record, or a LEN that is not a
    /// positive number.
    fn block_len(&self) -> Option<u64> {
        if !self.alts.iter().any(|a| a == "<*>" || a == "<NON_REF>") {
            return None;
        }
        let len = self.fmt("LEN")?;
        if len.is_empty() || !len.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        len.parse().ok().filter(|&n| n > 0)
    }

    /// INFO `key`, when it has a value (a flag has none). The last item of
    /// a repeated key wins.
    pub fn info_str(&self, key: &str) -> Option<&str> {
        match self.info.iter().rev().find(|(k, _)| k == key) {
            Some((_, Some(v))) => Some(v),
            _ => None,
        }
    }

    /// The first sample's value of FORMAT `key`.
    pub fn fmt(&self, key: &str) -> Option<&str> {
        self.fmt
            .iter()
            .rev()
            .find(|(k, _)| k == key)
            .map(|(_, v)| v.as_str())
    }

    /// The alternate alleles that are variants.
    pub fn real_alts(&self) -> Vec<&str> {
        self.alts
            .iter()
            .map(String::as_str)
            .filter(|a| !SYMBOLIC.contains(a))
            .collect()
    }

    /// A reference block: no alternate allele but symbolic ones.
    pub fn is_block(&self) -> bool {
        self.real_alts().is_empty()
    }

    /// GT's allele indexes (`None` for `.`), and whether it is phased.
    /// From VCF 4.4 on, GT may open with a phase indicator for the first
    /// allele (`/0/1`, `|0|1`): it names no allele, and a leading `/` marks
    /// the first allele unphased, so such a GT does not read as phased.
    pub fn gt(&self) -> Result<(Vec<Option<i128>>, bool), Error> {
        let g = self.fmt("GT").unwrap_or("");
        let (g, first_unphased) = match g.strip_prefix('/') {
            Some(rest) if self.leading_phase => (rest, true),
            _ if self.leading_phase => (g.strip_prefix('|').unwrap_or(g), false),
            _ => (g, false),
        };
        if g.is_empty() {
            return Ok((Vec::new(), false));
        }
        let idx = g
            .split(['/', '|'])
            .map(|a| if a == "." { Ok(None) } else { int(a).map(Some) })
            .collect::<Result<_, _>>()?;
        Ok((idx, g.contains('|') && !first_unphased && !g.contains('/')))
    }

    fn allele(&self, index: i128) -> Option<&str> {
        let index = usize::try_from(index).ok()?;
        if index == 0 {
            Some(&self.ref_)
        } else {
            self.alts.get(index - 1).map(String::as_str)
        }
    }

    /// GT as alleles (`None` for a no-call or an index outside the allele
    /// list), and whether it is phased.
    pub fn bases(&self) -> Result<(Vec<Option<&str>>, bool), Error> {
        let (idx, phased) = self.gt()?;
        let bases = idx
            .into_iter()
            .map(|i| i.and_then(|i| self.allele(i)))
            .collect();
        Ok((bases, phased))
    }

    /// A partial genotype counts as called if any index names an allele.
    pub fn has_call(&self) -> Result<bool, Error> {
        let (idx, _) = self.gt()?;
        Ok(idx.into_iter().flatten().any(|i| self.allele(i).is_some()))
    }

    /// Whether GT calls a variant allele.
    pub fn has_alt_call(&self) -> Result<bool, Error> {
        let (idx, _) = self.gt()?;
        Ok(idx.into_iter().flatten().any(|i| {
            i > 0
                && i <= self.alts.len() as i128
                && !SYMBOLIC.contains(&self.alts[(i - 1) as usize].as_str())
        }))
    }

    /// The CSQ entries, read by `fields`.
    pub fn csq<'a>(&'a self, fields: &'a Csq) -> Vec<Entry<'a>> {
        match self.info_str("CSQ") {
            Some(raw) if !fields.is_empty() => raw
                .split(',')
                .map(|e| Entry {
                    fields,
                    values: e.split('|').collect(),
                })
                .collect(),
            _ => Vec::new(),
        }
    }

    /// Every ID of the record: its ID column and VEP's Existing_variation,
    /// sorted and once each.
    pub fn ids(&self, fields: &Csq) -> Vec<String> {
        let mut out: Vec<String> = self
            .id
            .split(';')
            .filter(|i| *i != ".")
            .map(str::to_owned)
            .collect();
        for e in self.csq(fields) {
            out.extend(
                e.get("Existing_variation")
                    .split('&')
                    .filter(|x| !x.is_empty())
                    .map(str::to_owned),
            );
        }
        out.sort();
        out.dedup();
        out
    }

    /// The SYMBOLs of the CSQ entries.
    pub fn symbols(&self, fields: &Csq) -> Vec<String> {
        let mut out: Vec<String> = self
            .csq(fields)
            .iter()
            .map(|e| e.get("SYMBOL"))
            .filter(|s| !s.is_empty())
            .map(str::to_owned)
            .collect();
        out.sort();
        out.dedup();
        out
    }
}

/// Python's `int(s)`, or the `ValueError` it raises.
pub fn int(s: &str) -> Result<i128, Error> {
    pycompat::num::parse_int(s).map_err(|_| {
        Error::value(format!(
            "invalid literal for int() with base 10: {}",
            crate::repr(s)
        ))
    })
}

/// The records of one region, with the header's CSQ fields and its
/// `#CHROM` line (empty when the file has none).
#[derive(Debug, Default)]
pub struct Region {
    pub csq: Csq,
    pub records: Vec<Rec>,
    pub chrom_line: String,
}

/// A region to read: a normalised chromosome and 1-based inclusive bounds.
#[derive(Debug, Clone, Copy)]
pub struct Span<'a> {
    pub chrom: &'a str,
    pub start: u64,
    pub end: u64,
}

/// The records of `path` that overlap `span` (a reference block by its
/// END, a deletion by its REF), in file order: through the index og built
/// for this very file ([`og_io::owned_index`]) when there is one, else by
/// streaming the whole file, which `note` is told. Any other index beside
/// the file is never read: it may describe an older or another file, and a
/// region it does not cover would read as no call. Messages name the file
/// as `shown`.
pub fn read(path: &str, shown: &str, span: Span, note: &mut dyn Write) -> Result<Region, Error> {
    if let Some(reader) = og_io::owned_index::open(Path::new(path)) {
        return read_indexed(path, shown, reader, span);
    }
    let beside = [".tbi", ".csi"]
        .iter()
        .any(|x| Path::new(&format!("{path}{x}")).is_file());
    let _ = if beside {
        writeln!(
            note,
            "NOTE: the index beside {shown} was not built by og for this file, so it is not used; reading the whole file."
        )
    } else {
        writeln!(
            note,
            "NOTE: {shown} has no .tbi index; reading the whole file (og vcf index --own makes this fast)."
        )
    };
    read_stream(path, shown, span)
}

/// The VCF header line's fixed column names (VCF v4.5, section 1.5), then
/// FORMAT before the sample columns.
const HEADER: [&str; 9] = [
    "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
];

/// The one sample the `#CHROM` header line of `region` names. A record's
/// genotype is read from the first sample column only, so the lookup must
/// know whose it is. It refuses a file whose `#CHROM` line is missing or
/// malformed (a headerless file cannot say whose genotypes it holds), a
/// sites-only file with no sample column, and a joint VCF with more than
/// one sample, whose first column may be another person. The line comes
/// from the same read as the records, so a file given as `-` (stdin) is
/// read once. Messages name the file `shown`.
pub fn sole_sample(region: &Region, shown: &str) -> Result<String, Error> {
    let line = region.chrom_line.trim_end_matches(['\r', '\n']);
    let cols: Vec<&str> = line.split('\t').collect();
    let fixed = cols.len().min(HEADER.len());
    if fixed < 8 || cols[..fixed] != HEADER[..fixed] {
        return Err(Error::other(format!(
            "{shown} has no VCF header line (#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT SAMPLE) before its records, so it does not say whose genotypes it holds; a lookup reads one named sample's genotypes"
        )));
    }
    let samples = &cols[fixed..];
    match samples {
        [] => Err(Error::other(format!(
            "{shown} has no sample column (a sites-only VCF), so it holds no genotype of anyone; a lookup reads one named sample's genotypes, so give it that sample's VCF"
        ))),
        [one] if !one.is_empty() => Ok((*one).to_owned()),
        [_] => Err(Error::other(format!(
            "{shown} names an empty sample on its #CHROM line; a lookup reads one named sample's genotypes"
        ))),
        _ => Err(Error::other(format!(
            "{shown} holds {} samples ({}); a lookup reads one person's genotypes, so give it a VCF with one sample (bcftools view -s NAME)",
            samples.len(),
            samples.join(", ")
        ))),
    }
}

/// Keeps `r` when it overlaps `span`.
fn overlaps(r: &Rec, span: Span) -> bool {
    r.chrom == span.chrom && r.pos <= span.end && r.end >= span.start
}

/// The header through the top of the file, then each index sequence that
/// names the region's chromosome, through the index.
fn read_indexed(
    path: &str,
    shown: &str,
    mut reader: tabix::Reader,
    span: Span,
) -> Result<Region, Error> {
    let file = og_io::open(path).map_err(|e| Error::io(&e, shown))?;
    let mut header = Vec::new();
    let mut chrom_line = String::new();
    for line in Lines::new(file, Utf8::Replace) {
        let line = line.map_err(|e| Error::io(&e, shown))?;
        if !line.starts_with("##") {
            if line.starts_with('#') {
                chrom_line = line;
            }
            break;
        }
        header.push(line);
    }
    let csq = Csq::from_header(header.iter().map(String::as_str));
    let leading = header.iter().any(|l| leading_phase(l));
    let names: Vec<String> = reader
        .index()
        .names()
        .iter()
        .filter(|n| norm_chrom(n) == span.chrom)
        .cloned()
        .collect();
    let mut records = Vec::new();
    for name in names {
        for line in reader.query(&name, span.start.saturating_sub(1), span.end) {
            let line = line.map_err(|e| Error::io(&e, shown))?;
            let text = String::from_utf8_lossy(&line);
            // A lone \r ends a line in Python's text mode.
            for part in text.split('\r') {
                if let Some(r) = region_line(part, span, leading)? {
                    records.push(r);
                }
            }
        }
    }
    Ok(Region {
        csq,
        records,
        chrom_line,
    })
}

/// Whether a header line declares VCF 4.4 or later, whose GT may open with
/// a phase indicator.
fn leading_phase(line: &str) -> bool {
    line.strip_prefix("##fileformat=VCFv4.")
        .is_some_and(|minor| minor.trim_end().parse::<u32>().is_ok_and(|m| m >= 4))
}

/// A data line of the region, or `None` for one outside it (or too short
/// to be a record). `leading`: the file is VCF 4.4 or later.
fn region_line(line: &str, span: Span, leading: bool) -> Result<Option<Rec>, Error> {
    if line.starts_with('#') {
        return Ok(None);
    }
    let c: Vec<&str> = line.split('\t').collect();
    if c.len() < 8 {
        return Ok(None);
    }
    if norm_chrom(c[0]) != span.chrom
        || c[1].is_empty()
        || !c[1].bytes().all(|b| b.is_ascii_digit())
        || c[1].parse::<u64>().map_or(true, |p| p > span.end)
    {
        return Ok(None);
    }
    let mut r = Rec::parse(&c)?;
    r.leading_phase = leading;
    Ok(overlaps(&r, span).then_some(r))
}

/// Streams the whole file (plain, gzip or BGZF on several cores).
fn read_stream(path: &str, shown: &str, span: Span) -> Result<Region, Error> {
    let file = og_io::bgzf::open(path, og_io::bgzf::workers()).map_err(|e| Error::io(&e, shown))?;
    let mut lines = Lines::new(file, Utf8::Replace);
    let mut header = Vec::new();
    let mut records = Vec::new();
    let mut chrom_line: Option<String> = None;
    let mut leading = false;
    let mut line = String::new();
    while lines
        .read_line(&mut line)
        .map_err(|e| Error::io(&e, shown))?
    {
        let l = line.strip_suffix('\n').unwrap_or(&line);
        if l.starts_with("##") {
            leading |= leading_phase(l);
            header.push(l.to_owned());
            continue;
        }
        if chrom_line.is_none() {
            chrom_line = Some(if l.starts_with('#') {
                l.to_owned()
            } else {
                String::new()
            });
        }
        if !l.starts_with('#')
            && let Some(r) = region_line(l, span, leading)?
        {
            records.push(r);
        }
    }
    let csq = Csq::from_header(header.iter().map(String::as_str));
    Ok(Region {
        csq,
        records,
        chrom_line: chrom_line.unwrap_or_default(),
    })
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    fn rec(line: &str) -> Rec {
        Rec::parse(&line.split('\t').collect::<Vec<_>>()).unwrap()
    }

    #[test]
    fn a_record_ends_at_its_end_or_its_ref() {
        assert_eq!(rec("chr7\t100\t.\tA\t<*>\t0\t.\tEND=200\tGT\t0/0").end, 200);
        assert_eq!(rec("chr7\t500\t.\tACGT\tA\t0\t.\t.\tGT\t0/1").end, 503);
        assert_eq!(rec("chr7\t500\t.\tA\tG\t0\t.\tEND=x\tGT\t0/1").end, 500);
    }

    /// The records of chr7:1-1000 of a VCF of `version` with `body`.
    pub(crate) fn file_records(tag: &str, version: &str, body: &str) -> Vec<Rec> {
        let dir = std::env::temp_dir().join(format!("og-lookup-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("g.vcf");
        std::fs::write(
            &path,
            format!(
                "##fileformat=VCFv{version}\n\
                 #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n{body}"
            ),
        )
        .unwrap();
        let span = Span {
            chrom: "7",
            start: 1,
            end: 1000,
        };
        let path = path.to_string_lossy();
        let r = read(&path, &path, span, &mut Vec::new());
        std::fs::remove_dir_all(&dir).unwrap();
        r.unwrap().records
    }

    #[test]
    fn a_vcf44_gt_may_open_with_a_phase_indicator() {
        let body = "chr7\t10\t.\tC\tT\t50\tPASS\t.\tGT\t/0/1\n\
                    chr7\t20\t.\tC\tT\t50\tPASS\t.\tGT\t|0|1\n\
                    chr7\t30\t.\tC\tT\t50\tPASS\t.\tGT\t/0|1\n\
                    chr7\t40\t.\tC\tT\t50\tPASS\t.\tGT\t|0/1\n\
                    chr7\t50\t.\tC\tT\t50\tPASS\t.\tGT\t/1\n";
        for version in ["4.4", "4.5"] {
            let recs = file_records("leading-phase", version, body);
            let read: Vec<_> = recs.iter().map(|r| r.bases().unwrap()).collect();
            let het = vec![Some("C"), Some("T")];
            assert_eq!(read[0], (het.clone(), false), "/0/1");
            assert_eq!(read[1], (het.clone(), true), "|0|1");
            // A leading / leaves the first allele unphased.
            assert_eq!(read[2], (het.clone(), false), "/0|1");
            assert_eq!(read[3], (het, false), "|0/1");
            assert_eq!(read[4], (vec![Some("T")], false), "/1");
        }
        // Before VCF 4.4 a leading separator is no GT.
        let old = file_records("leading-phase-42", "4.2", body);
        assert_eq!(old[0].gt().unwrap_err().code, 2);
    }

    #[test]
    fn partially_phased_gt_is_not_reported_as_fully_phased() {
        let body = "chr7\t10\t.\tC\tT,G\t50\tPASS\t.\tGT\t|0|1|2\n\
                    chr7\t20\t.\tC\tT,G\t50\tPASS\t.\tGT\t|0/1|2\n\
                    chr7\t30\t.\tC\tT,G\t50\tPASS\t.\tGT\t|0|1/2\n\
                    chr7\t40\t.\tC\tT,G\t50\tPASS\t.\tGT\t0|1/2\n";
        let recs = file_records("mixed-phase", "4.4", body);
        let tri = vec![Some("C"), Some("T"), Some("G")];
        assert_eq!(recs[0].bases().unwrap(), (tri.clone(), true), "|0|1|2");
        assert_eq!(recs[1].bases().unwrap(), (tri.clone(), false), "|0/1|2");
        assert_eq!(recs[2].bases().unwrap(), (tri.clone(), false), "|0|1/2");
        assert_eq!(recs[3].bases().unwrap(), (tri, false), "0|1/2");
    }

    #[test]
    fn a_vcf45_reference_block_ends_at_its_len() {
        // VCF 4.5: a block's length is the sample's LEN, POS included.
        let block = "chr7\t100\t.\tA\t<*>\t0\t.\t.\tGT:LEN:GQ:DP\t0/0:101:50:25";
        assert_eq!(rec(block).end, 200);
        let nonref = "chr7\t100\t.\tA\t<NON_REF>\t0\t.\t.\tGT:LEN\t0/0:5";
        assert_eq!(rec(nonref).end, 104);
        // INFO/END still sets the end of an older gVCF's block.
        assert_eq!(
            rec("chr7\t100\t.\tA\t<*>\t0\t.\tEND=150\tGT:LEN\t0/0:101").end,
            150
        );
        // LEN counts only on a reference block, and only as a positive number.
        assert_eq!(rec("chr7\t100\t.\tA\tG\t0\t.\t.\tGT:LEN\t0/1:101").end, 100);
        assert_eq!(rec("chr7\t100\t.\tA\t<*>\t0\t.\t.\tGT:LEN\t0/0:0").end, 100);
        assert_eq!(rec("chr7\t100\t.\tA\t<*>\t0\t.\t.\tGT:LEN\t0/0:.").end, 100);
    }

    /// The records of chr7:`at`, read from `path` (`note` gets the NOTE).
    fn at(path: &str, at: u64, note: &mut Vec<u8>) -> Vec<(u64, u64)> {
        let span = Span {
            chrom: "7",
            start: at,
            end: at,
        };
        read(path, path, span, note)
            .unwrap()
            .records
            .iter()
            .map(|r| (r.pos, r.end))
            .collect()
    }

    #[test]
    fn a_len_block_is_found_inside_it_streamed_and_indexed() {
        use std::io::Write as _;
        let dir = std::env::temp_dir().join(format!("og-lookup-len-block-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let text = "##fileformat=VCFv4.5\n\
            ##contig=<ID=chr7,length=1000>\n\
            ##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"Reference block length\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
            chr7\t100\t.\tA\t<*>\t0\t.\t.\tGT:LEN:GQ:DP\t0/0:101:50:25\n\
            chr7\t300\t.\tC\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\n";
        let plain = dir.join("g.vcf");
        std::fs::write(&plain, text).unwrap();
        let plain = plain.to_string_lossy().into_owned();
        let mut note = Vec::new();
        assert_eq!(at(&plain, 100, &mut note), [(100, 200)]);
        assert_eq!(at(&plain, 200, &mut note), [(100, 200)]);
        assert!(at(&plain, 201, &mut note).is_empty());

        let gz = dir.join("g.vcf.gz");
        let mut w = og_io::bgzf::Writer::new(
            std::fs::File::create(&gz).unwrap(),
            std::num::NonZero::<usize>::MIN,
        )
        .unwrap();
        w.write_all(text.as_bytes()).unwrap();
        w.finish().unwrap();
        og_io::owned_index::own(&gz).unwrap();
        let gz = gz.to_string_lossy().into_owned();
        let mut note = Vec::new();
        assert_eq!(at(&gz, 200, &mut note), [(100, 200)]);
        assert!(at(&gz, 201, &mut note).is_empty());
        assert!(
            note.is_empty(),
            "the index was read: {}",
            String::from_utf8_lossy(&note)
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn genotypes_read_as_vcf_numbers_them() {
        // A negative index names no allele (the Python read -1 as the last).
        let r = rec("chr7\t1\t.\tC\tT,<*>\t.\t.\t.\tGT:DP\t1|-1:9");
        let (b, phased) = r.bases().unwrap();
        assert_eq!(b, vec![Some("T"), None]);
        assert!(phased);
        assert!(r.has_alt_call().unwrap());
        let r = rec("chr7\t1\t.\tC\tT\t.\t.\t.\tGT\t0/");
        assert_eq!(r.gt().unwrap_err().code, 2);
        let r = rec("chr7\t1\t.\tC\tT\t.\t.\t.\tGT\t0/5");
        assert_eq!(r.bases().unwrap().0, vec![Some("C"), None]);
        let r = rec("chr7\t1\t.\tC\tT\t.\t.\t.\tGT\t-3/0");
        assert_eq!(r.bases().unwrap().0, vec![None, Some("C")]);
    }

    #[test]
    fn csq_fields_read_like_a_dict_of_a_zip() {
        let f = Csq(vec!["A".into(), "B".into(), "A".into()], false);
        let r = rec("chr7\t1\t.\tC\tT\t.\t.\tCSQ=x|y|z,p|q\tGT\t0/1");
        let e = r.csq(&f);
        assert_eq!((e[0].get("A"), e[0].get("B")), ("z", "y"));
        assert_eq!((e[1].get("A"), e[1].get("C")), ("p", ""));
        let h = Csq::from_header([
            "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"VEP. Format: Allele|SYMBOL\">",
        ]);
        assert_eq!(h.0, ["Allele", "SYMBOL"]);
        assert!(!h.1);
        let h = Csq::from_header([
            "##INFO=<ID=ClinVar_CLNSIG,Number=.,Type=String,Description=\"CLNSIG. CLNSIG field from [PATH]/clinvar_pathogenic_chr.vcf.gz\">",
            "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"VEP. Format: Allele|ClinVar_CLNSIG\">",
        ]);
        assert_eq!(h.0, ["Allele", "ClinVar_CLNSIG"]);
        assert!(h.1);
    }

    /// An index beside the VCF that lists only chr1, dated before the file,
    /// at the very same time or after it, never hides the file's chr2
    /// record: og reads only an index it built for this file.
    #[test]
    fn an_index_og_did_not_build_never_hides_a_chromosome() {
        use std::fs::{self, File};
        use std::num::NonZero;
        use std::time::Duration;
        let dir = std::env::temp_dir().join(format!("og-lookup-index-age-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let (gz, tbi) = (dir.join("x.vcf.gz"), dir.join("x.vcf.gz.tbi"));
        let bgzip = |text: &str| {
            let mut w = og_io::bgzf::Writer::new(File::create(&gz).unwrap(), NonZero::<usize>::MIN)
                .unwrap();
            w.write_all(text.as_bytes()).unwrap();
            w.finish().unwrap();
        };
        let head = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=600000>\n##contig=<ID=chr2,length=600>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\n";
        let chr1 = "chr1\t100\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n";
        let far = "chr1\t500000\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n";
        let chr2 = "chr2\t200\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n";
        bgzip(&format!("{head}{chr1}"));
        let built = og_io::tabix_write::build(File::open(&gz).unwrap()).unwrap();
        built.write_tbi(&tbi, true).unwrap();
        bgzip(&format!("{head}{chr1}{far}{chr2}"));
        let vcf_time = fs::metadata(&gz).unwrap().modified().unwrap();
        let gz_s = gz.to_string_lossy().into_owned();
        for (chrom, pos) in [("2", 200), ("1", 500_000)] {
            let span = Span {
                chrom,
                start: pos,
                end: pos,
            };
            for (age, t) in [
                ("older", vcf_time - Duration::from_secs(60)),
                ("equal", vcf_time),
                ("newer", vcf_time + Duration::from_secs(60)),
            ] {
                File::options()
                    .write(true)
                    .open(&tbi)
                    .unwrap()
                    .set_modified(t)
                    .unwrap();
                let mut note = Vec::new();
                let got = read(&gz_s, "shown.vcf.gz", span, &mut note).unwrap();
                let found: Vec<(String, u64)> = got
                    .records
                    .iter()
                    .map(|r| (r.chrom.clone(), r.pos))
                    .collect();
                assert_eq!(found, [(chrom.to_owned(), pos)], "chr{chrom}, index {age}");
                let note = String::from_utf8(note).unwrap();
                assert!(
                    note.contains("the index beside shown.vcf.gz was not built by og"),
                    "index {age}: {note}"
                );
            }
        }
        // The index og builds for the file is read, with no note.
        og_io::owned_index::own(&gz).unwrap();
        let mut note = Vec::new();
        let span = Span {
            chrom: "2",
            start: 200,
            end: 200,
        };
        assert_eq!(
            read(&gz_s, "shown.vcf.gz", span, &mut note)
                .unwrap()
                .records
                .len(),
            1
        );
        assert!(note.is_empty(), "{}", String::from_utf8_lossy(&note));
        fs::remove_dir_all(&dir).unwrap();
    }
}
