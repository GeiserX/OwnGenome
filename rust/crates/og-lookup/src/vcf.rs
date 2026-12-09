//! The records of one region of a VCF, through its tabix index when it has
//! one, else by streaming the whole file and keeping only that region.

use crate::Error;
use crate::query::norm_chrom;
use og_io::{Lines, Utf8, tabix};
use std::io::Write;
use std::path::Path;

/// Alleles that stand for "any other allele", not a variant.
const SYMBOLIC: [&str; 3] = ["<*>", "<NON_REF>", "*"];

/// The CSQ field names of VEP's header line, in order.
#[derive(Debug, Clone, Default)]
pub struct Csq(pub Vec<String>);

impl Csq {
    /// The names from the `##INFO=<ID=CSQ,...Format: a|b|c">` line among
    /// `header`, or none.
    pub fn from_header<'a>(header: impl IntoIterator<Item = &'a str>) -> Csq {
        for h in header {
            if let Some(rest) = h.strip_prefix("##INFO=<ID=CSQ,")
                && let Some(at) = rest.find("Format: ")
            {
                let tail = &rest[at + "Format: ".len()..];
                // `[^"]+"`: at least one character, then a quote.
                if let Some(q) = tail.find('"').filter(|&q| q > 0) {
                    let names = pycompat::text::strip(&tail[..q], None);
                    return Csq(names.split('|').map(str::to_owned).collect());
                }
            }
        }
        Csq(Vec::new())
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
    /// The last base: INFO/END when it is a number, else the last base of REF.
    pub end: u64,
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
        };
        r.end = match r.info_str("END") {
            Some(e) if !e.is_empty() && e.bytes().all(|b| b.is_ascii_digit()) => {
                e.parse().unwrap_or(u64::MAX)
            }
            _ => pos + (r.ref_.chars().count().max(1) as u64) - 1,
        };
        Ok(r)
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
    pub fn gt(&self) -> Result<(Vec<Option<i128>>, bool), Error> {
        let g = self.fmt("GT").unwrap_or("");
        if g.is_empty() {
            return Ok((Vec::new(), false));
        }
        let idx = g
            .split(['/', '|'])
            .map(|a| if a == "." { Ok(None) } else { int(a).map(Some) })
            .collect::<Result<_, _>>()?;
        Ok((idx, g.contains('|')))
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

/// The records of one region, with the header's CSQ fields.
#[derive(Debug, Default)]
pub struct Region {
    pub csq: Csq,
    pub records: Vec<Rec>,
}

/// A region to read: a normalised chromosome and 1-based inclusive bounds.
#[derive(Debug, Clone, Copy)]
pub struct Span<'a> {
    pub chrom: &'a str,
    pub start: u64,
    pub end: u64,
}

/// The records of `path` that overlap `span` (a reference block by its
/// END, a deletion by its REF), in file order: through the `.tbi` or `.csi`
/// beside the file when there is one, else by streaming the whole file,
/// which `note` is told. An index older than the file that does not list
/// the region's chromosome is not trusted either: the file may have gained
/// that chromosome after the index was built.
pub fn read(path: &str, span: Span, note: &mut dyn Write) -> Result<Region, Error> {
    {
        let index = [".tbi", ".csi"]
            .iter()
            .map(|x| format!("{path}{x}"))
            .find(|p| Path::new(p).is_file());
        if let Some(index) = index.as_deref() {
            match read_indexed(path, index, span, older(index, path)) {
                Ok(Some(r)) => return Ok(r),
                Ok(None) => {
                    let _ = writeln!(
                        note,
                        "NOTE: the index {index} is older than {path} and does not list {}; reading the whole file (bcftools index -f -t rebuilds it).",
                        crate::query::contig_name(span.chrom)
                    );
                }
                Err(e) => {
                    let _ = writeln!(
                        note,
                        "NOTE: the index of {path} could not be read for {}:{}-{} ({}); reading the whole file.",
                        crate::query::contig_name(span.chrom),
                        span.start,
                        span.end,
                        e.msg
                    );
                }
            }
        } else {
            let _ = writeln!(
                note,
                "NOTE: {path} has no .tbi index; reading the whole file (bcftools index -t makes this fast)."
            );
        }
    }
    read_stream(path, span, note)
}

/// Whether `index` was last written before `path`, the way og-bloodtype
/// judges an index. A time that cannot be read counts as not older.
fn older(index: &str, path: &str) -> bool {
    let mtime = |p: &str| std::fs::metadata(p).and_then(|m| m.modified()).ok();
    matches!((mtime(index), mtime(path)), (Some(i), Some(v)) if i < v)
}

/// Keeps `r` when it overlaps `span`.
fn overlaps(r: &Rec, span: Span) -> bool {
    r.chrom == span.chrom && r.pos <= span.end && r.end >= span.start
}

/// The header through the top of the file, then each index sequence that
/// names the region's chromosome, through the index. `None` when the index
/// is `stale` (older than the file) and names no such sequence.
///
/// Age alone does not condemn an index: Nextflow publishes a VCF and its
/// index as separate copies, and the small index finishes first, so a fresh
/// index often has the earlier time.
fn read_indexed(path: &str, index: &str, span: Span, stale: bool) -> Result<Option<Region>, Error> {
    let file = og_io::open(path).map_err(|e| Error::io(&e, path))?;
    let mut header = Vec::new();
    for line in Lines::new(file, Utf8::Replace) {
        let line = line.map_err(|e| Error::io(&e, path))?;
        if !line.starts_with('#') {
            break;
        }
        if line.starts_with("##") {
            header.push(line);
        }
    }
    let csq = Csq::from_header(header.iter().map(String::as_str));
    let mut reader = tabix::Reader::with_index(path, index).map_err(|e| Error::io(&e, path))?;
    let names: Vec<String> = reader
        .index()
        .names()
        .iter()
        .filter(|n| norm_chrom(n) == span.chrom)
        .cloned()
        .collect();
    if stale && names.is_empty() {
        return Ok(None);
    }
    let mut records = Vec::new();
    for name in names {
        for line in reader.query(&name, span.start.saturating_sub(1), span.end) {
            let line = line.map_err(|e| Error::io(&e, path))?;
            let text = String::from_utf8_lossy(&line);
            // A lone \r ends a line in Python's text mode.
            for part in text.split('\r') {
                if let Some(r) = region_line(part, span)? {
                    records.push(r);
                }
            }
        }
    }
    Ok(Some(Region { csq, records }))
}

/// A data line of the region, or `None` for one outside it (or too short
/// to be a record).
fn region_line(line: &str, span: Span) -> Result<Option<Rec>, Error> {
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
    let r = Rec::parse(&c)?;
    Ok(overlaps(&r, span).then_some(r))
}

/// The lengths of GRCh38's primary chromosomes, as
/// `assets/ownhealth/grch38_refget.tsv` gives them (NCBI GCF_000001405.26).
const GRCH38_LENGTHS: [(&str, u64); 24] = [
    ("1", 248_956_422),
    ("2", 242_193_529),
    ("3", 198_295_559),
    ("4", 190_214_555),
    ("5", 181_538_259),
    ("6", 170_805_979),
    ("7", 159_345_973),
    ("8", 145_138_636),
    ("9", 138_394_717),
    ("10", 133_797_422),
    ("11", 135_086_622),
    ("12", 133_275_309),
    ("13", 114_364_328),
    ("14", 107_043_718),
    ("15", 101_991_189),
    ("16", 90_338_345),
    ("17", 83_257_441),
    ("18", 80_373_285),
    ("19", 58_617_616),
    ("20", 64_444_167),
    ("21", 46_709_983),
    ("22", 50_818_468),
    ("X", 156_040_895),
    ("Y", 57_227_415),
];

/// The lengths of GRCh37's primary chromosomes (hg19 gives the same), from
/// the Genome Reference Consortium's GRCh37 assembly (GCF_000001405.13).
const GRCH37_LENGTHS: [(&str, u64); 24] = [
    ("1", 249_250_621),
    ("2", 243_199_373),
    ("3", 198_022_430),
    ("4", 191_154_276),
    ("5", 180_915_260),
    ("6", 171_115_067),
    ("7", 159_138_663),
    ("8", 146_364_022),
    ("9", 141_213_431),
    ("10", 135_534_747),
    ("11", 135_006_516),
    ("12", 133_851_895),
    ("13", 115_169_878),
    ("14", 107_349_540),
    ("15", 102_531_392),
    ("16", 90_354_753),
    ("17", 81_195_210),
    ("18", 78_077_248),
    ("19", 59_128_983),
    ("20", 63_025_520),
    ("21", 48_129_895),
    ("22", 51_304_566),
    ("X", 155_270_560),
    ("Y", 59_373_566),
];

/// Names of GRCh37 and its FASTA files: hg19 (UCSC), b37 and
/// `Homo_sapiens_assembly19` (the Broad's bundle), `human_g1k_v37` and
/// `hs37d5` (the 1000 Genomes Project's).
const GRCH37_NAMES: [&str; 7] = [
    "grch37",
    "hg19",
    "b37",
    "homo_sapiens_assembly19",
    "human_g1k_v37",
    "hs37d5",
    "hs37",
];

/// Whether `text` names GRCh37 by one of [`GRCH37_NAMES`], as a word of its
/// own: not, say, `hg191` or `ab37`.
fn names_grch37(text: &str) -> bool {
    let lower = text.to_ascii_lowercase();
    GRCH37_NAMES.iter().any(|b| {
        lower.match_indices(b).any(|(i, m)| {
            !lower[..i].ends_with(|c: char| c.is_ascii_alphanumeric())
                && !lower[i + m.len()..].starts_with(|c: char| c.is_ascii_digit())
        })
    })
}

/// The header-only build check of a streamed file, the part of the intake
/// check (`scripts/lib/input-validation.sh`) that needs no index. A primary
/// chromosome declared with its GRCh37 length, or a `##contig` line whose
/// `assembly` or a `##reference` line that names GRCh37 or one of its FASTA
/// files, is refused. `##assembly` is not read: VCF keeps it for the file of
/// assembled breakpoint contigs, whose URL says nothing of the positions. `Ok(true)` when every primary chromosome that
/// declares a length has GRCh38's, and one does; else the build is not
/// verified (no length, or a length of neither build, as a test slice has).
fn check_build(path: &str, header: &[String]) -> Result<bool, Error> {
    let (mut grch38, mut other) = (false, false);
    for line in header {
        let lower = line.to_ascii_lowercase();
        if lower.starts_with("##reference=") && names_grch37(line) {
            return Err(Error::other(format!(
                "{path} names another build ({line}); lookup reads GRCh38 positions"
            )));
        }
        let Some(body) = line.strip_prefix("##contig=<") else {
            continue;
        };
        let body = body.strip_suffix('>').unwrap_or(body);
        let field = |key: &str| {
            body.split(',')
                .find_map(|kv| kv.strip_prefix(key)?.strip_prefix('='))
        };
        if field("assembly").is_some_and(names_grch37) {
            return Err(Error::other(format!(
                "{path} names another build ({line}); lookup reads GRCh38 positions"
            )));
        }
        let (Some(id), Some(Ok(length))) = (field("ID"), field("length").map(str::parse::<u64>))
        else {
            continue;
        };
        let chrom = norm_chrom(id);
        let length_in =
            |table: &[(&str, u64)]| table.iter().any(|(c, n)| *c == chrom && *n == length);
        if length_in(&GRCH37_LENGTHS) {
            return Err(Error::other(format!(
                "{path} declares {id} with GRCh37's length {length}: the file is of another build, \
                 and lookup reads GRCh38 positions"
            )));
        }
        if length_in(&GRCH38_LENGTHS) {
            grch38 = true;
        } else if GRCH38_LENGTHS.iter().any(|(c, _)| *c == chrom) {
            other = true;
        }
    }
    Ok(grch38 && !other)
}

/// Streams the whole file (plain, gzip or BGZF on several cores). Its
/// header must not name another build, which is checked before any record
/// is read; `note` is told when it declares no length to check the build by.
fn read_stream(path: &str, span: Span, note: &mut dyn Write) -> Result<Region, Error> {
    let file = og_io::bgzf::open(path, og_io::bgzf::workers()).map_err(|e| Error::io(&e, path))?;
    let mut lines = Lines::new(file, Utf8::Replace);
    let mut header = Vec::new();
    let mut records = Vec::new();
    let mut line = String::new();
    let mut checked = false;
    let mut check = |header: &[String]| -> Result<(), Error> {
        if !check_build(path, header)? {
            let _ = writeln!(
                note,
                "NOTE: the header of {path} does not give GRCh38's chromosome lengths, so its build is not verified; lookup reads its positions as GRCh38."
            );
        }
        Ok(())
    };
    while lines
        .read_line(&mut line)
        .map_err(|e| Error::io(&e, path))?
    {
        let l = line.strip_suffix('\n').unwrap_or(&line);
        if l.starts_with("##") {
            header.push(l.to_owned());
            continue;
        }
        if !checked {
            check(&header)?;
            checked = true;
        }
        if !l.starts_with('#')
            && let Some(r) = region_line(l, span)?
        {
            records.push(r);
        }
    }
    if !checked {
        check(&header)?;
    }
    let csq = Csq::from_header(header.iter().map(String::as_str));
    Ok(Region { csq, records })
}

#[cfg(test)]
mod tests {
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
        let f = Csq(vec!["A".into(), "B".into(), "A".into()]);
        let r = rec("chr7\t1\t.\tC\tT\t.\t.\tCSQ=x|y|z,p|q\tGT\t0/1");
        let e = r.csq(&f);
        assert_eq!((e[0].get("A"), e[0].get("B")), ("z", "y"));
        assert_eq!((e[1].get("A"), e[1].get("C")), ("p", ""));
        let h = Csq::from_header([
            "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"VEP. Format: Allele|SYMBOL\">",
        ]);
        assert_eq!(h.0, ["Allele", "SYMBOL"]);
    }

    fn streamed(name: &str, header: &str) -> (Result<Region, Error>, String) {
        let dir =
            std::env::temp_dir().join(format!("og-lookup-build-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("calls.vcf");
        std::fs::write(
            &path,
            format!("##fileformat=VCFv4.2\n{header}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"),
        )
        .unwrap();
        let mut note = Vec::new();
        let span = Span {
            chrom: "1",
            start: 1000,
            end: 1000,
        };
        let got = read(path.to_str().unwrap(), span, &mut note);
        std::fs::remove_dir_all(&dir).unwrap();
        (got, String::from_utf8(note).unwrap())
    }

    #[test]
    fn a_streamed_file_of_another_build_is_refused() {
        let (got, _) = streamed("grch37", "##contig=<ID=chr1,length=249250621>\n");
        let Err(e) = got else {
            panic!("a GRCh37 chr1 length must be refused")
        };
        assert!(e.msg.contains("GRCh37's length 249250621"), "{}", e.msg);
        let (got, _) = streamed(
            "declared",
            "##reference=file:///ref/hg19.fa\n##contig=<ID=chr1>\n",
        );
        assert!(got.is_err(), "a declared hg19 reference must be refused");
        let (got, _) = streamed("contig-assembly", "##contig=<ID=chr1,assembly=GRCh37>\n");
        let Err(e) = got else {
            panic!("a contig declared on GRCh37 must be refused")
        };
        assert!(e.msg.contains("another build"), "{}", e.msg);
        // The header is refused before any record is read: a BGZF file
        // whose record block is cut off fails on its header, not on the
        // broken block.
        let dir = std::env::temp_dir().join(format!(
            "og-lookup-build-{}-before-records",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("calls.vcf.gz");
        let mut w = og_io::bgzf::Writer::new(Vec::new(), og_io::bgzf::workers()).unwrap();
        w.write_all(
            b"##fileformat=VCFv4.2\n##contig=<ID=chr1,assembly=hg19>\n\
              #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
        )
        .unwrap();
        let mut bytes = w.finish().unwrap();
        // Drop the end-of-file block and start a record block that ends early.
        bytes.truncate(bytes.len() - 28);
        bytes.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 6, 0]);
        std::fs::write(&path, bytes).unwrap();
        let span = Span {
            chrom: "1",
            start: 1000,
            end: 1000,
        };
        let got = read(path.to_str().unwrap(), span, &mut Vec::new());
        std::fs::remove_dir_all(&dir).unwrap();
        let Err(e) = got else {
            panic!("a contig declared on hg19 must be refused")
        };
        assert!(e.msg.contains("another build"), "{}", e.msg);
        // The reference FASTA of a GRCh37 build, with no contig length: refused.
        for fasta in [
            "file:///ref/hs37d5.fa.gz",
            "/data/human_g1k_v37.fasta",
            "/bundle/b37/Homo_sapiens_assembly19.fasta",
            "human_b37.fa",
        ] {
            let (got, _) = streamed("fasta", &format!("##reference={fasta}\n##contig=<ID=1>\n"));
            let Err(e) = got else {
                panic!("a GRCh37 reference {fasta} must be refused")
            };
            assert!(e.msg.contains("another build"), "{fasta}: {}", e.msg);
        }
        let (got, _) = streamed("b37", "##contig=<ID=1,assembly=b37>\n");
        assert!(got.is_err(), "a contig declared on b37 must be refused");
        // ##assembly names the file of assembled breakpoint contigs, not the
        // build: with GRCh38's lengths the file is read as GRCh38.
        let (got, note) = streamed(
            "breakpoint-assembly",
            "##assembly=https://example.org/hg19/contigs.fa\n##contig=<ID=chr1,length=248956422>\n",
        );
        assert_eq!(got.unwrap().records.len(), 1);
        assert!(!note.contains("not verified"), "{note}");
        // GRCh38 named on a contig is not mistaken for GRCh37.
        let (got, _) = streamed("contig-grch38", "##contig=<ID=chr1,assembly=GRCh38>\n");
        assert_eq!(got.unwrap().records.len(), 1);

        let (got, note) = streamed("grch38", "##contig=<ID=chr1,length=248956422>\n");
        assert_eq!(got.unwrap().records.len(), 1);
        assert!(!note.contains("not verified"), "{note}");

        let (got, note) = streamed("unknown", "##contig=<ID=chr1>\n");
        assert_eq!(got.unwrap().records.len(), 1);
        assert!(note.contains("build is not verified"), "{note}");

        // A test slice's short contig is no build: read, with the note.
        let (got, note) = streamed("slice", "##contig=<ID=chr1,length=1000000>\n");
        assert_eq!(got.unwrap().records.len(), 1);
        assert!(note.contains("build is not verified"), "{note}");
    }

    #[test]
    fn the_grch38_lengths_are_the_refget_tables() {
        let table = include_str!("../../../../assets/ownhealth/grch38_refget.tsv");
        let mut from_table: Vec<(String, u64)> = table
            .lines()
            .filter(|l| !l.starts_with('#'))
            .filter_map(|l| {
                let c: Vec<&str> = l.split('\t').collect();
                let id = c.first()?.strip_prefix("chr")?;
                let length = c.get(2)?.parse().ok()?;
                GRCH38_LENGTHS
                    .iter()
                    .any(|(k, _)| *k == id)
                    .then(|| (id.to_owned(), length))
            })
            .collect();
        from_table.sort();
        let mut ours: Vec<(String, u64)> = GRCH38_LENGTHS
            .iter()
            .map(|(c, n)| ((*c).to_owned(), *n))
            .collect();
        ours.sort();
        assert_eq!(from_table, ours);
    }
}
