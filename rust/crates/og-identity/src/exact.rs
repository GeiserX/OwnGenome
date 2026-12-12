//! Every sketch carries the plan and the fingerprint of the files used
//! for extraction. A variants-only VCF counts its exact panel calls only.
//!
//! somalier 0.3.7 reads a VCF at each panel site through `get_variant`
//! (`somalier.nim`): it queries `CHROM:POS+1-POS+2`, takes the first record
//! that starts at the site with REF and the first ALT equal to the site's
//! two alleles in either order, and otherwise keeps the first "gVCF-like"
//! record it met (one allele, or an ALT that is `.` or symbolic, `<...>`).
//! When the header declares AD and the record it took gives none, it reads
//! `MIN_DP` or `DP` as the reference depth of a gVCF-like record: a
//! hom-ref genotype. In a gVCF that record is a reference block, and the
//! genotype is right. In a VCF that lists only its variant calls it is
//! not: a PASS `<DEL>` spanning panel sites, or a record whose second ALT
//! is symbolic and whose sample has no GT and no AD, turns into a hom-ref
//! call the file never made, and two such files share sites neither
//! called.
//!
//! `og identity extract` runs Somalier and applies the mask on every VCF without
//! reference blocks ([`crate::header::Format::Vcf`]). It keeps the counts
//! of a panel site only when the record somalier reads there is an exact
//! call (`exact_call`), zeroes every other site, and marks the name the
//! sketch stores: its fixed head [`RAW`] becomes [`MARKED`]. somalier
//! names a VCF's sketch after the plan's prefix and the VCF's own sample
//! column, so a mark placed after the prefix could be the start of a label
//! (a VCF whose sample is `exact-1`); the head comes before the plan's
//! token, where no label reaches, so a raw sketch's name never starts with
//! the marked prefix. The rule is positive:
//! a site counts for what its record holds, never for what somalier
//! filled in. `bind` refuses a VCF's sketch without the mark, and a pairs
//! table whose input name lacks it, so a comparison made on the raw
//! sketch never decides anything.

use crate::label::Role;
use sha2::{Digest, Sha256};
use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::{BufRead, Read};
use std::path::Path;
use std::process::{Command, Stdio};
use std::rc::Rc;

use crate::{IdentityError, Refusal};
use crate::{evidence, record};

/// The fixed head of the name `somalier extract --sample-prefix` gives a
/// sketch: the prefix is `og-<token>-` ([`crate::bind::Plan::sketch_prefix`]).
pub const RAW: &str = "og-";

/// Only the combined extractor can issue this mark. Older `og.exact-`
/// sketches could have been extracted and masked from different files.
/// Keep the same length because Somalier stores it in one byte.
pub const MARKED: &str = "og.mask2-";

/// Unmasked counts also need a completed name distinct from a raw plan.
pub const BOUND: &str = "og.bound-";

/// The plan prefix alone says nothing about which file the caller gave
/// extract. Include the fingerprint computed independently by each side.
/// Somalier stores the name length in one byte. Keep 128 digest bits.
pub fn marked_prefix(prefix: &str, fingerprint: &str, masked: bool) -> String {
    let head = if masked { MARKED } else { BOUND };
    let digest =
        record::sha256_hex(format!("og-extract-v1\n{head}\n{prefix}\n{fingerprint}\n").as_bytes());
    format!("{head}{}-", &digest[..32])
}

fn valid_digest(t: &str) -> bool {
    t.len() == 32
        && t.bytes()
            .all(|c| c.is_ascii_hexdigit() && !c.is_ascii_uppercase())
}

/// An older anchor could have been made from another input under
/// the requested plan. When that input is absent, a new decision key
/// alone cannot refresh it. Never compare against such a sketch.
pub(crate) fn anchor_id(path: &Path) -> Result<String, IdentityError> {
    let id = record::sketch_id(path)?;
    let digest = id
        .strip_prefix(BOUND)
        .or_else(|| id.strip_prefix(MARKED))
        .and_then(|name| name.split_once('-'));
    if !digest.is_some_and(|(hash, _)| valid_digest(hash)) {
        return Err(bad(
            "the first input's sketch lacks extraction evidence. Give the first input again so it can be sketched again.",
        ));
    }
    Ok(id)
}

/// The contig names somalier counts as X and as Y (`common.nim`
/// `isAutosomal`, `somalier.nim` `get_ref_alt_counts`): their sites go to
/// the sketch's X and Y lists, in that order after the autosomes.
const X: [&str; 4] = ["X", "chrX", "NC_000023.10", "NC_000023.11"];
const Y: [&str; 4] = ["Y", "chrY", "NC_000024.9", "NC_000024.10"];

fn bad(what: &'static str) -> IdentityError {
    IdentityError::Failed(Refusal::new(what))
}

/// The sketch's bytes split: the head up to the name, the name, the three
/// list lengths, and the counts.
struct Sketch {
    version: u8,
    name: String,
    lens: [u16; 3],
    counts: Vec<[u32; 3]>,
}

fn read(bytes: &[u8]) -> Result<Sketch, IdentityError> {
    let short = || bad("the sketch is short");
    let (&version, rest) = bytes.split_first().ok_or_else(short)?;
    let (&n, rest) = rest.split_first().ok_or_else(short)?;
    let name = rest.get(..usize::from(n)).ok_or_else(short)?;
    let rest = &rest[usize::from(n)..];
    let lens_bytes = rest.get(..6).ok_or_else(short)?;
    let lens = [0, 1, 2].map(|i| u16::from_le_bytes([lens_bytes[2 * i], lens_bytes[2 * i + 1]]));
    let rest = &rest[6..];
    let total: usize = lens.iter().map(|&l| usize::from(l)).sum();
    if rest.len() != total * 12 {
        return Err(bad("its counts do not fill the sites it declares"));
    }
    let counts = rest
        .chunks_exact(12)
        .map(|c| {
            [0, 1, 2]
                .map(|i| u32::from_le_bytes([c[4 * i], c[4 * i + 1], c[4 * i + 2], c[4 * i + 3]]))
        })
        .collect();
    Ok(Sketch {
        version,
        name: String::from_utf8(name.to_vec()).map_err(|_| bad("an unreadable name"))?,
        lens,
        counts,
    })
}

fn write(s: &Sketch) -> Result<Vec<u8>, IdentityError> {
    let name = s.name.as_bytes();
    let n = u8::try_from(name.len()).map_err(|_| bad("the marked name is too long"))?;
    let mut out = vec![s.version, n];
    out.extend_from_slice(name);
    for l in s.lens {
        out.extend_from_slice(&l.to_le_bytes());
    }
    for c in &s.counts {
        for v in c {
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    Ok(out)
}

/// A locus: contig and 1-based position.
type Locus = (String, u64);

/// One record of the VCF that starts at a panel site: what [`exact_call`]
/// reads of it.
struct Rec {
    re: String,
    alts: Vec<String>,
    filter: String,
    /// The sample's GT has every allele called.
    called: bool,
}

/// An allele written out as bases: never symbolic (`<DEL>`), a spanning
/// deletion (`*`), a missing allele (`.`) or a breakend.
fn bases(allele: &str) -> bool {
    !allele.is_empty()
        && allele
            .bytes()
            .all(|c| matches!(c.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'N'))
}

/// Whether the records starting at a panel site whose alleles are `re` and
/// `alt` (the sites file's REF and ALT) hold its exact call. The record
/// somalier reads is the first whose REF and first ALT are the site's
/// alleles in either order (`get_variant`). It is the exact call when its
/// FILTER is `PASS` or `.`, its REF and first ALT are the site's REF and
/// ALT in that order, every allele it lists is written out as bases, and
/// the sample's GT has no missing allele. A record with more ALTs counts
/// when its first ALT is the site's: somalier reads that one.
fn exact_call(recs: &[Rec], re: &str, alt: &str) -> bool {
    let read = recs.iter().find(|r| {
        r.alts
            .first()
            .is_some_and(|first| (r.re == re && first == alt) || (r.re == alt && first == re))
    });
    read.is_some_and(|r| {
        (r.filter == "PASS" || r.filter == ".")
            && r.re == re
            && r.alts[0] == alt
            && bases(&r.re)
            && r.alts.iter().all(|a| bases(a))
            && r.called
    })
}

/// Whether the GT of the first sample of a record, by its FORMAT, has
/// every allele called.
fn gt_called(format: Option<&str>, sample: Option<&str>) -> bool {
    let (Some(format), Some(sample)) = (format, sample) else {
        return false;
    };
    let Some(at) = format.split(':').position(|k| k == "GT") else {
        return false;
    };
    let Some(gt) = sample.split(':').nth(at) else {
        return false;
    };
    !gt.is_empty()
        && gt
            .split(['/', '|'])
            .all(|a| !a.is_empty() && a.bytes().all(|c| c.is_ascii_digit()))
}

// Hash the same stream that feeds the decoder, including gzip headers
// and padding. Reopening the path could hash a different file.
// Any trailing bytes the decoder skips give a different digest at bind
// and therefore cause a refusal.
struct MaskInput {
    file: fs::File,
    hash: Rc<RefCell<Sha256>>,
}

impl Read for MaskInput {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.file.read(buf)?;
        self.hash.borrow_mut().update(&buf[..n]);
        Ok(n)
    }
}

/// The records of `vcf` that start at panel sites, by locus, in file
/// order.
fn records_at(
    vcf: &Path,
    loci: &BTreeSet<Locus>,
    hash: Rc<RefCell<Sha256>>,
) -> Result<BTreeMap<Locus, Vec<Rec>>, IdentityError> {
    let fail =
        |e: std::io::Error| IdentityError::Failed(Refusal::new("cannot read the VCF").cause(&e));
    let r = og_io::reader(MaskInput {
        file: fs::File::open(vcf).map_err(fail)?,
        hash,
    })
    .map_err(fail)?;
    let mut out: BTreeMap<Locus, Vec<Rec>> = BTreeMap::new();
    for line in r.lines() {
        let line = line.map_err(fail)?;
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let mut f = line.split('\t');
        let (Some(chrom), Some(pos), Some(_), Some(re), Some(alt)) =
            (f.next(), f.next(), f.next(), f.next(), f.next())
        else {
            continue;
        };
        let Ok(pos) = pos.parse::<u64>() else {
            continue;
        };
        let key = (chrom.to_owned(), pos);
        if !loci.contains(&key) {
            continue;
        }
        let (_qual, filter, _info, format, sample) =
            (f.next(), f.next(), f.next(), f.next(), f.next());
        out.entry(key).or_default().push(Rec {
            re: re.to_owned(),
            alts: alt.split(',').map(str::to_owned).collect(),
            filter: filter.unwrap_or("").to_owned(),
            called: gt_called(format, sample),
        });
    }
    Ok(out)
}

/// The only producer of a marked sketch. A caller supplies one input and
/// one panel, never a raw sketch or an independent source for the mask.
/// The caller keeps staged files stable until bind checks the plan again.
pub(crate) fn extract(
    input: &Path,
    sites: &Path,
    reference: &Path,
    prefix: &str,
    role: Role,
    dir: &Path,
) -> Result<usize, IdentityError> {
    let token = prefix.strip_prefix(RAW).and_then(|p| p.strip_suffix('-'));
    if !token.is_some_and(valid_digest) {
        return Err(bad("the prefix is not a plan's"));
    }
    // Parse the same ordered query that we give Somalier. This also
    // diagnoses malformed panels before the external tool runs.
    let panel = record::sites_in_order(sites)?;
    // Never search an existing directory, including on retry. Keep the
    // tool's sample-derived filename private and discard both tool streams.
    let mut builder = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(0o700);
    }
    builder
        .create(dir)
        .map_err(|_| bad("cannot create a fresh sketch folder"))?;
    let result = (|| {
        let status = Command::new("somalier")
            .env("SOMALIER_SAMPLE_NAME", role.as_str())
            .arg("extract")
            .arg("-d")
            .arg(dir)
            .arg("--sample-prefix")
            .arg(prefix)
            .arg("--sites")
            .arg(sites)
            .arg("-f")
            .arg(reference)
            .arg(input)
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .status();
        if !status.is_ok_and(|s| s.success()) {
            return Err(bad("somalier extract failed on the file"));
        }
        let invalid = || bad("somalier extract must write one regular sketch");
        let mut raw = None;
        for entry in fs::read_dir(dir).map_err(|_| invalid())? {
            let entry = entry.map_err(|_| invalid())?;
            if entry
                .path()
                .extension()
                .is_some_and(|ext| ext == "somalier")
            {
                if raw.is_some() || !entry.file_type().map_err(|_| invalid())?.is_file() {
                    return Err(invalid());
                }
                raw = Some(entry.path());
            }
        }
        let sketch = raw.ok_or_else(invalid)?;
        let zeroed = finish(
            input,
            panel,
            &sketch,
            prefix,
            Some(reference),
            role == Role::Vcf,
        )?;
        fs::rename(sketch, dir.join("result.somalier"))
            .map_err(|_| bad("cannot stage the sketch"))?;
        Ok(zeroed)
    })();
    if result.is_err() {
        let _ = fs::remove_dir_all(dir);
    }
    result
}

/// Validate the raw result, mask only variants-only VCFs, and bind the
/// stored name to the files and ordered query used for this extraction.
fn finish(
    input: &Path,
    all: Vec<(String, u64, String, String)>,
    sketch: &Path,
    prefix: &str,
    reference: Option<&Path>,
    masked: bool,
) -> Result<usize, IdentityError> {
    let bytes = fs::read(sketch)
        .map_err(|e| IdentityError::Failed(Refusal::new("cannot read the sketch").cause(&e)))?;
    let mut s = read(&bytes)?;
    let rest = s
        .name
        .strip_prefix(prefix)
        .ok_or_else(|| bad("the sketch was made under another plan"))?;
    // The sketch's order: somalier's sorted sites, the autosomes first,
    // then X, then Y.
    let query = record::ordered_query(&all);
    let (mut auto, mut x, mut y) = (Vec::new(), Vec::new(), Vec::new());
    for site in all {
        if X.contains(&site.0.as_str()) {
            x.push(site);
        } else if Y.contains(&site.0.as_str()) {
            y.push(site);
        } else {
            auto.push(site);
        }
    }
    if [auto.len(), x.len(), y.len()] != s.lens.map(usize::from) {
        return Err(bad("it holds another number of sites than the sites file"));
    }
    let (zeroed, content) = if masked {
        let ordered: Vec<_> = auto.into_iter().chain(x).chain(y).collect();
        mask(input, &ordered, &mut s.counts)?
    } else {
        (0, record::file_sha256(input)?)
    };
    let fingerprint = evidence::fingerprint(input, &content, reference, Some(&query))?;
    let marked = marked_prefix(prefix, &fingerprint, masked);
    s.name = format!("{marked}{rest}");
    og_io::write_atomic(sketch, &write(&s)?)
        .map_err(|e| IdentityError::Failed(Refusal::new("cannot write the sketch").cause(&e)))?;
    Ok(zeroed)
}

/// Return the digest of the very stream that supplied the VCF records.
fn mask(
    vcf: &Path,
    ordered: &[(String, u64, String, String)],
    counts: &mut [[u32; 3]],
) -> Result<(usize, String), IdentityError> {
    let loci: BTreeSet<Locus> = ordered.iter().map(|(c, p, _, _)| (c.clone(), *p)).collect();
    let hash = Rc::new(RefCell::new(Sha256::new()));
    let found = records_at(vcf, &loci, hash.clone())?;
    let content = record::hex(&hash.take().finalize());
    let mut zeroed = 0;
    for ((chrom, pos, a, b), count) in ordered.iter().zip(counts.iter_mut()) {
        let exact = found
            .get(&(chrom.clone(), *pos))
            .is_some_and(|recs| exact_call(recs, a, b));
        if !exact && *count != [0, 0, 0] {
            *count = [0, 0, 0];
            zeroed += 1;
        }
    }
    Ok((zeroed, content))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(tag: &str) -> std::path::PathBuf {
        let d =
            std::env::temp_dir().join(format!("og-identity-exact-{tag}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        d
    }

    fn sketch_bytes(name: &str, lens: [u16; 3], counts: &[[u32; 3]]) -> Vec<u8> {
        write(&Sketch {
            version: 2,
            name: name.to_owned(),
            lens,
            counts: counts.to_vec(),
        })
        .unwrap()
    }

    #[test]
    fn unmasked_counts_are_preserved_only_under_the_raw_plan() {
        let d = tmp("bound");
        let input = d.join("input");
        let sketch = d.join("raw");
        let panel = || vec![("1".into(), 1, "A".into(), "G".into())];
        fs::write(&input, "first").unwrap();
        let raw = sketch_bytes("og-p-S", [1, 0, 0], &[[7, 9, 1]]);
        for invalid in [&raw[..5], &raw[..raw.len() - 1]] {
            fs::write(&sketch, invalid).unwrap();
            assert!(finish(&input, panel(), &sketch, "og-p-", None, false).is_err());
        }
        fs::write(&sketch, &raw).unwrap();
        assert!(anchor_id(&sketch).is_err());
        assert!(finish(&input, panel(), &sketch, "og-q-", None, false).is_err());
        assert!(finish(&input, vec![], &sketch, "og-p-", None, false).is_err());
        assert_eq!(
            finish(&input, panel(), &sketch, "og-p-", None, false).unwrap(),
            0
        );
        let first = anchor_id(&sketch).unwrap();
        assert!(first.starts_with(BOUND));
        assert_eq!(
            read(&fs::read(&sketch).unwrap()).unwrap().counts,
            [[7, 9, 1]]
        );
        fs::write(&input, "other").unwrap();
        fs::write(&sketch, raw).unwrap();
        finish(&input, panel(), &sketch, "og-p-", None, false).unwrap();
        assert_ne!(first, anchor_id(&sketch).unwrap());
        fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn only_exact_calls_keep_their_counts() {
        let d = tmp("zero");
        // Sites in file order; somalier sorts them: chr1:100, chr1:200,
        // chr2:50, then chrX:10.
        fs::write(
            d.join("sites.vcf"),
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n\
             chrX\t10\t.\tC\tT\nchr2\t50\t.\tG\tA\nchr1\t200\t.\tA\tG\nchr1\t100\t.\tC\tT\n",
        )
        .unwrap();
        // chr1:100 an exact call; chr1:200 covered only by a deletion
        // starting before it; chr2:50 called with its alleles flipped;
        // chrX:10 a call of another allele.
        fs::write(
            d.join("in.vcf"),
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
             chr1\t100\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n\
             chr1\t150\t.\tN\t<DEL>\t50\tPASS\tEND=300\tGT\t0/1\n\
             chr2\t50\t.\tA\tG\t50\tPASS\t.\tGT\t1/1\n\
             chrX\t10\t.\tC\tG\t50\tPASS\t.\tGT\t0/1\n",
        )
        .unwrap();
        let panel = || record::sites_in_order(&d.join("sites.vcf")).unwrap();
        let k = d.join("s.somalier");
        let counts = [[10, 10, 0], [20, 0, 0], [0, 20, 0], [10, 10, 0]];
        fs::write(&k, sketch_bytes("og-p-S", [3, 1, 0], &counts)).unwrap();
        let n = finish(&d.join("in.vcf"), panel(), &k, "og-p-", None, true).unwrap();
        assert_eq!(n, 3);
        let s = read(&fs::read(&k).unwrap()).unwrap();
        let marked = marked_prefix(
            "og-p-",
            &evidence::fingerprint(
                &d.join("in.vcf"),
                &record::file_sha256(&d.join("in.vcf")).unwrap(),
                None,
                Some(&record::query_digest(&d.join("sites.vcf")).unwrap()),
            )
            .unwrap(),
            true,
        );
        assert_eq!(s.name, format!("{marked}S"));
        assert_eq!(
            s.counts,
            [[10, 10, 0], [0, 0, 0], [0, 0, 0], [0, 0, 0]],
            "chr1:200 (the deletion), chr2:50 (REF and ALT swapped) and chrX:10 (another allele) are zeroed"
        );
        // A completed sketch cannot be supplied as a raw result.
        assert!(finish(&d.join("in.vcf"), panel(), &k, "og-p-", None, true).is_err());
        assert_eq!(read(&fs::read(&k).unwrap()).unwrap().name, s.name);
        // A VCF whose sample is named like a mark: its raw sketch still
        // has the raw head, and making it exact still moves only the head.
        for label in ["exact-S", "og.exact-p-S", "og.mask2-p-S", "og-p-S"] {
            let raw = format!("og-p-{label}");
            assert!(!raw.starts_with(&marked), "{raw}");
            fs::write(&k, sketch_bytes(&raw, [3, 1, 0], &counts)).unwrap();
            finish(&d.join("in.vcf"), panel(), &k, "og-p-", None, true).unwrap();
            assert_eq!(
                read(&fs::read(&k).unwrap()).unwrap().name,
                format!("{marked}{label}")
            );
        }
        // Another plan's sketch, or another layout, is refused.
        assert!(finish(&d.join("in.vcf"), panel(), &k, "og-q-", None, true).is_err());
        fs::write(&k, sketch_bytes("og-p-S", [4, 0, 0], &counts)).unwrap();
        assert!(finish(&d.join("in.vcf"), panel(), &k, "og-p-", None, true).is_err());
        let _ = fs::remove_dir_all(&d);
    }

    /// One record shape at a panel site C>T, and whether its counts stay.
    fn kept(records: &[&str]) -> bool {
        let recs: Vec<Rec> = records
            .iter()
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                Rec {
                    re: f[0].to_owned(),
                    alts: f[1].split(',').map(str::to_owned).collect(),
                    filter: f[2].to_owned(),
                    called: gt_called(f.get(3).copied(), f.get(4).copied()),
                }
            })
            .collect();
        exact_call(&recs, "C", "T")
    }

    /// The positive rule, one condition at a time: a site counts only when
    /// the record somalier reads passes, is called, lists the panel's REF
    /// and ALT in order, and holds no allele that is not bases.
    #[test]
    fn a_site_counts_only_for_an_exact_called_record() {
        // Counts: an exact called record, with FILTER PASS or '.'.
        assert!(kept(&["C\tT\tPASS\tGT:AD\t0/1:10,10"]));
        assert!(kept(&["C\tT\t.\tGT\t1|1"]));
        assert!(kept(&["C\tT\tPASS\tGT\t1"]), "a haploid call is called");
        // Counts: more ALTs written out as bases, the panel's ALT first,
        // as somalier reads it.
        assert!(kept(&["C\tT,G\tPASS\tGT\t1/2"]));
        // Zeroed: a FILTERed record, even when a PASS one comes after it
        // (somalier reads the first).
        assert!(!kept(&["C\tT\tLowQual\tGT\t0/1"]));
        assert!(!kept(&["C\tT\tLowQual\tGT\t0/1", "C\tT\tPASS\tGT\t0/1"]));
        // Zeroed: no called GT (rv61's depth fallback has neither GT nor
        // AD), a half-called GT, or no GT at all.
        assert!(!kept(&["C\tT\tPASS\tGT\t./."]));
        assert!(!kept(&["C\tT\tPASS\tGT\t0/."]));
        assert!(!kept(&["C\tT\tPASS\tDP\t30"]));
        assert!(!kept(&["C\tT\tPASS"]));
        // Zeroed: a symbolic, spanning or missing allele anywhere in the
        // record, even after the panel's ALT.
        assert!(!kept(&["C\tT,<DEL>\tPASS\tGT:DP\t./.:30"]));
        assert!(!kept(&["C\tT,<DEL>\tPASS\tGT\t0/1"]));
        assert!(!kept(&["C\tT,*\tPASS\tGT\t0/1"]));
        assert!(!kept(&["C\t<NON_REF>\tPASS\tGT\t0/0"]));
        // Zeroed: the panel's ALT second (somalier reads no exact call),
        // REF and ALT swapped, another allele, or nothing at the site.
        assert!(!kept(&["C\tG,T\tPASS\tGT\t1/2"]));
        assert!(!kept(&["T\tC\tPASS\tGT\t0/1"]));
        assert!(!kept(&["C\tG\tPASS\tGT\t0/1"]));
        assert!(!kept(&[]));
    }
}
