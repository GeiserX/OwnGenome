//! A variants-only VCF's sketch counts its exact panel calls only.
//!
//! somalier 0.3.7 reads a VCF at each panel site through `get_variant`
//! (`somalier.nim`): it queries `CHROM:POS+1-POS+2`, takes the first record
//! that starts at the site with REF and the first ALT equal to the site's
//! two alleles in either order, and otherwise keeps the first "gVCF-like"
//! record it met (one allele, or an ALT that is `.` or symbolic, `<...>`).
//! When the header declares AD and that record gives none, `MIN_DP` or `DP`
//! becomes the reference depth: a hom-ref genotype. In a gVCF that record
//! is a reference block, and the genotype is right. In a VCF that lists
//! only its variant calls it is not: a PASS `<DEL>` spanning panel sites
//! turns each of them into a hom-ref call the file never made, and two
//! such files share sites neither called.
//!
//! [`exact_sketch`] runs after `somalier extract` on every VCF without
//! reference blocks ([`crate::header::Format::Vcf`]): it zeroes each site of
//! the sketch for which the VCF holds no exact record, by somalier's own
//! rule, and marks the name the sketch stores ([`MARK`] after the plan's
//! prefix). `bind` refuses a VCF's sketch without the mark, and a pairs
//! table that names another sketch, so a comparison made on the raw
//! sketch never decides anything. Counts at exact records stay as
//! somalier read them.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::BufRead;
use std::path::Path;

use crate::IdentityError;
use crate::record;

/// What the name of a VCF's sketch carries after the plan's prefix once
/// [`exact_sketch`] has made it.
pub const MARK: &str = "exact-";

/// The contig names somalier counts as X and as Y (`common.nim`
/// `isAutosomal`, `somalier.nim` `get_ref_alt_counts`): their sites go to
/// the sketch's X and Y lists, in that order after the autosomes.
const X: [&str; 4] = ["X", "chrX", "NC_000023.10", "NC_000023.11"];
const Y: [&str; 4] = ["Y", "chrY", "NC_000024.9", "NC_000024.10"];

fn bad(what: &str) -> IdentityError {
    IdentityError::Io(format!("a somalier sketch could not be made exact: {what}"))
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

/// The loci of `vcf` at panel sites, each with the `(REF, first ALT)` of
/// every record that starts there.
fn records_at(
    vcf: &Path,
    loci: &BTreeSet<Locus>,
) -> Result<BTreeMap<Locus, Vec<(String, String)>>, IdentityError> {
    let fail = |e: std::io::Error| IdentityError::Io(format!("cannot read the VCF: {e}"));
    let r = og_io::open(vcf).map_err(fail)?;
    let mut out: BTreeMap<Locus, Vec<(String, String)>> = BTreeMap::new();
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
        if loci.contains(&key) {
            let first = alt.split(',').next().unwrap_or("").to_owned();
            out.entry(key).or_default().push((re.to_owned(), first));
        }
    }
    Ok(out)
}

/// Zeroes each site of `sketch` (made by `somalier extract` from `vcf` with
/// the sites file `sites`) at which `vcf` holds no record somalier would
/// take as the site's exact call, and marks its stored name after
/// `prefix`. Returns how many sites held counts and were zeroed. A sketch
/// marked already is made again the same way.
pub fn exact_sketch(
    vcf: &Path,
    sites: &Path,
    sketch: &Path,
    prefix: &str,
) -> Result<usize, IdentityError> {
    let bytes = fs::read(sketch).map_err(|e| bad(&e.to_string()))?;
    let mut s = read(&bytes)?;
    let Some(rest) = s.name.strip_prefix(prefix) else {
        return Err(bad("the sketch was made under another plan"));
    };
    if !rest.starts_with(MARK) {
        s.name = format!("{prefix}{MARK}{rest}");
    }
    // The sketch's order: somalier's sorted sites, the autosomes first,
    // then X, then Y.
    let all = record::sites_in_order(sites)?;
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
    let ordered: Vec<_> = auto.into_iter().chain(x).chain(y).collect();
    let loci: BTreeSet<Locus> = ordered.iter().map(|(c, p, _, _)| (c.clone(), *p)).collect();
    let found = records_at(vcf, &loci)?;
    let mut zeroed = 0;
    for ((chrom, pos, a, b), count) in ordered.iter().zip(s.counts.iter_mut()) {
        let exact = found.get(&(chrom.clone(), *pos)).is_some_and(|recs| {
            recs.iter()
                .any(|(re, alt)| (re == a && alt == b) || (re == b && alt == a))
        });
        if !exact && *count != [0, 0, 0] {
            *count = [0, 0, 0];
            zeroed += 1;
        }
    }
    og_io::write_atomic(sketch, &write(&s)?).map_err(|e| bad(&format!("cannot write it: {e}")))?;
    Ok(zeroed)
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
        let k = d.join("s.somalier");
        let counts = [[10, 10, 0], [20, 0, 0], [0, 20, 0], [10, 10, 0]];
        fs::write(&k, sketch_bytes("og-p-S", [3, 1, 0], &counts)).unwrap();
        let n = exact_sketch(&d.join("in.vcf"), &d.join("sites.vcf"), &k, "og-p-").unwrap();
        assert_eq!(n, 2);
        let s = read(&fs::read(&k).unwrap()).unwrap();
        assert_eq!(s.name, "og-p-exact-S");
        assert_eq!(
            s.counts,
            [[10, 10, 0], [0, 0, 0], [0, 20, 0], [0, 0, 0]],
            "chr1:200 (the deletion) and chrX:10 (another allele) are zeroed"
        );
        // Again: the same bytes, one mark.
        assert_eq!(
            exact_sketch(&d.join("in.vcf"), &d.join("sites.vcf"), &k, "og-p-").unwrap(),
            0
        );
        assert_eq!(read(&fs::read(&k).unwrap()).unwrap().name, "og-p-exact-S");
        // Another plan's sketch, or another layout, is refused.
        assert!(exact_sketch(&d.join("in.vcf"), &d.join("sites.vcf"), &k, "og-q-").is_err());
        fs::write(&k, sketch_bytes("og-p-S", [4, 0, 0], &counts)).unwrap();
        assert!(exact_sketch(&d.join("in.vcf"), &d.join("sites.vcf"), &k, "og-p-").is_err());
        let _ = fs::remove_dir_all(&d);
    }
}
