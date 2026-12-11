//! [`evidence::index_of`] against htslib itself.
//!
//! The fingerprint must cover the index `somalier extract` opens, and
//! somalier opens it through htslib. og-identity does not link htslib (an
//! og built without BAM support has none, and the workspace forbids
//! `unsafe`, which a direct call to `hts_idx_check_local` needs), so
//! `index_of` repeats htslib's lookup. This test keeps the two equal: it
//! puts index files at every name htslib tries, opens the input with
//! htslib's own index loaders (`sam_index_load` for BAM and CRAM,
//! `tbx_index_load` for a VCF), and asks which file htslib took.
//!
//! One file among the names present holds a valid index; the others are
//! empty files or folders, which htslib cannot load. htslib opens the
//! input only when the file it picked is the valid one, so the open
//! succeeds exactly when `index_of` names that file. Every subset of names,
//! with every choice of the valid one, is tried, and no index at all: then
//! `index_of` must name nothing. A valid index is of the type its name
//! says: a CSI at a `.csi` name, a BAI, CRAI or TBI at the others (htslib
//! writes no CSI for a CRAM, so a CRAM's `.csi` names hold its CRAI).
//!
//! The format comes from the bytes, so a CRAM named `.bam` takes a CRAM's
//! index. The cases open no reference: htslib loads an index and a CRAM's
//! header without reading sequence. Which index somalier's own htslib
//! (a newer one, loaded by the Bioconda build) opens, with the reference
//! it reads, is checked by `tests/test_identity_somalier_index.sh`.

use std::fs;
use std::path::{Path, PathBuf};

use og_identity::evidence::index_of;
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::record::{Cigar, CigarString};
use rust_htslib::{bam, bcf, tbx};

struct Dir(PathBuf);

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn dir(tag: &str) -> Dir {
    let d = std::env::temp_dir().join(format!("og-identity-htslib-{tag}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    Dir(d)
}

/// A one-contig reference with its `.fai`.
fn reference(d: &Path) -> PathBuf {
    let fa = d.join("ref.fa");
    let seq: String = "ACGT".repeat(250);
    fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    fs::write(d.join("ref.fa.fai"), "chr1\t1000\t6\t1000\t1001\n").unwrap();
    fa
}

/// The index of each type htslib builds for one input: its own (BAI,
/// CRAI or TBI), and a CSI.
struct Built {
    own: Vec<u8>,
    csi: Vec<u8>,
}

impl Built {
    /// The index of the type the name `name` says.
    fn at(&self, name: &str) -> &[u8] {
        if name.ends_with(".csi") {
            &self.csi
        } else {
            &self.own
        }
    }
}

/// A one-read alignment file in `format`, and the indexes htslib builds
/// for it.
fn alignment(d: &Path, format: bam::Format, name: &str) -> (PathBuf, Built) {
    let mut header = bam::Header::new();
    let mut hd = HeaderRecord::new(b"HD");
    hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
    header.push_record(&hd);
    let mut sq = HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1").push_tag(b"LN", 1000);
    header.push_record(&sq);
    let path = d.join(name);
    {
        let mut w = bam::Writer::from_path(&path, &header, format).unwrap();
        if matches!(format, bam::Format::Cram) {
            w.set_reference(reference(d)).unwrap();
        }
        let mut rec = bam::Record::new();
        rec.set(
            b"r1",
            Some(&CigarString(vec![Cigar::Match(4)])),
            b"ACGT",
            &[30, 30, 30, 30],
        );
        rec.set_tid(0);
        rec.set_pos(0);
        rec.set_mapq(60);
        w.write(&rec).unwrap();
    }
    let idx = d.join(format!("{name}.built"));
    bam::index::build(&path, Some(&idx), bam::index::Type::Bai, 1).unwrap();
    let own = fs::read(&idx).unwrap();
    let csi = if matches!(format, bam::Format::Cram) {
        own.clone()
    } else {
        let idx = d.join(format!("{name}.built.csi"));
        bam::index::build(&path, Some(&idx), bam::index::Type::Csi(14), 1).unwrap();
        fs::read(&idx).unwrap()
    };
    if !matches!(format, bam::Format::Cram) {
        assert_eq!(magic(&own), *b"BAI\x01");
        assert_eq!(magic(&csi), *b"CSI\x01");
    }
    (path, Built { own, csi })
}

/// A bgzipped one-record VCF with no sample column, and its TBI and CSI.
fn vcf(d: &Path, name: &str) -> (PathBuf, Built) {
    let mut h = bcf::Header::new();
    h.push_record(b"##contig=<ID=chr1,length=1000>");
    let path = d.join(name);
    {
        let mut w = bcf::Writer::from_path(&path, &h, false, bcf::Format::Vcf).unwrap();
        let mut r = w.empty_record();
        r.set_rid(Some(0));
        r.set_pos(10);
        r.set_alleles(&[b"A", b"G"]).unwrap();
        w.write(&r).unwrap();
    }
    let idx = d.join(format!("{name}.built"));
    bcf::index::build(&path, Some(&idx), 1, bcf::index::Type::Tbx).unwrap();
    let own = fs::read(&idx).unwrap();
    let idx = d.join(format!("{name}.built.csi"));
    bcf::index::build(&path, Some(&idx), 1, bcf::index::Type::Csi(14)).unwrap();
    let csi = fs::read(&idx).unwrap();
    assert_eq!(magic(&own), *b"TBI\x01");
    assert_eq!(magic(&csi), *b"CSI\x01");
    (path, Built { own, csi })
}

/// The first four bytes of an index, after BGZF when it is compressed.
fn magic(b: &[u8]) -> [u8; 4] {
    let mut out = [0u8; 4];
    if b.starts_with(&[0x1f, 0x8b]) {
        std::io::Read::read_exact(&mut flate2::read::MultiGzDecoder::new(b), &mut out).unwrap();
    } else {
        out.copy_from_slice(&b[..4]);
    }
    out
}

/// One input type: how to make it and how htslib opens it with its index.
struct Kind {
    tag: &'static str,
    /// The input's name in its case folder: `sub/name` when a folder.
    name: &'static str,
    make: fn(&Path, &str) -> (PathBuf, Built),
    open: fn(&Path) -> bool,
    /// Every name htslib may try, beside the case folder.
    tries: &'static [&'static str],
    /// A name htslib never tries for this type.
    foreign: &'static str,
}

fn open_alignment(p: &Path) -> bool {
    bam::IndexedReader::from_path(p).is_ok()
}

fn open_tabix(p: &Path) -> bool {
    tbx::Reader::from_path(p).is_ok()
}

fn kinds() -> Vec<Kind> {
    vec![
        Kind {
            tag: "vcf",
            name: "s.vcf.gz",
            make: vcf,
            open: open_tabix,
            tries: &["s.vcf.gz.csi", "s.vcf.csi", "s.vcf.gz.tbi", "s.vcf.tbi"],
            foreign: "s.vcf.gz.bai",
        },
        Kind {
            tag: "gvcf",
            name: "s.g.vcf.gz",
            make: vcf,
            open: open_tabix,
            tries: &[
                "s.g.vcf.gz.csi",
                "s.g.vcf.csi",
                "s.g.vcf.gz.tbi",
                "s.g.vcf.tbi",
            ],
            foreign: "s.g.vcf.gz.crai",
        },
        Kind {
            // No extension, in a folder with one: htslib's bare stem is
            // the folder's.
            tag: "bare",
            name: "d.v2/s",
            make: vcf,
            open: open_tabix,
            tries: &["d.v2/s.csi", "d.csi", "d.v2/s.tbi", "d.tbi"],
            foreign: "d.v2/s.bai",
        },
        Kind {
            tag: "bam",
            name: "s.bam",
            make: |d, n| alignment(d, bam::Format::Bam, n),
            open: open_alignment,
            tries: &["s.bam.csi", "s.csi", "s.bam.bai", "s.bai"],
            foreign: "s.bam.tbi",
        },
        Kind {
            tag: "cram",
            name: "s.cram",
            make: |d, n| alignment(d, bam::Format::Cram, n),
            open: open_alignment,
            tries: &["s.cram.csi", "s.csi", "s.cram.crai", "s.crai"],
            foreign: "s.cram.bai",
        },
        Kind {
            // A CRAM named as a BAM: htslib reads the format, not the name.
            tag: "cram-named-bam",
            name: "s.bam",
            make: |d, n| alignment(d, bam::Format::Cram, n),
            open: open_alignment,
            tries: &["s.bam.csi", "s.csi", "s.bam.crai", "s.crai"],
            foreign: "s.bam.bai",
        },
    ]
}

/// Lays out one case in a fresh folder: the input, the valid index at
/// `valid` (if any), and an empty file or a folder at each other name of
/// `present` (which one varies with the case, so either may be the name
/// htslib tries first). Returns the input's path and the folder.
fn case(
    root: &Path,
    k: &Kind,
    n: usize,
    data: &Path,
    index: &Built,
    present: &[&str],
    valid: Option<&str>,
) -> (PathBuf, PathBuf) {
    let at = root.join(format!("{}-{n}", k.tag));
    let input = at.join(k.name);
    fs::create_dir_all(input.parent().unwrap()).unwrap();
    fs::copy(data, &input).unwrap();
    for (i, name) in present.iter().enumerate() {
        let p = at.join(name);
        if Some(*name) == valid {
            fs::write(&p, index.at(name)).unwrap();
        } else if (n + i).is_multiple_of(2) {
            fs::write(&p, b"").unwrap();
        } else {
            fs::create_dir_all(&p).unwrap();
        }
    }
    (input, at)
}

#[test]
fn index_of_names_the_index_htslib_opens() {
    let d = dir("lookup");
    let root = &d.0;
    let mut misses = Vec::new();
    let mut cases = 0;
    // Every kind runs: a kind dropped from the list fails here, not by
    // passing with fewer cases.
    let tags: Vec<&str> = kinds().iter().map(|k| k.tag).collect();
    assert_eq!(
        tags,
        ["vcf", "gvcf", "bare", "bam", "cram", "cram-named-bam"],
        "the kinds changed"
    );
    for k in kinds() {
        let src = root.join(format!("src-{}", k.tag));
        fs::create_dir_all(&src).unwrap();
        let (data, index) = (k.make)(&src, "data");
        let mut n = 0;
        let mut check = |present: Vec<&str>, valid: Option<&str>| {
            n += 1;
            cases += 1;
            let (input, at) = case(root, &k, n, &data, &index, &present, valid);
            let htslib = (k.open)(&input);
            let ours = index_of(&input).map(|(_, p)| p);
            let want_ours = valid.map(|v| at.join(v));
            // No name htslib tries is present: there is no index, and
            // index_of names none (not a made-up path).
            let none_tried = !present.iter().any(|p| k.tries.contains(p));
            // htslib opened the input: it took the valid file, and index_of
            // must name it. htslib failed: index_of must not name the valid
            // file (it names the empty one htslib took), and names none
            // when no tried name is present.
            let agree = if none_tried {
                !htslib && ours.is_none()
            } else if htslib {
                ours == want_ours
            } else {
                ours.is_some() && ours != want_ours
            };
            if !agree {
                misses.push(format!(
                    "{} {present:?} valid {valid:?}: htslib opened it: {htslib}; index_of: {ours:?}",
                    k.tag
                ));
            }
        };
        // No index; and a valid index under a name htslib never tries.
        check(vec![], None);
        check(vec![k.foreign], Some(k.foreign));
        for mask in 1u32..(1 << k.tries.len()) {
            let present: Vec<&str> = (0..k.tries.len())
                .filter(|i| mask & (1 << i) != 0)
                .map(|i| k.tries[i])
                .collect();
            for v in present.clone() {
                check(present.clone(), Some(v));
            }
        }
        // htslib's own picks, spelled out: each name alone is found.
        for name in k.tries {
            n += 1;
            cases += 1;
            let (input, at) = case(root, &k, n, &data, &index, &[name], Some(name));
            if !(k.open)(&input) {
                misses.push(format!("{}: htslib does not find {name} alone", k.tag));
            }
            if index_of(&input).map(|(_, p)| p) != Some(at.join(name)) {
                misses.push(format!("{}: index_of does not find {name} alone", k.tag));
            }
        }
    }
    eprintln!("htslib index lookup: {cases} cases");
    // Per kind: no index, a foreign name, every non-empty subset of the 4
    // names with each member valid (32), and each name alone (4).
    assert_eq!(cases, 6 * (2 + 32 + 4), "the cases changed");
    assert!(
        misses.is_empty(),
        "index_of and htslib disagree:\n{}",
        misses.join("\n")
    );
}
