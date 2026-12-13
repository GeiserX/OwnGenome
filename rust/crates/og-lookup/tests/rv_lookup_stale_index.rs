//! An index og did not build for the VCF is never read, whatever its age:
//! an index of an earlier file that lacks a contig would answer "no call"
//! for a variant the file holds. The lookup reads the whole file instead
//! and says so. The index og builds (`og vcf index --own`) is read, until
//! the file changes.

use std::fs::{self, File};
use std::io::Write;
use std::num::NonZero;
use std::path::{Path, PathBuf};
use std::time::{Duration, SystemTime};

fn input(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../tests/parity/inputs/lookup")
        .join(name)
        .to_string_lossy()
        .into_owned()
}

/// Runs `og lookup query chrM:73` over `gvcf`: stdout, stderr.
fn chrm_73(gvcf: &str) -> (String, String) {
    let args: Vec<String> = [
        "query",
        "--sites",
        &input("sites.tsv.gz"),
        "--genes",
        &input("gencode.v50.basic.genes.gtf"),
        "--table",
        &input("traits.tsv"),
        "--gvcf",
        gvcf,
        "--",
        "chrM:73",
    ]
    .map(String::from)
    .to_vec();
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let rc = og_lookup::cli(&args, &mut out, &mut err);
    let (out, err) = (
        String::from_utf8(out).unwrap(),
        String::from_utf8(err).unwrap(),
    );
    assert_eq!(rc, 0, "{out}{err}");
    (out, err)
}

/// Writes `text` to `path` as BGZF.
fn bgzip(path: &Path, text: &str) {
    let mut w =
        og_io::bgzf::Writer::new(File::create(path).unwrap(), NonZero::<usize>::MIN).unwrap();
    w.write_all(text.as_bytes()).unwrap();
    w.finish().unwrap();
}

/// Builds the `.tbi` of the BGZF VCF `vcf`.
fn index(vcf: &Path, tbi: &Path) {
    let built = og_io::tabix_write::build(File::open(vcf).unwrap()).unwrap();
    built.write_tbi(tbi, true).unwrap();
}

/// Sets the modification time of `path` a minute after (or before) that of `of`.
fn touch(path: &Path, of: &Path, later: bool) {
    let base = fs::metadata(of).unwrap().modified().unwrap();
    let minute = Duration::from_secs(60);
    let t: SystemTime = if later { base + minute } else { base - minute };
    File::options()
        .write(true)
        .open(path)
        .unwrap()
        .set_modified(t)
        .unwrap();
}

#[test]
fn an_index_og_did_not_build_is_never_trusted() {
    let dir: PathBuf = Path::new(env!("CARGO_TARGET_TMPDIR")).join("rv_lookup_stale_index");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let (gz, tbi) = (dir.join("g.vcf.gz"), dir.join("g.vcf.gz.tbi"));
    let gz_s = gz.to_string_lossy().into_owned();
    let full = fs::read_to_string(input("g.vcf")).unwrap();
    assert!(full.contains("\nchrM\t73\t"), "the fixture calls chrM:73");

    // The answer from the whole plain file.
    let (want, _) = chrm_73(&input("g.vcf"));
    assert!(want.contains("genotype: G/G"), "{want}");

    // The index of an earlier VCF without chrM, then the VCF rewritten with it.
    let old: String = full
        .split_inclusive('\n')
        .filter(|l| !l.starts_with("chrM\t"))
        .collect();
    bgzip(&gz, &old);
    index(&gz, &tbi);
    bgzip(&gz, &full);
    let note = format!(
        "NOTE: the index beside {gz_s} was not built by og for this file, so it is not used; reading the whole file."
    );
    for (age, later) in [
        ("older", Some(false)),
        ("equal", None),
        ("newer", Some(true)),
    ] {
        match later {
            Some(later) => touch(&tbi, &gz, later),
            None => {
                let t = fs::metadata(&gz).unwrap().modified().unwrap();
                File::options()
                    .write(true)
                    .open(&tbi)
                    .unwrap()
                    .set_modified(t)
                    .unwrap();
            }
        }
        let (out, err) = chrm_73(&gz_s);
        assert_eq!(out, want, "index {age}: the stale index hid the chrM call");
        assert!(err.contains(&note), "index {age}: {err}");
    }

    // The index og builds for the file is read, with no note.
    og_io::owned_index::own(&gz).unwrap();
    let (out, err) = chrm_73(&gz_s);
    assert_eq!(out, want);
    assert!(err.is_empty(), "{err}");

    // The file rewritten: its marker no longer matches, so it is streamed.
    std::thread::sleep(Duration::from_millis(30));
    bgzip(&gz, &old);
    bgzip(&gz, &full);
    let (out, err) = chrm_73(&gz_s);
    assert_eq!(out, want);
    assert!(err.contains(&note), "{err}");

    fs::remove_dir_all(&dir).unwrap();
}
