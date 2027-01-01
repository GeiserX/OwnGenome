//! Content-based reuse and conservative adoption of legacy work
//! (docs/design/cache-keys.md, "Copies, moves and legacy results").

use og_cache::digest::cache_dir_with;
use og_cache::{Action, Hit, Kind, Memo, Refused, Sealed, digest, identify, receipt_path};
use std::ffi::OsString;
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::time::{Duration, SystemTime};

/// A seal right after its hit, as a step with nothing to run between them.
trait SealNow {
    fn seal_now(&self, adopted: bool) -> Result<Sealed, Refused>;
}

impl SealNow for Action {
    fn seal_now(&self, adopted: bool) -> Result<Sealed, Refused> {
        if adopted {
            return self.seal(&self.clone().stage(None).token()?, true);
        }
        // The fixtures write the expected tool bytes to the published
        // paths. Simulate the tool writing those bytes into a fresh stage.
        let run = self.clone().stage(Some(".owngenome-stage-test"));
        let token = run.token()?;
        for (path, staged) in run.staged_outputs() {
            if path.exists() {
                fs::copy(path, staged).unwrap();
            }
        }
        run.seal(&token, false)
    }
}

/// The recipe of step 36 at `n`: no image, no og.
fn r36(n: u64) -> String {
    og_cache::receipt::recipe_hash(n, &[], None)
}

/// A test's own folder, removed when the test ends.
struct Dir(PathBuf);

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl std::ops::Deref for Dir {
    type Target = Path;
    fn deref(&self) -> &Path {
        &self.0
    }
}

impl AsRef<Path> for Dir {
    fn as_ref(&self) -> &Path {
        &self.0
    }
}

fn scratch(name: &str) -> Dir {
    let d = std::env::temp_dir().join(format!("og-cache-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    Dir(d)
}

/// root reads and writes through a mode that refuses others.
fn is_root() -> bool {
    std::process::Command::new("id")
        .arg("-u")
        .output()
        .is_ok_and(|o| o.stdout.trim_ascii() == b"0")
}

fn chmod(p: &Path, mode: u32) {
    use std::os::unix::fs::PermissionsExt;
    fs::set_permissions(p, fs::Permissions::from_mode(mode)).unwrap();
}

/// A file's times move with the kernel's clock tick (up to 10 ms on Linux), so
/// a file is written again only after one has passed.
fn write(p: &Path, body: &[u8]) {
    if p.exists() {
        std::thread::sleep(Duration::from_millis(20));
    }
    fs::write(p, body).unwrap();
}

/// Sets `p`'s modification time, as `touch -d` or a copy that keeps times would.
fn set_mtime(p: &Path, t: SystemTime) {
    File::options()
        .write(true)
        .open(p)
        .unwrap()
        .set_modified(t)
        .unwrap();
}

fn mtime(p: &Path) -> SystemTime {
    fs::metadata(p).unwrap().modified().unwrap()
}

/// Step 29 in small: an alignment, an optional panel, one output.
fn step29(dir: &Path, memo: Option<Memo>) -> Action {
    Action::new("29", "1")
        .memo(memo)
        .image("broadinstitute/gatk:4.6@sha256:00")
        .param("intervals", "chip")
        .input(
            Kind::Input,
            "alignment",
            None,
            Some(&dir.join("S1.bam")),
            false,
        )
        .input(
            Kind::Resource,
            "pon",
            None,
            Some(&dir.join("pon.vcf.gz")),
            true,
        )
        .output("vcf", &dir.join("S1_somatic.vcf.gz"))
}

fn made(dir: &Path) {
    write(&dir.join("S1.bam"), b"reads of S1");
    write(&dir.join("S1_somatic.vcf.gz"), b"calls");
}

#[test]
fn a_sealed_output_hits_until_an_input_changes() {
    let d = scratch("seal");
    made(&d);
    let a = step29(&d, None);
    assert!(matches!(a.hit(), Ok(Hit::Miss(_))), "no receipt yet");
    assert_eq!(a.seal_now(false), Ok(Sealed::Sealed));
    assert_eq!(a.hit(), Ok(Hit::Hit));
    // A new panel where there was none misses.
    write(&d.join("pon.vcf.gz"), b"panel");
    assert!(matches!(step29(&d, None).hit(), Ok(Hit::Miss(_))));
    // So do another setting and another recipe number.
    let a = step29(&d, None);
    a.seal_now(false).unwrap();
    assert!(matches!(
        a.clone().param("intervals", "genome").hit(),
        Ok(Hit::Miss(_))
    ));
    let raised = Action::new("29", "2")
        .image("broadinstitute/gatk:4.6@sha256:00")
        .param("intervals", "chip")
        .input(
            Kind::Input,
            "alignment",
            None,
            Some(&d.join("S1.bam")),
            false,
        )
        .input(
            Kind::Resource,
            "pon",
            None,
            Some(&d.join("pon.vcf.gz")),
            true,
        )
        .output("vcf", &d.join("S1_somatic.vcf.gz"));
    assert!(matches!(raised.hit(), Ok(Hit::Miss(_))));
}

#[test]
fn an_absent_optional_input_differs_from_an_empty_one() {
    let d = scratch("absent");
    made(&d);
    step29(&d, None).seal_now(false).unwrap();
    write(&d.join("pon.vcf.gz"), b"");
    assert!(matches!(step29(&d, None).hit(), Ok(Hit::Miss(_))));
}

#[test]
fn a_same_size_same_mtime_edit_misses_even_with_a_settled_memo() {
    let d = scratch("same-size");
    let memo = Memo::at(d.join("memo"));
    made(&d);
    let bam = d.join("S1.bam");
    let old = SystemTime::now() - Duration::from_secs(3600);
    set_mtime(&bam, old);
    // ctime is now: wait until it has settled, so the memo keeps an entry.
    std::thread::sleep(Duration::from_millis(2200));
    let before = digest(&bam, Some(&memo)).unwrap();
    // A disk with no real ctime (overlayfs, NFS) keeps no memo at all.
    let kept = fs::read_dir(d.join("memo")).map_or(0, Iterator::count);
    let want = usize::from(og_cache::digest::ctime_reliable(&bam));
    assert_eq!(kept, want, "settled: memoised where the disk allows it");
    let a = step29(&d, Some(memo.clone()));
    a.seal_now(false).unwrap();
    assert_eq!(a.hit(), Ok(Hit::Hit));
    // Same size, same mtime, other bytes.
    write(&bam, b"reads of S2");
    set_mtime(&bam, old);
    assert_eq!(fs::metadata(&bam).unwrap().len(), before.size);
    assert_ne!(digest(&bam, Some(&memo)).unwrap(), before);
    assert!(matches!(step29(&d, Some(memo)).hit(), Ok(Hit::Miss(_))));
}

#[test]
fn a_middle_byte_edit_of_a_large_file_misses() {
    let d = scratch("middle");
    let big = d.join("big.bam");
    let mut body = vec![7u8; 6 << 20];
    write(&big, &body);
    let t = mtime(&big);
    let before = digest(&big, None).unwrap();
    body[3 << 20] = 8;
    write(&big, &body);
    set_mtime(&big, t);
    assert_ne!(digest(&big, None).unwrap().sha256, before.sha256);
}

#[test]
fn a_file_changed_within_the_settle_time_is_not_memoised() {
    let d = scratch("fresh");
    let memo = Memo::at(d.join("memo"));
    let f = d.join("new.vcf");
    write(&f, b"just written");
    digest(&f, Some(&memo)).unwrap();
    assert!(!d.join("memo").exists() || fs::read_dir(d.join("memo")).unwrap().count() == 0);
}

#[test]
fn a_copied_receipt_does_not_match_another_output() {
    let d = scratch("copied");
    made(&d);
    step29(&d, None).seal_now(false).unwrap();
    let e = d.join("other");
    fs::create_dir_all(&e).unwrap();
    write(&e.join("S1.bam"), b"reads of S2");
    write(&e.join("S1_somatic.vcf.gz"), b"calls of S2");
    fs::copy(
        receipt_path(&d.join("S1_somatic.vcf.gz")),
        receipt_path(&e.join("S1_somatic.vcf.gz")),
    )
    .unwrap();
    assert!(matches!(step29(&e, None).hit(), Ok(Hit::Miss(_))));
    // Even with the same input bytes, other output bytes do not match.
    write(&e.join("S1.bam"), b"reads of S1");
    assert!(matches!(step29(&e, None).hit(), Ok(Hit::Miss(_))));
}

#[test]
fn a_byte_identical_copy_a_moved_folder_and_links_all_hit() {
    let d = scratch("move");
    let g = d.join("genome");
    fs::create_dir_all(&g).unwrap();
    made(&g);
    write(&g.join("pon.vcf.gz"), b"panel");
    let memo = Memo::at(d.join("memo"));
    step29(&g, Some(memo.clone())).seal_now(false).unwrap();
    // A byte-identical copy (a new inode and time) of the input and the panel.
    for f in ["S1.bam", "pon.vcf.gz"] {
        let p = g.join(f);
        let body = fs::read(&p).unwrap();
        fs::remove_file(&p).unwrap();
        write(&p, &body);
    }
    assert_eq!(step29(&g, Some(memo.clone())).hit(), Ok(Hit::Hit));
    // The whole folder moved: receipts and the memo hold no path.
    let moved = d.join("elsewhere");
    fs::rename(&g, &moved).unwrap();
    assert_eq!(step29(&moved, Some(memo.clone())).hit(), Ok(Hit::Hit));
    // The input reached through a symlink.
    let l = d.join("linked");
    fs::create_dir_all(&l).unwrap();
    std::os::unix::fs::symlink(moved.join("S1.bam"), l.join("S1.bam")).unwrap();
    let via_link = Action::new("29", "1")
        .image("broadinstitute/gatk:4.6@sha256:00")
        .param("intervals", "chip")
        .input(
            Kind::Input,
            "alignment",
            None,
            Some(&l.join("S1.bam")),
            false,
        )
        .input(
            Kind::Resource,
            "pon",
            None,
            Some(&moved.join("pon.vcf.gz")),
            true,
        )
        .output("vcf", &moved.join("S1_somatic.vcf.gz"));
    assert_eq!(via_link.hit(), Ok(Hit::Hit));
}

#[test]
fn a_hit_writes_nothing_into_the_genome_folder() {
    let d = scratch("readonly");
    made(&d);
    step29(&d, None).seal_now(false).unwrap();
    let list = |p: &Path| {
        let mut v: Vec<(OsString, SystemTime)> = fs::read_dir(p)
            .unwrap()
            .map(|e| {
                let e = e.unwrap();
                (e.file_name(), e.metadata().unwrap().modified().unwrap())
            })
            .collect();
        v.sort();
        v
    };
    let before = list(&d);
    let elsewhere = scratch("readonly-memo");
    let memo = Memo::at(&*elsewhere);
    assert_eq!(step29(&d, Some(memo)).hit(), Ok(Hit::Hit));
    assert_eq!(list(&d), before);
}

#[test]
fn the_cache_folder_falls_back_when_the_genome_folder_cannot_take_it() {
    let d = scratch("fallback");
    let g = d.join("genome");
    fs::create_dir_all(&g).unwrap();
    let home = d.join("home");
    let env = |g: PathBuf, home: PathBuf| {
        move |k: &str| match k {
            "GENOME_DIR" => Some(g.clone().into_os_string()),
            "HOME" => Some(home.clone().into_os_string()),
            _ => None,
        }
    };
    assert_eq!(
        cache_dir_with(env(g.clone(), home.clone())),
        Some(g.join(".owngenome-cache"))
    );
    // A genome folder where the cache folder cannot be made (here a file is
    // in its way; a read-only mount refuses it the same way).
    let ro = d.join("ro");
    fs::create_dir_all(&ro).unwrap();
    write(&ro.join(".owngenome-cache"), b"");
    let got = cache_dir_with(env(ro, home.clone())).unwrap();
    assert!(got.starts_with(&home), "{got:?}");
}

/// Step 36 seals outside calls made from an alignment; step 07 reads them
/// with the alignment it has now.
fn step36(dir: &Path, bam: &str) -> Action {
    Action::new("36", "1")
        .input(Kind::Input, "alignment", None, Some(&dir.join(bam)), false)
        .output("outside_calls", &dir.join("S1_outside_calls.tsv"))
}

fn step07(dir: &Path, bam: &str) -> Action {
    Action::new("07", "1")
        .input(Kind::Input, "alignment", None, Some(&dir.join(bam)), false)
        .input(
            Kind::Require,
            "outside_calls",
            None,
            Some(&dir.join("S1_outside_calls.tsv")),
            false,
        )
        .hint("outside_calls", "scripts/36-pgx-consensus.sh S1")
        .producer("outside_calls", "36", "outside_calls", 1, &r36(1))
        .output("report", &dir.join("S1_pharmcat.json"))
}

#[test]
fn a_prerequisite_from_another_alignment_is_refused() {
    let d = scratch("prereq");
    write(&d.join("a.bam"), b"bam A");
    write(&d.join("b.bam"), b"bam B");
    write(&d.join("S1_outside_calls.tsv"), b"CYP2D6\t*1/*4\n");
    step36(&d, "a.bam").seal_now(false).unwrap();
    write(&d.join("S1_pharmcat.json"), b"{}");
    assert!(step07(&d, "a.bam").seal_now(false).is_ok());
    let Err(Refused(msg)) = step07(&d, "b.bam").hit() else {
        panic!("outside calls from BAM A must refuse with BAM B");
    };
    assert!(
        msg.contains("S1_outside_calls.tsv") && msg.contains("b.bam"),
        "{msg}"
    );
    assert!(msg.contains("scripts/36-pgx-consensus.sh S1"), "{msg}");
    assert!(
        !msg.contains("sha256"),
        "messages name files, never digests: {msg}"
    );
}

#[test]
fn a_required_input_with_no_receipt_or_edited_after_it_is_refused() {
    let d = scratch("require");
    write(&d.join("a.bam"), b"bam A");
    write(&d.join("S1_outside_calls.tsv"), b"x");
    let Err(Refused(msg)) = step07(&d, "a.bam").hit() else {
        panic!("no receipt")
    };
    assert!(msg.contains("has no record"), "{msg}");
    step36(&d, "a.bam").seal_now(false).unwrap();
    write(&d.join("S1_outside_calls.tsv"), b"y");
    let Err(Refused(msg)) = step07(&d, "a.bam").hit() else {
        panic!("edited")
    };
    assert!(msg.contains("changed after"), "{msg}");
}

#[test]
fn a_producer_run_again_on_the_same_inputs_makes_its_consumer_run_again_never_refuse() {
    let d = scratch("rerun");
    write(&d.join("a.bam"), b"bam A");
    write(
        &d.join("S1_outside_calls.tsv"),
        b"##date=Monday\nCYP2D6\t*1/*4\n",
    );
    step36(&d, "a.bam").seal_now(false).unwrap();
    write(&d.join("S1_pharmcat.json"), b"{}");
    step07(&d, "a.bam").seal_now(false).unwrap();
    // The tool stamps another date: other bytes, the same inputs. The
    // consumer runs again on the bytes it reads now, and is not refused.
    write(
        &d.join("S1_outside_calls.tsv"),
        b"##date=Tuesday\nCYP2D6\t*1/*4\n",
    );
    step36(&d, "a.bam").seal_now(false).unwrap();
    assert!(matches!(step07(&d, "a.bam").hit(), Ok(Hit::Miss(_))));
    step07(&d, "a.bam").seal_now(false).unwrap();
    assert_eq!(step07(&d, "a.bam").hit(), Ok(Hit::Hit));
}

#[test]
fn a_consumer_misses_when_its_input_is_sealed_again_with_other_bytes_under_the_same_key() {
    let d = scratch("reseal");
    write(&d.join("a.bam"), b"bam A");
    write(&d.join("S1_outside_calls.tsv"), b"CYP2D6\t*1/*4\n");
    step36(&d, "a.bam").seal_now(false).unwrap();
    write(&d.join("S1_pharmcat.json"), b"report from *1/*4");
    step07(&d, "a.bam").seal_now(false).unwrap();
    assert_eq!(step07(&d, "a.bam").hit(), Ok(Hit::Hit));
    // The same producer and inputs seal other bytes (allele B): the
    // producer's key is the same, the bytes step 07 read are not.
    write(&d.join("S1_outside_calls.tsv"), b"CYP2D6\t*1/*1\n");
    step36(&d, "a.bam").seal_now(false).unwrap();
    assert!(
        matches!(step07(&d, "a.bam").hit(), Ok(Hit::Miss(_))),
        "a report made from allele A must not stand for allele B"
    );
    // Control: sealed again with the very bytes step 07 was made from.
    write(&d.join("S1_outside_calls.tsv"), b"CYP2D6\t*1/*4\n");
    step36(&d, "a.bam").seal_now(false).unwrap();
    assert_eq!(step07(&d, "a.bam").hit(), Ok(Hit::Hit));
}

#[test]
fn two_partners_may_differ_but_one_persons_inputs_may_not() {
    let d = scratch("couple");
    for (p, bam) in [("p1", "bam of P1"), ("p2", "bam of P2")] {
        let pd = d.join(p);
        fs::create_dir_all(&pd).unwrap();
        write(&pd.join("a.bam"), bam.as_bytes());
        write(&pd.join("S1_outside_calls.tsv"), bam.as_bytes());
        step36(&pd, "a.bam").seal_now(false).unwrap();
    }
    write(&d.join("couple.tsv"), b"risk");
    let couple = |second: &str| {
        Action::new("39", "1")
            .input(
                Kind::Require,
                "hits",
                Some("p1"),
                Some(&d.join("p1/S1_outside_calls.tsv")),
                false,
            )
            .input(
                Kind::Input,
                "alignment",
                Some("p1"),
                Some(&d.join("p1/a.bam")),
                false,
            )
            .input(
                Kind::Require,
                "hits",
                Some("p2"),
                Some(&d.join("p2/S1_outside_calls.tsv")),
                false,
            )
            .input(
                Kind::Input,
                "alignment",
                Some("p2"),
                Some(&d.join(second)),
                false,
            )
            .producer("hits", "36", "outside_calls", 1, &r36(1))
            .output("risk", &d.join("couple.tsv"))
    };
    assert_eq!(couple("p2/a.bam").seal_now(false), Ok(Sealed::Sealed));
    assert!(couple("p1/a.bam").hit().is_err(), "P2's hits with P1's BAM");
    // A resource is shared: two partners on two references are refused.
    write(&d.join("ref1.fa"), b">chr1\nA\n");
    write(&d.join("ref2.fa"), b">chr1\nC\n");
    let refs = Action::new("39", "1")
        .input(
            Kind::Resource,
            "reference",
            Some("p1"),
            Some(&d.join("ref1.fa")),
            false,
        )
        .input(
            Kind::Resource,
            "reference",
            Some("p2"),
            Some(&d.join("ref2.fa")),
            false,
        )
        .output("risk", &d.join("couple.tsv"));
    assert!(refs.hit().is_err());
}

#[test]
fn an_old_output_is_adopted_once_and_then_keyed_like_any_other() {
    let d = scratch("adopt");
    made(&d);
    let a = step29(&d, None).genome_dir(Some(&d));
    assert_eq!(a.seal_now(true), Ok(Sealed::Sealed));
    let r = og_cache::Receipt::read(&d.join("S1_somatic.vcf.gz"))
        .unwrap()
        .unwrap();
    assert!(r.adopted);
    assert_eq!(
        step29(&d, None).hit(),
        Ok(Hit::Hit),
        "nothing reruns after adoption"
    );
    // A real change after adoption misses, and is never adopted again.
    write(&d.join("S1.bam"), b"reads of S1, realigned");
    assert!(matches!(step29(&d, None).hit(), Ok(Hit::Miss(_))));
    assert!(matches!(
        step29(&d, None).seal_now(true),
        Ok(Sealed::NotAdopted(_))
    ));
    // An output that is missing is not adopted.
    let e = scratch("adopt-missing");
    write(&e.join("S1.bam"), b"x");
    assert!(matches!(
        step29(&e, None).seal_now(true),
        Ok(Sealed::NotAdopted(_))
    ));
}

#[test]
fn an_id_is_the_digest_of_the_bytes_for_a_source_and_a_sealed_output_alike() {
    let d = scratch("id");
    made(&d);
    let (id, r) = identify(&d.join("S1.bam"), None).unwrap();
    assert!(id.starts_with("sha256:") && r.is_none());
    step29(&d, None).seal_now(false).unwrap();
    let out = d.join("S1_somatic.vcf.gz");
    let (id, r) = identify(&out, None).unwrap();
    assert_eq!(id, format!("sha256:{}", digest(&out, None).unwrap().sha256));
    assert!(
        r.is_some(),
        "the receipt that records these bytes comes too"
    );
}

/// Step 07 in a genome folder, with the alignment as the person's input.
fn step07_in(g: &Path, bam: &str) -> Action {
    Action::new("07", "1")
        .genome_dir(Some(g))
        .input(
            Kind::Input,
            "alignment",
            None,
            Some(&g.join("S1").join(bam)),
            false,
        )
        .input(
            Kind::Require,
            "outside_calls",
            None,
            Some(&g.join("S1/S1_outside_calls.tsv")),
            false,
        )
        .hint("outside_calls", "scripts/36-pgx-consensus.sh S1")
        .producer("outside_calls", "36", "outside_calls", 1, &r36(1))
        .output("report", &g.join("S1/S1_pharmcat.json"))
}

#[test]
fn a_prerequisite_from_before_receipts_passes_until_a_source_changes() {
    let g = scratch("snapshot");
    fs::create_dir_all(g.join("S1")).unwrap();
    write(&g.join("S1/a.bam"), b"bam A");
    write(
        &g.join("S1/S1_outside_calls.tsv"),
        b"made before the upgrade",
    );
    write(&g.join("S1/S1_pharmcat.json"), b"{}");
    // The first call takes the snapshot and vouches for what is there.
    assert!(matches!(step07_in(&g, "a.bam").hit(), Ok(Hit::Miss(_))));
    let snap = g.join("S1").join(og_cache::action::SNAPSHOT);
    assert!(snap.join("alignment").is_file());
    assert!(
        !snap.starts_with(g.join("S1/.owngenome-cache")),
        "the snapshot must outlive a cleared cache folder"
    );
    step07_in(&g, "a.bam").seal_now(false).unwrap();
    assert_eq!(step07_in(&g, "a.bam").hit(), Ok(Hit::Hit));
    // The alignment replaced after the upgrade, and the cache folder cleared
    // to free space: the old outside calls are still refused.
    let _ = fs::remove_dir_all(g.join("S1/.owngenome-cache"));
    write(&g.join("S1/a.bam"), b"bam B");
    let Err(Refused(msg)) = step07_in(&g, "a.bam").hit() else {
        panic!("outside calls from before the upgrade must not pass with a new BAM");
    };
    assert!(
        msg.contains("S1/S1_outside_calls.tsv") && msg.contains("36-pgx-consensus"),
        "{msg}"
    );
}

#[test]
fn a_prerequisite_from_before_receipts_is_refused_when_its_source_was_made_again_first() {
    let g = scratch("snapshot-remade");
    fs::create_dir_all(g.join("S1")).unwrap();
    write(&g.join("S1/reads.fq"), b"reads");
    write(&g.join("S1/a.bam"), b"bam of the upgrade");
    write(
        &g.join("S1/S1_outside_calls.tsv"),
        b"made before the upgrade",
    );
    first_call(&g);
    // Alignment ran again after the upgrade, so the BAM has a receipt.
    write(&g.join("S1/a.bam"), b"bam realigned after the upgrade");
    set_mtime(
        &g.join("S1/a.bam"),
        SystemTime::now() + Duration::from_secs(5),
    );
    Action::new("02", "1")
        .genome_dir(Some(&g))
        .input(
            Kind::Input,
            "reads",
            None,
            Some(&g.join("S1/reads.fq")),
            false,
        )
        .output("alignment", &g.join("S1/a.bam"))
        .seal_now(false)
        .unwrap();
    let Err(Refused(msg)) = step07_in(&g, "a.bam").hit() else {
        panic!("nothing shows which BAM the old outside calls came from");
    };
    assert!(
        msg.contains("a.bam") && msg.contains("another file"),
        "{msg}"
    );
}

#[test]
fn a_folder_digest_changes_with_any_file_in_it() {
    let d = scratch("folder");
    let v = d.join("vep");
    fs::create_dir_all(v.join("homo_sapiens/115")).unwrap();
    write(&v.join("homo_sapiens/115/info.txt"), b"a");
    write(&v.join("homo_sapiens/115/chr1.gz"), b"b");
    let a = digest(&v, None).unwrap();
    assert_eq!(
        digest(&v, None).unwrap(),
        a,
        "the same folder, the same digest"
    );
    write(&v.join("homo_sapiens/115/chr1.gz"), b"c");
    let b = digest(&v, None).unwrap();
    assert_ne!(a, b);
    write(&v.join("homo_sapiens/115/chr2.gz"), b"");
    assert_ne!(digest(&v, None).unwrap(), b, "a new empty file counts");
    // A copy elsewhere has the same digest.
    let w = d.join("copy");
    fs::create_dir_all(w.join("homo_sapiens/115")).unwrap();
    for f in ["info.txt", "chr1.gz", "chr2.gz"] {
        fs::copy(
            v.join("homo_sapiens/115").join(f),
            w.join("homo_sapiens/115").join(f),
        )
        .unwrap();
    }
    assert_eq!(digest(&w, None).unwrap(), digest(&v, None).unwrap());
    // A name with a tab and one with a backslash and a t list differently.
    let t = d.join("tab");
    let e = d.join("esc");
    fs::create_dir_all(&t).unwrap();
    fs::create_dir_all(&e).unwrap();
    write(&t.join("a\tb"), b"x");
    write(&e.join("a\\tb"), b"x");
    assert_ne!(digest(&t, None).unwrap(), digest(&e, None).unwrap());
}

#[test]
fn a_file_behind_a_linked_folder_counts_and_a_loop_is_an_error() {
    let d = scratch("dirlink");
    let data = d.join("data");
    fs::create_dir_all(&data).unwrap();
    write(&data.join("catalog.json"), b"[1]");
    let v = d.join("res");
    fs::create_dir_all(&v).unwrap();
    std::os::unix::fs::symlink(&data, v.join("cat")).unwrap();
    let a = digest(&v, None).unwrap();
    // The link is unchanged; the file behind it is not.
    write(&data.join("catalog.json"), b"[2]");
    assert_ne!(
        digest(&v, None).unwrap(),
        a,
        "a file behind a linked folder counts"
    );
    // The same files through a link or as a real folder: the same digest.
    let real = d.join("real");
    fs::create_dir_all(real.join("cat")).unwrap();
    write(&real.join("cat/catalog.json"), b"[2]");
    assert_eq!(digest(&real, None).unwrap(), digest(&v, None).unwrap());
    // A link back to a folder above it is a loop.
    std::os::unix::fs::symlink(&v, data.join("up")).unwrap();
    let err = digest(&v, None).unwrap_err();
    assert!(err.to_string().contains("leads back"), "{err}");
}

/// Step 36 at CACHE_RECIPE `n`.
fn step36_at(dir: &Path, n: &str) -> Action {
    Action::new("36", n)
        .input(
            Kind::Input,
            "alignment",
            None,
            Some(&dir.join("a.bam")),
            false,
        )
        .output("outside_calls", &dir.join("S1_outside_calls.tsv"))
}

#[test]
fn an_output_of_older_code_is_neither_adopted_nor_taken_as_current() {
    // Adoption only while the step's number is 1.
    let d = scratch("older-adopt");
    made(&d);
    let raised = Action::new("29", "2")
        .input(
            Kind::Input,
            "alignment",
            None,
            Some(&d.join("S1.bam")),
            false,
        )
        .output("vcf", &d.join("S1_somatic.vcf.gz"));
    let Ok(Sealed::NotAdopted(why)) = raised.seal_now(true) else {
        panic!("an output from before receipts must not be adopted at recipe 2");
    };
    assert!(why.contains("CACHE_RECIPE is 2"), "{why}");
    assert!(!og_cache::receipt_path(&d.join("S1_somatic.vcf.gz")).exists());

    // A consumer told the producer's current number refuses a receipt with
    // another one, and takes one with the same number.
    let d = scratch("older-require");
    write(&d.join("a.bam"), b"bam A");
    write(&d.join("S1_outside_calls.tsv"), b"CYP2D6\t*1/*4\n");
    write(&d.join("S1_pharmcat.json"), b"{}");
    step36_at(&d, "1").seal_now(false).unwrap();
    let r = og_cache::Receipt::read(&d.join("S1_outside_calls.tsv"))
        .unwrap()
        .unwrap();
    assert_eq!(r.cache_recipe, 1);
    assert!(
        step07(&d, "a.bam")
            .producer("outside_calls", "36", "outside_calls", 1, &r36(1))
            .hit()
            .is_ok()
    );
    let Err(Refused(msg)) = step07(&d, "a.bam")
        .producer("outside_calls", "36", "outside_calls", 2, &r36(2))
        .hit()
    else {
        panic!("outside calls from recipe 1 must not pass once step 36 is at 2");
    };
    assert!(
        msg.contains("older version") && msg.contains("recipe 1, now 2"),
        "{msg}"
    );
    assert!(msg.contains("scripts/36-pgx-consensus.sh S1"), "{msg}");
    step36_at(&d, "2").seal_now(false).unwrap();
    assert!(
        step07(&d, "a.bam")
            .producer("outside_calls", "36", "outside_calls", 2, &r36(2))
            .hit()
            .is_ok()
    );
}

#[test]
fn a_prerequisite_from_before_receipts_is_older_code_once_its_producer_is_above_1() {
    let g = scratch("older-snapshot");
    fs::create_dir_all(g.join("S1")).unwrap();
    write(&g.join("S1/a.bam"), b"bam A");
    write(
        &g.join("S1/S1_outside_calls.tsv"),
        b"made before the upgrade",
    );
    assert!(
        step07_in(&g, "a.bam")
            .producer("outside_calls", "36", "outside_calls", 1, &r36(1))
            .hit()
            .is_ok()
    );
    let Err(Refused(msg)) = step07_in(&g, "a.bam")
        .producer("outside_calls", "36", "outside_calls", 2, &r36(2))
        .hit()
    else {
        panic!("the snapshot must not vouch for older code's output");
    };
    assert!(msg.contains("older version of its step"), "{msg}");
}

/// Step 07 reading the calls too, as a person's input next to the alignment.
fn step07_calls(g: &Path) -> Action {
    step07_in(g, "a.bam").input(
        Kind::Input,
        "calls",
        None,
        Some(&g.join("S1/S1.vcf.gz")),
        false,
    )
}

/// Step 04 in small: the calls from the alignment.
fn step04(g: &Path) -> Action {
    Action::new("04", "1")
        .genome_dir(Some(g))
        .input(
            Kind::Input,
            "alignment",
            None,
            Some(&g.join("S1/a.bam")),
            false,
        )
        .output("calls", &g.join("S1/S1.vcf.gz"))
}

fn upgraded_sample(name: &str) -> Dir {
    let g = scratch(name);
    fs::create_dir_all(g.join("S1")).unwrap();
    write(&g.join("S1/a.bam"), b"bam A");
    write(&g.join("S1/S1.vcf.gz"), b"calls from bam A");
    write(
        &g.join("S1/S1_outside_calls.tsv"),
        b"made before the upgrade",
    );
    g
}

#[test]
fn an_adopted_upstream_output_still_vouches_for_a_prerequisite_from_before_receipts() {
    // The producer adopts its old output first, then the consumer runs.
    let g = upgraded_sample("snapshot-adopted-first");
    assert_eq!(step04(&g).seal_now(true), Ok(Sealed::Sealed));
    assert!(
        matches!(step07_calls(&g).hit(), Ok(Hit::Miss(_))),
        "an adopted VCF is the file from before the upgrade, not one made since"
    );
    // The consumer runs first, then the producer adopts, then the consumer again.
    let g = upgraded_sample("snapshot-adopted-later");
    assert!(matches!(step07_calls(&g).hit(), Ok(Hit::Miss(_))));
    assert_eq!(step04(&g).seal_now(true), Ok(Sealed::Sealed));
    write(&g.join("S1/S1_pharmcat.json"), b"{}");
    step07_calls(&g).seal_now(false).unwrap();
    assert_eq!(
        step07_calls(&g).hit(),
        Ok(Hit::Hit),
        "adopting the VCF changes nothing the consumer was made from"
    );
    // Calls made again from other bytes after that: the old outside calls are refused.
    write(&g.join("S1/S1.vcf.gz"), b"calls made again, other bytes");
    step04(&g).seal_now(false).unwrap();
    assert!(matches!(step07_calls(&g).hit(), Err(Refused(_))));
}

#[test]
fn two_runs_that_start_together_both_keep_their_snapshot_entries() {
    use std::sync::{Arc, Barrier};
    for round in 0..10 {
        let g = scratch(&format!("snapshot-race-{round}"));
        fs::create_dir_all(g.join("S1")).unwrap();
        let roles: Vec<String> = (0..8).map(|i| format!("source{i}")).collect();
        for r in &roles {
            write(&g.join("S1").join(r), r.as_bytes());
        }
        let start = Arc::new(Barrier::new(roles.len()));
        let runs: Vec<_> = roles
            .iter()
            .map(|r| {
                let (g, r, start) = (g.to_path_buf(), r.clone(), Arc::clone(&start));
                std::thread::spawn(move || {
                    start.wait();
                    Action::new("x", "1")
                        .genome_dir(Some(&g))
                        .input(Kind::Input, &r, None, Some(&g.join("S1").join(&r)), false)
                        .output("out", &g.join("S1").join(format!("{r}.out")))
                        .hit()
                        .unwrap();
                })
            })
            .collect();
        for t in runs {
            t.join().unwrap();
        }
        let snap = og_cache::action::read_snapshot(&g.join("S1")).unwrap();
        let got: Vec<&String> = snap.keys().collect();
        assert_eq!(got, roles.iter().collect::<Vec<_>>(), "round {round}");
        let left: Vec<_> = fs::read_dir(g.join("S1").join(og_cache::action::SNAPSHOT))
            .unwrap()
            .flatten()
            .filter(|e| e.file_name().to_string_lossy().starts_with('.'))
            .collect();
        assert!(left.is_empty(), "no temporary file is left behind");
    }
}

#[test]
fn an_output_made_without_an_optional_file_is_refused_by_a_reader_that_has_one() {
    let d = scratch("absent-lineage");
    made(&d);
    // Step 29 runs with no panel: its lineage records the panel as absent.
    step29(&d, None).seal_now(false).unwrap();
    let r = og_cache::Receipt::read(&d.join("S1_somatic.vcf.gz"))
        .unwrap()
        .unwrap();
    assert_eq!(r.lineage.get("res/pon").map(String::as_str), Some("-"));
    let reader = |pon: bool| {
        let a = Action::new("30", "1")
            .input(
                Kind::Require,
                "somatic",
                None,
                Some(&d.join("S1_somatic.vcf.gz")),
                false,
            )
            .producer("somatic", "29", "vcf", 1, &step29_recipe())
            .output("report", &d.join("S1_report.tsv"));
        a.input(
            Kind::Resource,
            "pon",
            None,
            pon.then(|| d.join("pon.vcf.gz")).as_deref(),
            true,
        )
    };
    write(&d.join("S1_report.tsv"), b"report");
    assert!(
        reader(false).hit().is_ok(),
        "no panel on either side agrees"
    );
    write(&d.join("pon.vcf.gz"), b"panel");
    let Err(Refused(msg)) = reader(true).hit() else {
        panic!("a reader with a panel must not take an output made without one");
    };
    assert!(msg.contains("without a pon file"), "{msg}");
}

#[test]
fn an_output_made_with_an_optional_file_is_refused_by_a_reader_without_one() {
    let d = scratch("present-lineage");
    made(&d);
    // Step 29 runs with a panel: its lineage records the panel's id.
    write(&d.join("pon.vcf.gz"), b"panel");
    step29(&d, None).seal_now(false).unwrap();
    let r = og_cache::Receipt::read(&d.join("S1_somatic.vcf.gz"))
        .unwrap()
        .unwrap();
    assert_ne!(r.lineage.get("res/pon").map(String::as_str), Some("-"));
    let reader = |pon: bool| {
        Action::new("30", "1")
            .input(
                Kind::Require,
                "somatic",
                None,
                Some(&d.join("S1_somatic.vcf.gz")),
                false,
            )
            .producer("somatic", "29", "vcf", 1, &step29_recipe())
            .input(
                Kind::Resource,
                "pon",
                None,
                pon.then(|| d.join("pon.vcf.gz")).as_deref(),
                true,
            )
            .output("report", &d.join("S1_report.tsv"))
    };
    write(&d.join("S1_report.tsv"), b"report");
    assert!(
        reader(true).hit().is_ok(),
        "the same panel on both sides agrees"
    );
    let Err(Refused(msg)) = reader(false).hit() else {
        panic!("a reader without a panel must not take an output made with one");
    };
    assert!(msg.contains("was made with a pon file"), "{msg}");
}

fn step29_recipe() -> String {
    og_cache::receipt::recipe_hash(1, &["broadinstitute/gatk:4.6@sha256:00".to_owned()], None)
}

#[test]
fn a_required_input_is_checked_against_its_producers_step_output_and_recipe() {
    let d = scratch("producer-identity");
    write(&d.join("a.bam"), b"bam A");
    write(&d.join("S1_outside_calls.tsv"), b"CYP2D6\t*1/*4\n");
    write(&d.join("S1_pharmcat.json"), b"{}");
    step36_at(&d, "1").seal_now(false).unwrap();
    assert!(step07(&d, "a.bam").hit().is_ok());
    // Another step wrote it.
    let Err(Refused(msg)) = step07(&d, "a.bam")
        .producer("outside_calls", "35", "outside_calls", 1, &r36(1))
        .hit()
    else {
        panic!("a receipt from another step must not pass");
    };
    assert!(msg.contains("not by step 35"), "{msg}");
    // The step now runs another image at the same number.
    let other = og_cache::receipt::recipe_hash(1, &["pharmcat:3@sha256:11".to_owned()], None);
    let Err(Refused(msg)) = step07(&d, "a.bam")
        .producer("outside_calls", "36", "outside_calls", 1, &other)
        .hit()
    else {
        panic!("a receipt from another image must not pass");
    };
    assert!(msg.contains("other images"), "{msg}");
    // A required input that names no producer.
    let Err(Refused(msg)) = Action::new("07", "1")
        .input(
            Kind::Require,
            "outside_calls",
            None,
            Some(&d.join("S1_outside_calls.tsv")),
            false,
        )
        .output("report", &d.join("S1_pharmcat.json"))
        .hit()
    else {
        panic!("a required input must name its producer");
    };
    assert!(msg.contains("names no producer"), "{msg}");
}

#[test]
fn a_prerequisite_from_before_receipts_is_refused_once_its_steps_images_change() {
    let g = scratch("legacy-recipe");
    fs::create_dir_all(g.join("S1")).unwrap();
    write(&g.join("S1/a.bam"), b"bam A");
    write(
        &g.join("S1/S1_outside_calls.tsv"),
        b"made before the upgrade",
    );
    assert!(step07_in(&g, "a.bam").hit().is_ok());
    let other = og_cache::receipt::recipe_hash(1, &["pharmcat:3@sha256:11".to_owned()], None);
    let Err(Refused(msg)) = step07_in(&g, "a.bam")
        .producer("outside_calls", "36", "outside_calls", 1, &other)
        .hit()
    else {
        panic!("the snapshot must not vouch for an output of the step's older images");
    };
    assert!(msg.contains("its step has changed since"), "{msg}");
}

#[test]
fn a_seal_refuses_an_input_replaced_while_the_tool_ran() {
    let d = scratch("token");
    made(&d);
    let pending = step29(&d, None).stage(Some(".owngenome-stage-pending"));
    let token = pending.token().unwrap();
    write(&d.join("S1.bam"), b"reads replaced while the tool ran");
    let Err(Refused(msg)) = pending.seal(&token, false) else {
        panic!("a seal must not record inputs the tool never read");
    };
    assert!(msg.contains("changed while the step ran"), "{msg}");
    assert!(!receipt_path(&d.join("S1_somatic.vcf.gz")).exists());
}

#[test]
fn outputs_from_two_runs_of_the_same_key_miss() {
    let d = scratch("coherent");
    write(&d.join("in"), b"input");
    let step = || {
        Action::new("x", "1")
            .input(Kind::Input, "src", None, Some(&d.join("in")), false)
            .output("data", &d.join("out.vcf.gz"))
            .output("index", &d.join("out.vcf.gz.tbi"))
    };
    write(&d.join("out.vcf.gz"), b"data, run 1");
    write(&d.join("out.vcf.gz.tbi"), b"index, run 1");
    step().seal_now(false).unwrap();
    let keep = fs::read(receipt_path(&d.join("out.vcf.gz.tbi"))).unwrap();
    write(&d.join("out.vcf.gz"), b"data, run 2");
    write(&d.join("out.vcf.gz.tbi"), b"index, run 2");
    step().seal_now(false).unwrap();
    assert_eq!(step().hit(), Ok(Hit::Hit));
    // The index of run 1 comes back beside the data of run 2.
    write(&d.join("out.vcf.gz.tbi"), b"index, run 1");
    fs::write(receipt_path(&d.join("out.vcf.gz.tbi")), keep).unwrap();
    let Ok(Hit::Miss(why)) = step().hit() else {
        panic!("a data file and an index from two runs must not hit");
    };
    assert!(why.contains("another run"), "{why}");
}

#[test]
fn a_damaged_snapshot_is_an_error_not_a_new_snapshot() {
    let g = upgraded_sample("snapshot-damaged");
    assert!(step07_in(&g, "a.bam").hit().is_ok());
    let entry = g
        .join("S1")
        .join(og_cache::action::SNAPSHOT)
        .join("alignment");
    write(&entry, b"");
    let Err(Refused(msg)) = step07_in(&g, "a.bam").hit() else {
        panic!("an empty snapshot entry must not be taken again");
    };
    assert!(msg.contains("is damaged"), "{msg}");
    // The snapshot folder in the way as a file.
    let g = upgraded_sample("snapshot-blocked");
    write(
        &g.join("S1").join(og_cache::action::SNAPSHOT),
        b"not a folder",
    );
    assert!(matches!(step07_in(&g, "a.bam").hit(), Err(Refused(_))));
}

#[test]
fn an_old_output_is_not_adopted_once_a_source_or_resource_changed_since_the_upgrade() {
    // A source: the first run saw bam A, the bam is now another.
    let g = upgraded_sample("adopt-source-changed");
    assert!(matches!(step04(&g).hit(), Ok(Hit::Miss(_))));
    write(&g.join("S1/a.bam"), b"bam B");
    let Ok(Sealed::NotAdopted(why)) = step04(&g).seal_now(true) else {
        panic!("the old calls were made from bam A, not bam B");
    };
    assert!(why.contains("changed since"), "{why}");
    assert!(!receipt_path(&g.join("S1/S1.vcf.gz")).exists());
    // A resource: the first run saw one reference, it is now another.
    let g = upgraded_sample("adopt-resource-changed");
    write(&g.join("ref.fa"), b"reference 1");
    let with_ref = || {
        step04(&g).input(
            Kind::Resource,
            "reference",
            None,
            Some(&g.join("ref.fa")),
            false,
        )
    };
    assert!(matches!(with_ref().hit(), Ok(Hit::Miss(_))));
    write(&g.join("ref.fa"), b"reference 2");
    let Ok(Sealed::NotAdopted(why)) = with_ref().seal_now(true) else {
        panic!("the old calls were made with reference 1");
    };
    assert!(why.contains("a resource changed since"), "{why}");
    // Unchanged: adopted.
    write(&g.join("ref.fa"), b"reference 1");
    assert_eq!(with_ref().seal_now(true), Ok(Sealed::Sealed));
}

#[test]
fn a_changed_or_new_index_beside_an_input_misses() {
    let d = scratch("sidecars");
    made(&d);
    write(&d.join("S1.bam.bai"), b"bai A");
    write(&d.join("pon.vcf.gz"), b"panel");
    write(&d.join("pon.vcf.gz.tbi"), b"tbi A");
    step29(&d, None).seal_now(false).unwrap();
    assert_eq!(step29(&d, None).hit(), Ok(Hit::Hit));
    // The BAM's index repaired, the data unchanged.
    write(&d.join("S1.bam.bai"), b"bai B");
    assert!(matches!(step29(&d, None).hit(), Ok(Hit::Miss(_))));
    step29(&d, None).seal_now(false).unwrap();
    // A .csi beside the panel's .tbi: a tool may open it instead.
    write(&d.join("pon.vcf.gz.csi"), b"csi");
    assert!(matches!(step29(&d, None).hit(), Ok(Hit::Miss(_))));
    step29(&d, None).seal_now(false).unwrap();
    // An index named without the data's extension (S1.bai).
    write(&d.join("S1.bai"), b"bai C");
    assert!(matches!(step29(&d, None).hit(), Ok(Hit::Miss(_))));
    step29(&d, None).seal_now(false).unwrap();
    assert_eq!(step29(&d, None).hit(), Ok(Hit::Hit));
    // A reference's .fai and .dict.
    write(&d.join("ref.fa"), b">chr1\nACGT\n");
    write(&d.join("ref.fa.fai"), b"chr1\t4\t6\t4\t5\n");
    write(&d.join("ref.dict"), b"@SQ\tSN:chr1\tLN:4\n");
    let with_ref = || {
        step29(&d, None).input(
            Kind::Resource,
            "reference",
            None,
            Some(&d.join("ref.fa")),
            false,
        )
    };
    with_ref().seal_now(false).unwrap();
    assert_eq!(with_ref().hit(), Ok(Hit::Hit));
    write(&d.join("ref.fa.fai"), b"chr1\t4\t6\t4\t9\n");
    assert!(matches!(with_ref().hit(), Ok(Hit::Miss(_))));
    with_ref().seal_now(false).unwrap();
    write(&d.join("ref.dict"), b"@SQ\tSN:chr1\tLN:5\n");
    assert!(matches!(with_ref().hit(), Ok(Hit::Miss(_))));
    let r = og_cache::Receipt::read(&d.join("S1_somatic.vcf.gz"))
        .unwrap()
        .unwrap();
    assert!(
        r.inputs.contains_key("res/reference#.fai"),
        "{:?}",
        r.inputs
    );
    assert!(
        r.inputs.contains_key("res/reference#~.dict"),
        "{:?}",
        r.inputs
    );
    // The lineage holds the indexes too, so a later reader of the same
    // reference through another index conflicts.
    assert!(
        r.lineage.contains_key("res/reference#.fai"),
        "{:?}",
        r.lineage
    );
}

/// htslib tries `<stem>.csi` before `<name>.bai` (sample.csi beside
/// sample.bam), and htsjdk falls back to `<name>.dict` (ref.fa.dict) when
/// `<stem>.dict` is not there: either appearing is a change.
#[test]
fn an_index_under_the_other_names_the_tools_look_for_misses() {
    let d = scratch("sidecar-names");
    made(&d);
    write(&d.join("S1.bam.bai"), b"bai A");
    step29(&d, None).seal_now(false).unwrap();
    assert_eq!(step29(&d, None).hit(), Ok(Hit::Hit));
    write(&d.join("S1.csi"), b"csi");
    assert!(matches!(step29(&d, None).hit(), Ok(Hit::Miss(_))));
    step29(&d, None).seal_now(false).unwrap();
    assert_eq!(step29(&d, None).hit(), Ok(Hit::Hit));
    write(&d.join("ref.fa"), b">chr1\nACGT\n");
    let with_ref = || {
        step29(&d, None).input(
            Kind::Resource,
            "reference",
            None,
            Some(&d.join("ref.fa")),
            false,
        )
    };
    with_ref().seal_now(false).unwrap();
    assert_eq!(with_ref().hit(), Ok(Hit::Hit));
    write(&d.join("ref.fa.dict"), b"@SQ\tSN:chr1\tLN:4\n");
    assert!(matches!(with_ref().hit(), Ok(Hit::Miss(_))));
    with_ref().seal_now(false).unwrap();
    let r = og_cache::Receipt::read(&d.join("S1_somatic.vcf.gz"))
        .unwrap()
        .unwrap();
    assert!(r.inputs.contains_key("alignment#~.csi"), "{:?}", r.inputs);
    assert!(
        r.inputs.contains_key("res/reference#.dict"),
        "{:?}",
        r.inputs
    );
}

/// Every FASTA extension htsjdk knows has its dictionary keyed, both names:
/// `ref.dict` beside `ref.fas`, and beside a compressed `ref.txt.gz`.
#[test]
fn a_dictionary_beside_any_fasta_extension_misses() {
    for fasta in ["ref.fas", "ref.txt.gz", "ref.fasta.gz"] {
        let d = scratch(&format!("dict-{fasta}"));
        made(&d);
        write(&d.join(fasta), b">chr1\nACGT\n");
        let with_ref = || {
            step29(&d, None).input(
                Kind::Resource,
                "reference",
                None,
                Some(&d.join(fasta)),
                false,
            )
        };
        with_ref().seal_now(false).unwrap();
        assert_eq!(with_ref().hit(), Ok(Hit::Hit), "{fasta}");
        write(&d.join("ref.dict"), b"@SQ\tSN:chr1\tLN:4\n");
        assert!(
            matches!(with_ref().hit(), Ok(Hit::Miss(_))),
            "{fasta}: ref.dict"
        );
        with_ref().seal_now(false).unwrap();
        // The same bytes under the second name change nothing a tool reads
        // (step 04b makes that copy for GRIDSS). Other bytes do.
        let second = d.join(format!("{fasta}.dict"));
        write(&second, b"@SQ\tSN:chr1\tLN:4\n");
        assert_eq!(with_ref().hit(), Ok(Hit::Hit), "{fasta}: a copy");
        write(&second, b"@SQ\tSN:chr1\tLN:5\n");
        assert!(
            matches!(with_ref().hit(), Ok(Hit::Miss(_))),
            "{fasta}: {fasta}.dict"
        );
        // Without the first name, htsjdk reads the second.
        std::fs::remove_file(d.join("ref.dict")).unwrap();
        write(&second, b"@SQ\tSN:chr1\tLN:4\n");
        assert!(
            matches!(with_ref().hit(), Ok(Hit::Miss(_))),
            "{fasta}: only {fasta}.dict"
        );
    }
}

/// An index the run writes beside its input (`bcftools index`) is its
/// output, not its input: the key taken before the run still holds after
/// it, and another VCF misses whatever the times of the two files say.
#[test]
fn an_index_a_run_writes_beside_its_input_is_its_output() {
    let d = scratch("own-index");
    write(&d.join("v.vcf.gz"), b"vep A");
    let index = || {
        Action::new("30", "1")
            .memo(None)
            .image("bcftools@sha256:00")
            .input(Kind::Input, "vep", None, Some(&d.join("v.vcf.gz")), false)
            .output("vep_index", &d.join("v.vcf.gz.tbi"))
    };
    let pending = index().stage(Some(".owngenome-stage-pending"));
    let before = pending.token().unwrap();
    write(
        &d.join(".owngenome-stage-pending/v.vcf.gz.tbi"),
        b"index of A",
    );
    assert_eq!(pending.seal(&before, false), Ok(Sealed::Sealed));
    assert_eq!(index().hit(), Ok(Hit::Hit));
    write(&d.join("v.vcf.gz"), b"vep B");
    assert!(matches!(index().hit(), Ok(Hit::Miss(_))));
}

#[test]
fn a_writable_sample_whose_snapshot_folder_cannot_be_written_adopts_nothing() {
    if is_root() {
        eprintln!("skip: root ignores a read-only mode");
        return;
    }
    let g = upgraded_sample("snapshot-unwritable");
    let snap = g.join("S1").join(og_cache::action::SNAPSHOT);
    fs::create_dir_all(&snap).unwrap();
    chmod(&snap, 0o555);
    let adopted = step04(&g).seal_now(true);
    chmod(&snap, 0o755);
    let Err(Refused(msg)) = adopted else {
        panic!(
            "a sample that can be written but whose snapshot cannot must not adopt: {adopted:?}"
        );
    };
    assert!(msg.contains("cannot record"), "{msg}");
    assert!(!receipt_path(&g.join("S1/S1.vcf.gz")).exists());
}

/// Any first call on GENOME_DIR: it takes the upgrade stamps, and reads
/// nothing of sample S1.
fn first_call(g: &Path) {
    write(&g.join("other.txt"), b"x");
    let _ = Action::new("00", "1")
        .genome_dir(Some(g))
        .input(
            Kind::Resource,
            "other",
            None,
            Some(&g.join("other.txt")),
            false,
        )
        .output("o", &g.join("o.txt"))
        .hit();
    assert!(
        g.join(og_cache::action::SNAPSHOT)
            .join(og_cache::upgrade::STAMPS)
            .is_file()
    );
}

#[test]
fn a_file_first_seen_after_the_upgrade_stamps_is_not_adopted() {
    // Control: unchanged since the first call, so adopted.
    let g = upgraded_sample("stamps-kept");
    first_call(&g);
    assert_eq!(step04(&g).seal_now(true), Ok(Sealed::Sealed));
    // The BAM replaced after the first call, before step 04 first read it.
    let g = upgraded_sample("stamps-replaced");
    first_call(&g);
    write(&g.join("S1/a.bam"), b"bam B");
    let Ok(Sealed::NotAdopted(why)) = step04(&g).seal_now(true) else {
        panic!("the old calls may come from the BAM of before");
    };
    assert!(why.contains("when OwnGenome was upgraded"), "{why}");
    // A resource that appeared after the first call.
    let g = upgraded_sample("stamps-new-resource");
    first_call(&g);
    write(&g.join("ref.fa"), b"reference");
    let with_ref = step04(&g).input(
        Kind::Resource,
        "reference",
        None,
        Some(&g.join("ref.fa")),
        false,
    );
    assert!(matches!(with_ref.seal_now(true), Ok(Sealed::NotAdopted(_))));
    // An optional resource that was there and is gone.
    let g = upgraded_sample("stamps-gone");
    write(&g.join("pon.vcf.gz"), b"panel");
    first_call(&g);
    fs::remove_file(g.join("pon.vcf.gz")).unwrap();
    let with_pon = step04(&g).input(
        Kind::Resource,
        "pon",
        None,
        Some(&g.join("pon.vcf.gz")),
        true,
    );
    assert!(matches!(with_pon.seal_now(true), Ok(Sealed::NotAdopted(_))));
}

/// Step 07 reading ClinVar too: a resource the outside calls may depend on.
fn step07_clinvar(g: &Path) -> Action {
    step07_in(g, "a.bam").input(
        Kind::Resource,
        "clinvar",
        None,
        Some(&g.join("clinvar.vcf.gz")),
        false,
    )
}

#[test]
fn a_prerequisite_from_before_receipts_is_refused_once_a_resource_changed_and_makes_legacy_results()
{
    let g = upgraded_sample("legacy-resource");
    write(&g.join("clinvar.vcf.gz"), b"clinvar A");
    write(&g.join("S1/S1_pharmcat.json"), b"{}");
    // Unchanged: passes, and what is made from it is legacy.
    assert!(matches!(step07_clinvar(&g).hit(), Ok(Hit::Miss(_))));
    step07_clinvar(&g).seal_now(false).unwrap();
    let r = og_cache::Receipt::read(&g.join("S1/S1_pharmcat.json"))
        .unwrap()
        .unwrap();
    assert!(r.legacy && !r.adopted);
    let (hit, _, legacy) = step07_clinvar(&g).hit_detail().unwrap();
    assert_eq!((hit, legacy), (Hit::Hit, true));
    // One step further: still legacy.
    let after = || {
        Action::new("24", "1")
            .genome_dir(Some(&g))
            .input(
                Kind::Input,
                "pharmcat",
                None,
                Some(&g.join("S1/S1_pharmcat.json")),
                false,
            )
            .output("report", &g.join("S1/report.html"))
    };
    write(&g.join("S1/report.html"), b"<html>");
    after().seal_now(false).unwrap();
    let r = og_cache::Receipt::read(&g.join("S1/report.html"))
        .unwrap()
        .unwrap();
    assert!(r.legacy);
    // ClinVar B now: the outside calls may come from A.
    write(&g.join("clinvar.vcf.gz"), b"clinvar B");
    let Err(Refused(msg)) = step07_clinvar(&g).hit() else {
        panic!("a legacy prerequisite must not pass with another ClinVar");
    };
    assert!(msg.contains("clinvar") && msg.contains("upgraded"), "{msg}");
}

#[test]
fn a_verified_hit_is_not_legacy() {
    let d = scratch("verified-hit");
    made(&d);
    step29(&d, None).seal_now(false).unwrap();
    let (hit, _, legacy) = step29(&d, None).hit_detail().unwrap();
    assert_eq!((hit, legacy), (Hit::Hit, false));
    // Adopted: a legacy hit.
    let g = upgraded_sample("adopted-hit");
    step04(&g).seal_now(true).unwrap();
    let (hit, _, legacy) = step04(&g).hit_detail().unwrap();
    assert_eq!((hit, legacy), (Hit::Hit, true));
}

#[test]
fn verify_fails_on_a_staged_file_replaced_before_or_during_the_task() {
    use og_cache::verify::{Failed, cli};
    let d = scratch("verify");
    let f = d.join("clinvar.vcf.gz");
    write(&f, b"release A");
    let a = digest(&f, None).unwrap().sha256;
    let state = d.join(".og-verify");
    let args = |dg: &str| vec![dg.to_owned(), f.display().to_string()];
    // The launch's bytes: passes at the start and at the end.
    assert_eq!(cli(&args(&a), &state), Ok(()));
    assert_eq!(cli(&["--unchanged".to_owned()], &state), Ok(()));
    // Replaced during the task, same size and time.
    let t = mtime(&f);
    write(&f, b"release B");
    set_mtime(&f, t);
    assert!(matches!(
        cli(&["--unchanged".to_owned()], &state),
        Err(Failed::Changed(_))
    ));
    // Replaced before the task started.
    let Err(Failed::Changed(msg)) = cli(&args(&a), &state) else {
        panic!("a file replaced after the launch digest must fail the task");
    };
    assert!(msg.contains("replaced"), "{msg}");
    // A digest that is not one.
    assert!(matches!(cli(&args("abc"), &state), Err(Failed::Usage(_))));
}

#[test]
fn an_index_beside_an_input_replaced_appeared_or_removed_since_the_upgrade_adopts_nothing() {
    // Control: the BAM's index unchanged since the first call: adopted.
    let g = upgraded_sample("side-kept");
    write(&g.join("S1/a.bam.bai"), b"bai A");
    first_call(&g);
    assert_eq!(step04(&g).seal_now(true), Ok(Sealed::Sealed));
    // Replaced after the first call, the BAM unchanged.
    let g = upgraded_sample("side-replaced");
    write(&g.join("S1/a.bam.bai"), b"bai A");
    first_call(&g);
    write(&g.join("S1/a.bam.bai"), b"bai B");
    let Ok(Sealed::NotAdopted(why)) = step04(&g).seal_now(true) else {
        panic!("the old calls may come through the index of before");
    };
    assert!(why.contains("an index was not there"), "{why}");
    // Appeared after the first call.
    let g = upgraded_sample("side-appeared");
    first_call(&g);
    write(&g.join("S1/a.bai"), b"bai C");
    let Ok(Sealed::NotAdopted(why)) = step04(&g).seal_now(true) else {
        panic!("an index that was not there at the upgrade vouches for nothing");
    };
    assert!(why.contains("when OwnGenome was upgraded"), "{why}");
    // Removed after the first call.
    let g = upgraded_sample("side-removed");
    write(&g.join("S1/a.bam.bai"), b"bai A");
    first_call(&g);
    fs::remove_file(g.join("S1/a.bam.bai")).unwrap();
    let Ok(Sealed::NotAdopted(why)) = step04(&g).seal_now(true) else {
        panic!("the old calls may come through the index that is gone");
    };
    assert!(why.contains("is gone"), "{why}");
    // A resource's .fai replaced, the FASTA unchanged.
    let g = upgraded_sample("side-resource");
    write(&g.join("ref.fa"), b">chr1\nACGT\n");
    write(&g.join("ref.fa.fai"), b"chr1\t4\t6\t4\t5\n");
    first_call(&g);
    write(&g.join("ref.fa.fai"), b"chr1\t4\t6\t4\t9\n");
    let with_ref = step04(&g).input(
        Kind::Resource,
        "reference",
        None,
        Some(&g.join("ref.fa")),
        false,
    );
    assert!(matches!(with_ref.seal_now(true), Ok(Sealed::NotAdopted(_))));
    // A step that does not read the reference still adopts.
    assert!(matches!(step04(&g).seal_now(true), Ok(Sealed::Sealed)));
}

/// An index the upgrade stamps saw beside the source, removed before any
/// step read the sample: the outside calls from before the upgrade may come
/// through it, so they are refused, as adoption would be.
#[test]
fn a_prerequisite_from_before_receipts_is_refused_once_an_index_the_stamps_saw_is_gone() {
    let g = upgraded_sample("side-prerequisite-gone");
    write(&g.join("S1/a.bam.bai"), b"bai A");
    write(&g.join("S1/S1_pharmcat.json"), b"{}");
    first_call(&g);
    fs::remove_file(g.join("S1/a.bam.bai")).unwrap();
    let Err(Refused(msg)) = step07_in(&g, "a.bam").hit() else {
        panic!("outside calls from before the upgrade may come through the index that is gone");
    };
    assert!(msg.contains("a.bam.bai beside"), "{msg}");
    // Control: the index kept, the calls pass.
    let g = upgraded_sample("side-prerequisite-kept");
    write(&g.join("S1/a.bam.bai"), b"bai A");
    write(&g.join("S1/S1_pharmcat.json"), b"{}");
    first_call(&g);
    assert!(matches!(step07_in(&g, "a.bam").hit(), Ok(Hit::Miss(_))));
}

/// An input a run sealed with other bytes since the upgrade gives an old
/// output no evidence: the index from before receipts was made from the
/// VCF of the upgrade, not from the one sealed since.
#[test]
fn an_input_sealed_with_other_bytes_since_the_upgrade_adopts_nothing() {
    let g = upgraded_sample("sealed-since");
    write(&g.join("S1/v.vcf.gz"), b"vep A");
    write(&g.join("S1/v.vcf.gz.tbi"), b"index of A");
    first_call(&g);
    let producer = || {
        Action::new("13", "1")
            .genome_dir(Some(&g))
            .input(
                Kind::Input,
                "alignment",
                None,
                Some(&g.join("S1/a.bam")),
                false,
            )
            .output("vep", &g.join("S1/v.vcf.gz"))
    };
    let pending = producer().stage(Some(".owngenome-stage-pending"));
    let before = pending.token().unwrap();
    write(&g.join("S1/.owngenome-stage-pending/v.vcf.gz"), b"vep B");
    assert_eq!(pending.seal(&before, false), Ok(Sealed::Sealed));
    let index = || {
        Action::new("30", "1")
            .genome_dir(Some(&g))
            .input(
                Kind::Input,
                "vep",
                None,
                Some(&g.join("S1/v.vcf.gz")),
                false,
            )
            .output("vep_index", &g.join("S1/v.vcf.gz.tbi"))
    };
    let Ok(Sealed::NotAdopted(why)) = index().seal_now(true) else {
        panic!("the index of the VCF of the upgrade was adopted for the VCF sealed since");
    };
    assert!(why.contains("an input"), "{why}");
}

/// An index adopted from before the upgrade is legacy, and so is a result
/// read through it: its reader seals legacy, never verified.
#[test]
fn a_result_read_through_an_adopted_index_is_legacy() {
    let g = upgraded_sample("adopted-index");
    write(&g.join("S1/v.vcf.gz"), b"vep A");
    write(&g.join("S1/v.vcf.gz.tbi"), b"index of A");
    first_call(&g);
    let index = Action::new("30", "1")
        .genome_dir(Some(&g))
        .input(
            Kind::Input,
            "vep",
            None,
            Some(&g.join("S1/v.vcf.gz")),
            false,
        )
        .output("vep_index", &g.join("S1/v.vcf.gz.tbi"));
    assert_eq!(index.seal_now(true), Ok(Sealed::Sealed));
    write(&g.join("S1/out.txt"), b"annotated");
    let reader = || {
        Action::new("31", "1")
            .genome_dir(Some(&g))
            .input(
                Kind::Input,
                "vep",
                None,
                Some(&g.join("S1/v.vcf.gz")),
                false,
            )
            .output("out", &g.join("S1/out.txt"))
    };
    assert_eq!(reader().seal_now(false), Ok(Sealed::Sealed));
    let r = og_cache::Receipt::read(&g.join("S1/out.txt"))
        .unwrap()
        .unwrap();
    assert!(r.is_legacy(), "{r:?}");
    let (hit, _, legacy) = reader().hit_detail().unwrap();
    assert_eq!((hit, legacy), (Hit::Hit, true));
}

#[test]
fn a_prerequisite_from_before_receipts_is_refused_once_an_index_beside_its_source_changed() {
    let g = upgraded_sample("side-prerequisite");
    write(&g.join("S1/a.bam.bai"), b"bai A");
    write(&g.join("S1/S1_pharmcat.json"), b"{}");
    // The first call: the snapshot vouches for the BAM and its index.
    assert!(matches!(step07_in(&g, "a.bam").hit(), Ok(Hit::Miss(_))));
    assert!(step07_in(&g, "a.bam").seal_now(false).is_ok());
    // The index repaired, the BAM unchanged.
    write(&g.join("S1/a.bam.bai"), b"bai B");
    let Err(Refused(msg)) = step07_in(&g, "a.bam").hit() else {
        panic!("outside calls from before the upgrade may come through the old index");
    };
    assert!(msg.contains("a.bam.bai beside"), "{msg}");
}

/// A run that resumes a configured workspace: the seal decides from the
/// workspace's receipt whether its outputs are legacy; the caller cannot.
#[test]
fn a_run_resuming_a_legacy_workspace_seals_legacy() {
    let g = upgraded_sample("continues");
    let ws = g.join("S1/ws/runWorkflow.py");
    fs::create_dir_all(ws.parent().unwrap()).unwrap();
    write(&ws, b"configured from bam A");
    let run = || {
        Action::new("04", "1")
            .genome_dir(Some(&g))
            .input(
                Kind::Input,
                "alignment",
                None,
                Some(&g.join("S1/a.bam")),
                false,
            )
            .output("calls", &g.join("S1/S1.vcf.gz"))
            .continues(Some(&ws))
    };
    // No receipt on the workspace: nothing shows what it was configured from.
    let Err(Refused(msg)) = run().seal_now(false) else {
        panic!("a workspace without a receipt must refuse the seal");
    };
    assert!(msg.contains("runWorkflow.py"), "{msg}");
    // Kept from before the upgrade (adopted): the run's calls are legacy,
    // though the caller seals them as made now.
    let configure_only = || {
        Action::new("04", "1")
            .genome_dir(Some(&g))
            .input(
                Kind::Input,
                "alignment",
                None,
                Some(&g.join("S1/a.bam")),
                false,
            )
            .output("workspace", &ws)
    };
    assert_eq!(configure_only().seal_now(true).unwrap(), Sealed::Sealed);
    assert_eq!(run().seal_now(false).unwrap(), Sealed::Sealed);
    let r = og_cache::Receipt::read(&g.join("S1/S1.vcf.gz"))
        .unwrap()
        .unwrap();
    assert!(r.is_legacy(), "{r:?}");
    let (hit, _, legacy) = step04(&g).hit_detail().unwrap();
    assert_eq!((hit, legacy), (Hit::Hit, true));
    // Configured now: verified.
    write(&ws, b"configured again from bam A");
    let _ = fs::remove_file(receipt_path(&ws));
    configure_only().seal_now(false).unwrap();
    run().seal_now(false).unwrap();
    let (hit, _, legacy) = step04(&g).hit_detail().unwrap();
    assert_eq!((hit, legacy), (Hit::Hit, false));
    // A workspace configured from other inputs: refused.
    write(&g.join("S1/a.bam"), b"bam B");
    assert!(run().seal_now(false).is_err());
}

/// A producer read the alignment through its index; the consumer reads the
/// same alignment and the producer's output. Only the index changed since
/// (replaced, or gone): the producer's output may differ from what the
/// consumer reads, so the consumer refuses. Rebuilt byte for byte, it passes.
#[test]
fn an_index_a_prerequisite_was_made_through_replaced_or_removed_refuses_the_reader() {
    let setup = |name: &str| {
        let d = scratch(name);
        write(&d.join("a.bam"), b"bam A");
        write(&d.join("a.bam.bai"), b"bai A");
        write(&d.join("S1_outside_calls.tsv"), b"CYP2D6\t*1/*4\n");
        step36(&d, "a.bam").seal_now(false).unwrap();
        d
    };
    let d = setup("lineage-index-replaced");
    write(&d.join("a.bam.bai"), b"bai B");
    let Err(Refused(msg)) = step07(&d, "a.bam").hit() else {
        panic!("outside calls made through index A must refuse a reader of index B");
    };
    assert!(msg.contains(".bai"), "{msg}");
    let d = setup("lineage-index-removed");
    fs::remove_file(d.join("a.bam.bai")).unwrap();
    let Err(Refused(msg)) = step07(&d, "a.bam").hit() else {
        panic!("outside calls made through an index that is gone must refuse");
    };
    assert!(msg.contains("this step has none"), "{msg}");
    // Control: the same bytes written again.
    let d = setup("lineage-index-same");
    write(&d.join("a.bam.bai"), b"bai A");
    assert!(matches!(step07(&d, "a.bam").hit(), Ok(Hit::Miss(_))));
}

/// The upgrade stamps saw the outside calls A; step 36 sealed calls B since.
/// A report kept from before receipts was made from A, so it is not adopted
/// while the reader's required input is B. Control: A kept, adopted.
#[test]
fn a_required_input_sealed_since_the_upgrade_adopts_nothing() {
    let g = upgraded_sample("require-adopt-control");
    write(&g.join("S1/S1_pharmcat.json"), b"{}");
    first_call(&g);
    assert_eq!(step07_in(&g, "a.bam").seal_now(true), Ok(Sealed::Sealed));
    let g = upgraded_sample("require-adopt-replaced");
    write(&g.join("S1/S1_pharmcat.json"), b"{}");
    first_call(&g);
    write(&g.join("S1/S1_outside_calls.tsv"), b"calls made since");
    Action::new("36", "1")
        .genome_dir(Some(&g))
        .input(
            Kind::Input,
            "alignment",
            None,
            Some(&g.join("S1/a.bam")),
            false,
        )
        .output("outside_calls", &g.join("S1/S1_outside_calls.tsv"))
        .seal_now(false)
        .unwrap();
    let Ok(Sealed::NotAdopted(why)) = step07_in(&g, "a.bam").seal_now(true) else {
        panic!("a report from calls A must not be adopted with calls B");
    };
    assert!(why.contains("an input"), "{why}");
    assert!(!receipt_path(&g.join("S1/S1_pharmcat.json")).exists());
}

/// A panel the upgrade stamps saw, deleted before any step read it: the
/// outside calls from before receipts may have been made with it, so they
/// are refused, as adoption would be. Control: the panel kept.
#[test]
fn a_prerequisite_from_before_receipts_is_refused_once_an_optional_resource_the_stamps_saw_is_gone()
{
    let reader = |g: &Path| {
        step07_in(g, "a.bam").input(
            Kind::Resource,
            "panel",
            None,
            Some(&g.join("panel.bed")),
            true,
        )
    };
    let g = upgraded_sample("prereq-panel-kept");
    write(&g.join("panel.bed"), b"chr1\t0\t9\n");
    first_call(&g);
    assert!(matches!(reader(&g).hit(), Ok(Hit::Miss(_))));
    let g = upgraded_sample("prereq-panel-gone");
    write(&g.join("panel.bed"), b"chr1\t0\t9\n");
    first_call(&g);
    fs::remove_file(g.join("panel.bed")).unwrap();
    let Err(Refused(msg)) = reader(&g).hit() else {
        panic!("outside calls from before receipts may have been made with the panel that is gone");
    };
    assert!(
        msg.contains("panel.bed") && msg.contains("is gone"),
        "{msg}"
    );
}

/// The reader takes its token while the index beside its input is adopted;
/// after it read the input, the index is made again byte for byte and
/// sealed verified. The seal refuses: the run read through the adopted
/// index, so a verified result would claim more than it holds.
#[test]
fn a_seal_refuses_once_an_index_read_after_the_token_changed_its_provenance() {
    let g = upgraded_sample("token-provenance");
    write(&g.join("S1/v.vcf.gz"), b"vep A");
    write(&g.join("S1/v.vcf.gz.tbi"), b"index of A");
    first_call(&g);
    let index = || {
        Action::new("30", "1")
            .genome_dir(Some(&g))
            .input(
                Kind::Input,
                "vep",
                None,
                Some(&g.join("S1/v.vcf.gz")),
                false,
            )
            .output("vep_index", &g.join("S1/v.vcf.gz.tbi"))
    };
    assert_eq!(index().seal_now(true), Ok(Sealed::Sealed));
    let reader = || {
        Action::new("31", "1")
            .genome_dir(Some(&g))
            .input(
                Kind::Input,
                "vep",
                None,
                Some(&g.join("S1/v.vcf.gz")),
                false,
            )
            .output("out", &g.join("S1/out.txt"))
    };
    let pending = reader().stage(Some(".owngenome-stage-pending"));
    let token = pending.token().unwrap();
    // The tool reads through the adopted index; the index is then made
    // again, the same bytes, by a run that seals it verified.
    write(&g.join("S1/out.txt"), b"annotated");
    fs::remove_file(receipt_path(&g.join("S1/v.vcf.gz.tbi"))).unwrap();
    write(&g.join("S1/v.vcf.gz.tbi"), b"index of A");
    assert_eq!(index().seal_now(false), Ok(Sealed::Sealed));
    let Err(Refused(msg)) = pending.seal(&token, false) else {
        panic!("a run that read through an adopted index must not seal verified");
    };
    assert!(msg.contains("changed while the step ran"), "{msg}");
    assert!(!receipt_path(&g.join("S1/out.txt")).exists());
}

/// A required input from before receipts: the upgrade stamps saw its
/// index. The index deleted, replaced, or a `.csi` added beside it since:
/// the reader refuses it, and nothing is adopted. Control: unchanged.
#[test]
fn a_prerequisite_from_before_receipts_is_refused_once_an_index_beside_it_changed() {
    let reader = |g: &Path| {
        Action::new("39", "1")
            .genome_dir(Some(g))
            .input(
                Kind::Require,
                "hits",
                None,
                Some(&g.join("S1/hits.vcf.gz")),
                false,
            )
            .producer(
                "hits",
                "06",
                "hits",
                1,
                &og_cache::receipt::recipe_hash(1, &[], None),
            )
            .output("out", &g.join("S1/out.txt"))
    };
    let setup = |name: &str| {
        let g = scratch(name);
        fs::create_dir_all(g.join("S1")).unwrap();
        write(&g.join("S1/hits.vcf.gz"), b"hits");
        write(&g.join("S1/hits.vcf.gz.tbi"), b"index of hits");
        write(&g.join("S1/out.txt"), b"made before the upgrade");
        first_call(&g);
        g
    };
    let g = setup("require-side-control");
    assert!(matches!(reader(&g).hit(), Ok(Hit::Miss(_))));
    assert_eq!(reader(&g).seal_now(true), Ok(Sealed::Sealed));
    for (name, change) in [
        ("require-side-deleted", 0),
        ("require-side-replaced", 1),
        ("require-side-added", 2),
    ] {
        let g = setup(name);
        match change {
            0 => fs::remove_file(g.join("S1/hits.vcf.gz.tbi")).unwrap(),
            1 => write(&g.join("S1/hits.vcf.gz.tbi"), b"another index"),
            _ => write(&g.join("S1/hits.vcf.gz.csi"), b"a csi"),
        }
        let Err(Refused(msg)) = reader(&g).hit() else {
            panic!("{name}: the hits from before receipts may come through another index");
        };
        assert!(msg.contains("beside"), "{name}: {msg}");
        assert!(
            !matches!(reader(&g).seal_now(true), Ok(Sealed::Sealed)),
            "{name}: adopted"
        );
    }
}

/// A chain of three steps: a source makes `m`, `m` makes `q`, `q` makes the
/// result. The source changes and `m` is made again with the same bytes, so
/// `q`'s bytes and the key of its receipt stay; what `q` was made from does
/// not. The result misses, and a seal with the token taken before refuses.
#[test]
fn an_input_made_again_from_another_source_with_the_same_bytes_misses() {
    let d = scratch("lineage-transitive");
    let make_m = || {
        Action::new("01", "1")
            .input(Kind::Input, "source", None, Some(&d.join("s.txt")), false)
            .output("mid", &d.join("m.txt"))
    };
    let make_q = || {
        Action::new("02", "1")
            .input(Kind::Input, "mid", None, Some(&d.join("m.txt")), false)
            .output("q", &d.join("q.txt"))
    };
    let result = || {
        Action::new("03", "1")
            .input(Kind::Input, "q", None, Some(&d.join("q.txt")), false)
            .output("result", &d.join("r.txt"))
    };
    write(&d.join("s.txt"), b"source A");
    write(&d.join("m.txt"), b"mid");
    make_m().seal_now(false).unwrap();
    write(&d.join("q.txt"), b"q");
    make_q().seal_now(false).unwrap();
    write(&d.join("r.txt"), b"result");
    result().seal_now(false).unwrap();
    assert_eq!(result().hit(), Ok(Hit::Hit));
    let pending = result().stage(Some(".owngenome-stage-pending"));
    let before = pending.token().unwrap();
    write(&d.join("s.txt"), b"source B");
    make_m().seal_now(false).unwrap();
    assert!(matches!(make_q().hit(), Ok(Hit::Miss(_))));
    make_q().seal_now(false).unwrap();
    let Ok(Hit::Miss(why)) = result().hit() else {
        panic!("a result made from q of source A must not hit once q is of source B");
    };
    assert!(why.contains("own sources have changed"), "{why}");
    let Err(Refused(msg)) = pending.seal(&before, false) else {
        panic!("the token taken before q's lineage changed must not seal");
    };
    assert!(msg.contains("changed while the step ran"), "{msg}");
    // Control: made again, it hits.
    result().seal_now(false).unwrap();
    assert_eq!(result().hit(), Ok(Hit::Hit));
}

/// The absence of an index is part of what a result was made through. Step
/// 36 read the BAM with no `.bai`; a `.bai` that appears since makes step
/// 07, which reads both, refuse the outside calls. Control: no index either
/// time passes, and step 36 run again through the index passes.
#[test]
fn a_result_made_without_an_index_that_appeared_since_is_refused() {
    let d = scratch("lineage-index-added");
    write(&d.join("a.bam"), b"bam A");
    write(&d.join("S1_outside_calls.tsv"), b"CYP2D6\t*1/*4\n");
    step36(&d, "a.bam").seal_now(false).unwrap();
    write(&d.join("S1_pharmcat.json"), b"{}");
    step07(&d, "a.bam").seal_now(false).unwrap();
    assert_eq!(step07(&d, "a.bam").hit(), Ok(Hit::Hit));
    write(&d.join("a.bam.bai"), b"bai A");
    let Err(Refused(msg)) = step07(&d, "a.bam").hit() else {
        panic!("outside calls made with no index must refuse a reader that has one");
    };
    assert!(
        msg.contains(".bai") && msg.contains("S1_outside_calls.tsv"),
        "{msg}"
    );
    step36(&d, "a.bam").seal_now(false).unwrap();
    assert!(matches!(step07(&d, "a.bam").hit(), Ok(Hit::Miss(_))));
}

/// The workspace a run resumes is read at the token. Configure adopted it
/// from before the upgrade; after the token, it gets a verified receipt of
/// the same key and bytes. The seal refuses rather than seal the result
/// verified, and writes nothing.
#[test]
fn a_workspace_whose_receipt_changed_after_the_token_does_not_seal() {
    let g = upgraded_sample("continues-swapped");
    let ws = g.join("S1/ws/runWorkflow.py");
    fs::create_dir_all(ws.parent().unwrap()).unwrap();
    write(&ws, b"configured from bam A");
    let configure = || {
        Action::new("04", "1")
            .genome_dir(Some(&g))
            .input(
                Kind::Input,
                "alignment",
                None,
                Some(&g.join("S1/a.bam")),
                false,
            )
            .output("workspace", &ws)
    };
    let run = || step04(&g).continues(Some(&ws));
    assert_eq!(configure().seal_now(true), Ok(Sealed::Sealed));
    let pending = run().stage(Some(".owngenome-stage-pending"));
    let token = pending.token().unwrap();
    fs::remove_file(receipt_path(&ws)).unwrap();
    assert_eq!(configure().seal_now(false), Ok(Sealed::Sealed));
    let Err(Refused(msg)) = pending.seal(&token, false) else {
        panic!("a run that resumed the adopted workspace must not seal verified");
    };
    assert!(msg.contains("changed while the step ran"), "{msg}");
    assert!(!receipt_path(&g.join("S1/S1.vcf.gz")).exists());
    // Control: a token taken now seals, verified.
    assert_eq!(run().seal_now(false), Ok(Sealed::Sealed));
    assert_eq!(
        step04(&g).hit_detail().map(|(h, _, l)| (h, l)),
        Ok((Hit::Hit, false))
    );
}

/// A person's file at the top of GENOME_DIR (a capture BED) has upgrade
/// evidence like any other: changed or gone since the upgrade stamps, it
/// adopts nothing. Control: unchanged, adopted.
#[test]
fn an_input_at_the_top_of_the_genome_folder_has_upgrade_evidence() {
    for (name, change) in [("top-kept", 0), ("top-edited", 1), ("top-gone", 2)] {
        let g = upgraded_sample(name);
        write(&g.join("capture.bed"), b"chr1\t0\t100\n");
        first_call(&g);
        match change {
            1 => write(&g.join("capture.bed"), b"chr1\t0\t200\n"),
            2 => fs::remove_file(g.join("capture.bed")).unwrap(),
            _ => {}
        }
        let with_bed = step04(&g).input(
            Kind::Input,
            "capture_bed",
            None,
            Some(&g.join("capture.bed")),
            true,
        );
        let got = with_bed.seal_now(true);
        if change == 0 {
            assert_eq!(got, Ok(Sealed::Sealed), "{name}");
        } else {
            let Ok(Sealed::NotAdopted(why)) = got else {
                panic!("{name}: the old output may come from the capture BED of before: {got:?}");
            };
            assert!(why.contains("an input"), "{name}: {why}");
        }
    }
}

/// An index with a receipt says what it was made from. Made from an older
/// version of its data file, it refuses the reader of the new one.
#[test]
fn an_index_whose_receipt_names_another_version_of_its_file_is_refused() {
    let d = scratch("index-lineage");
    let vcf = d.join("v.vcf.gz");
    let index = || {
        Action::new("30", "1")
            .input(Kind::Input, "vep", None, Some(&vcf), false)
            .output("vep_index", &d.join("v.vcf.gz.tbi"))
    };
    let reader = || {
        Action::new("31", "1")
            .input(Kind::Input, "vep", None, Some(&vcf), false)
            .output("out", &d.join("out.txt"))
    };
    write(&vcf, b"vep old");
    write(&d.join("v.vcf.gz.tbi"), b"index of old");
    index().seal_now(false).unwrap();
    assert!(reader().token().is_ok());
    write(&vcf, b"vep new");
    let Err(Refused(msg)) = reader().token() else {
        panic!("an index made from the old VEP output must refuse a reader of the new one");
    };
    assert!(msg.contains("v.vcf.gz"), "{msg}");
}

/// A verified result whose input is now vouched for only by an adopted
/// receipt (same bytes) hits as legacy, never as verified.
#[test]
fn a_verified_hit_over_an_input_now_only_adopted_is_legacy() {
    let g = upgraded_sample("verified-over-adopted");
    write(&g.join("S1/mid.vcf"), b"mid");
    first_call(&g);
    let mid = || {
        Action::new("20", "1")
            .genome_dir(Some(&g))
            .input(
                Kind::Input,
                "alignment",
                None,
                Some(&g.join("S1/a.bam")),
                false,
            )
            .output("mid", &g.join("S1/mid.vcf"))
    };
    let reader = || {
        Action::new("21", "1")
            .genome_dir(Some(&g))
            .input(Kind::Input, "mid", None, Some(&g.join("S1/mid.vcf")), false)
            .output("out", &g.join("S1/out.txt"))
    };
    mid().seal_now(false).unwrap();
    write(&g.join("S1/out.txt"), b"out");
    reader().seal_now(false).unwrap();
    assert_eq!(
        reader().hit_detail().map(|(h, _, l)| (h, l)),
        Ok((Hit::Hit, false))
    );
    fs::remove_file(receipt_path(&g.join("S1/mid.vcf"))).unwrap();
    assert_eq!(mid().seal_now(true), Ok(Sealed::Sealed));
    assert_eq!(
        reader().hit_detail().map(|(h, _, l)| (h, l)),
        Ok((Hit::Hit, true))
    );
}

/// A step with two optional tables that its tool writes into the staging
/// folder `st` (step 16b's gene and exon tables).
fn step16b(g: &Path) -> Action {
    Action::new("16b", "1")
        .genome_dir(Some(g))
        .input(
            Kind::Input,
            "depth",
            None,
            Some(&g.join("S1/depth.bed")),
            false,
        )
        .output_opt("genes", &g.join("S1/genes.tsv"))
        .output_opt("exons", &g.join("S1/exons.tsv"))
        .stage(Some(".og-stage-16b"))
}

/// The tool of [`step16b`]: writes the named tables into the staging folder.
fn tool16b(g: &Path, tables: &[(&str, &[u8])]) {
    let st = g.join("S1/.og-stage-16b");
    fs::create_dir_all(&st).unwrap();
    for (name, body) in tables {
        write(&st.join(name), body);
    }
}

#[test]
fn a_staged_seal_publishes_only_what_the_run_wrote_and_withdraws_the_rest() {
    let g = scratch("staged-opt");
    fs::create_dir_all(g.join("S1")).unwrap();
    write(&g.join("S1/depth.bed"), b"depth 1");
    let (genes, exons) = (g.join("S1/genes.tsv"), g.join("S1/exons.tsv"));
    let a = step16b(&g);
    let t = a.token().unwrap();
    tool16b(&g, &[("genes.tsv", b"genes 1"), ("exons.tsv", b"exons 1")]);
    assert_eq!(a.seal(&t, false), Ok(Sealed::Sealed));
    assert_eq!(fs::read(&genes).unwrap(), b"genes 1");
    assert_eq!(fs::read(&exons).unwrap(), b"exons 1");
    assert!(receipt_path(&exons).is_file());
    assert!(
        !g.join("S1/.og-stage-16b").exists(),
        "the staging folder is gone"
    );
    assert_eq!(step16b(&g).hit(), Ok(Hit::Hit));
    // The input changed, and the tool succeeded but wrote no table: the
    // earlier tables and their receipts are withdrawn, never kept as this
    // run's result.
    write(&g.join("S1/depth.bed"), b"depth 2");
    let a = step16b(&g);
    assert!(matches!(a.hit(), Ok(Hit::Miss(_))));
    let t = a.token().unwrap();
    tool16b(&g, &[]);
    assert_eq!(a.seal(&t, false), Ok(Sealed::Sealed));
    for p in [&genes, &exons] {
        assert!(!p.exists() && !receipt_path(p).exists(), "{}", p.display());
    }
    assert!(
        matches!(step16b(&g).hit(), Ok(Hit::Miss(_))),
        "no output, no hit"
    );
    // A run that writes only the gene table: the exon table stays absent,
    // and an exon table planted after the seal is not the run's set.
    let a = step16b(&g);
    let t = a.token().unwrap();
    tool16b(&g, &[("genes.tsv", b"genes 2")]);
    assert_eq!(a.seal(&t, false), Ok(Sealed::Sealed));
    assert_eq!(step16b(&g).hit(), Ok(Hit::Hit));
    write(&exons, b"exons from elsewhere");
    assert!(matches!(step16b(&g).hit(), Ok(Hit::Miss(_))));
}

#[test]
fn a_seal_reads_staging_only_and_a_missing_required_output_withdraws_all() {
    let g = scratch("staged-req");
    fs::create_dir_all(g.join("S1")).unwrap();
    write(&g.join("S1/in.txt"), b"in 1");
    let out = g.join("S1/out.vcf.gz");
    let side = g.join("S1/side.txt");
    let act = || {
        Action::new("90", "1")
            .genome_dir(Some(&g))
            .input(Kind::Input, "in", None, Some(&g.join("S1/in.txt")), false)
            .output("calls", &out)
            .output_opt("side", &side)
            .stage(Some(".og-stage-90"))
    };
    let st = g.join("S1/.og-stage-90");
    let a = act();
    let t = a.token().unwrap();
    fs::create_dir_all(&st).unwrap();
    write(&st.join("out.vcf.gz"), b"calls 1");
    write(&st.join("side.txt"), b"side 1");
    // An index the tool made itself goes beside the output too.
    write(&st.join("out.vcf.gz.csi"), b"index 1");
    assert_eq!(a.seal(&t, false), Ok(Sealed::Sealed));
    assert_eq!(fs::read(g.join("S1/out.vcf.gz.csi")).unwrap(), b"index 1");
    // The input changed; the tool wrote nothing, and the old calls are still
    // at the final path: the seal reads only staging, so it refuses and
    // withdraws every output with its receipt.
    write(&g.join("S1/in.txt"), b"in 2");
    let a = act();
    let t = a.token().unwrap();
    let Err(Refused(msg)) = a.seal(&t, false) else {
        panic!("a run that wrote no required output must not seal");
    };
    assert!(
        msg.contains("wrote no") && msg.contains("out.vcf.gz"),
        "{msg}"
    );
    for p in [&out, &side] {
        assert!(!p.exists() && !receipt_path(p).exists(), "{}", p.display());
    }
    assert!(!st.exists());
}

#[test]
fn a_required_input_absent_at_the_token_is_seen_there_and_refused_by_hit_and_seal() {
    let g = scratch("absent-required");
    fs::create_dir_all(g.join("S1")).unwrap();
    let a = Action::new("91", "1")
        .genome_dir(Some(&g))
        .input(Kind::Input, "reads", None, Some(&g.join("S1/r1.fq")), false)
        .output("o", &g.join("S1/o.txt"))
        .stage(Some(".og-stage-91"));
    let (t, seen) = a.token_presence().unwrap();
    assert_eq!(seen.first(), Some(&("reads".to_owned(), false)));
    for r in [a.hit().map(|_| ()), a.seal(&t, false).map(|_| ())] {
        let Err(Refused(msg)) = r else {
            panic!("a missing required input must refuse");
        };
        assert!(
            msg.contains("r1.fq") && msg.contains("does not exist"),
            "{msg}"
        );
    }
}

#[test]
fn an_invalid_receipt_beside_an_input_breaks_adoption_and_a_prerequisite_alike() {
    // The same decision, from the same recorded evidence, for both: a
    // receipt beside the alignment that does not record its bytes.
    let g = upgraded_sample("invalid-receipt");
    first_call(&g);
    write(
        &receipt_path(&g.join("S1/a.bam")),
        b"not a receipt of these bytes",
    );
    match step04(&g).seal_now(true) {
        Ok(Sealed::NotAdopted(why)) => {
            assert!(
                why.contains("an input") && why.contains("was changed after"),
                "{why}"
            );
        }
        other => panic!("an input with an invalid receipt adopts nothing: {other:?}"),
    }
    let Err(Refused(msg)) = step07_in(&g, "a.bam").hit() else {
        panic!("a prerequisite resting on it must be refused");
    };
    assert!(
        msg.contains("a.bam") && msg.contains("was changed after"),
        "{msg}"
    );
}

/// A checkout's `assets/` with one shipped file, `par.bed`, and the table that
/// names the bytes the releases without receipts shipped as `par.bed`.
fn shipped(name: &str, now: &[u8], released: &[u8]) -> Dir {
    let assets = scratch(name);
    write(&assets.join("par.bed"), now);
    let before = scratch(&format!("{name}-released"));
    let old = before.join("par.bed");
    write(&old, released);
    write(
        &assets.join(og_cache::upgrade::RELEASED),
        format!(
            "asset\tsha256\treleases\npar.bed\t{}\tv1.0.0,v1.0.1\n",
            digest(&old, None).unwrap().sha256
        )
        .as_bytes(),
    );
    assets
}

/// Step 04 in small, reading the shipped `par.bed` too.
fn step04_shipped(g: &Path, assets: &Path) -> Action {
    step04(g).assets_dir(assets).input(
        Kind::Resource,
        "par",
        None,
        Some(&assets.join("par.bed")),
        false,
    )
}

#[test]
fn a_shipped_file_of_an_earlier_release_leaves_an_old_output_unknown() {
    let g = upgraded_sample("shipped-unknown");
    let out = g.join("S1/S1.vcf.gz");
    let before = fs::read(&out).unwrap();
    let assets = shipped("shipped-unknown-assets", b"par", b"par");
    let act = || step04_shipped(&g, &assets);
    // Twice: the first look records nothing that would answer the second.
    for _ in 0..2 {
        match act().seal_now(true).unwrap() {
            Sealed::Unknown(why) => assert!(why.contains("shipped with OwnGenome"), "{why}"),
            other => panic!("nothing says what the file was: {other:?}"),
        }
        assert!(!receipt_path(&out).exists());
        assert_eq!(fs::read(&out).unwrap(), before);
        assert!(matches!(act().hit(), Ok(Hit::Miss(_))), "never a hit");
    }
    // A run of the step is recorded and verified as any other.
    assert_eq!(act().seal_now(false), Ok(Sealed::Sealed));
    let (hit, _, legacy) = act().hit_detail().unwrap();
    assert_eq!((hit, legacy), (Hit::Hit, false));
    write(&assets.join("par.bed"), b"par of the next release");
    assert!(matches!(act().hit(), Ok(Hit::Miss(_))));
}

#[test]
fn a_shipped_file_no_earlier_release_had_makes_the_step_run() {
    for case in ["other bytes", "no table", "no row", "gone", "an index"] {
        let g = upgraded_sample("shipped-other");
        let assets = shipped("shipped-other-assets", b"par", b"par");
        let table = assets.join(og_cache::upgrade::RELEASED);
        let par = assets.join("par.bed");
        let mut act = step04_shipped(&g, &assets);
        match case {
            // Also when a first run saw these bytes: it came after the
            // checkout was replaced.
            "other bytes" => {
                write(&par, b"par of this release");
                act.token().unwrap();
            }
            "no table" => fs::remove_file(&table).unwrap(),
            "no row" => write(&table, b"asset\tsha256\treleases\n"),
            "an index" => write(&assets.join("par.bed.tbi"), b"index"),
            _ => {
                fs::remove_file(&par).unwrap();
                act = step04(&g).assets_dir(&assets).input(
                    Kind::Resource,
                    "par",
                    None,
                    Some(&par),
                    true,
                );
            }
        }
        match act.seal_now(true).unwrap() {
            Sealed::NotAdopted(why) => assert!(why.contains("Run the step again"), "{case}: {why}"),
            other => panic!("{case}: {other:?}"),
        }
        assert!(!receipt_path(&g.join("S1/S1.vcf.gz")).exists(), "{case}");
    }
}

#[test]
fn a_known_change_decides_over_an_unknown_input() {
    for case in ["bam", "resource", "input receipt", "own receipt"] {
        let g = upgraded_sample("known-first");
        let assets = shipped("known-first-assets", b"par", b"par");
        write(&g.join("table"), b"table");
        // The unknown input is declared before the other resource.
        let act = step04_shipped(&g, &assets).input(
            Kind::Resource,
            "table",
            None,
            Some(&g.join("table")),
            false,
        );
        assert!(
            matches!(act.seal_now(true), Ok(Sealed::Unknown(_))),
            "{case}: the control, with nothing changed"
        );
        let out = g.join("S1/S1.vcf.gz");
        match case {
            "bam" => write(&g.join("S1/a.bam"), b"another bam"),
            "resource" => write(&g.join("table"), b"another table"),
            // A receipt cut short is damage, not a missing record.
            "input receipt" => write(&receipt_path(&g.join("S1/a.bam")), b"{\"step\":\"0"),
            _ => write(&receipt_path(&out), b"{\"step\":\"0"),
        }
        assert!(
            matches!(act.seal_now(true), Ok(Sealed::NotAdopted(_))),
            "{case}: {:?}",
            act.seal_now(true)
        );
    }
}

#[test]
fn nothing_read_through_an_unknown_output_is_verified() {
    let g = upgraded_sample("unknown-upstream");
    let assets = shipped("unknown-upstream-assets", b"par", b"par");
    let out = g.join("S1/S1.vcf.gz");
    assert!(matches!(
        step04_shipped(&g, &assets).seal_now(true),
        Ok(Sealed::Unknown(_))
    ));
    let reader = |with_par: bool| {
        let r = Action::new("05", "1")
            .genome_dir(Some(&g))
            .assets_dir(&assets)
            .input(Kind::Require, "calls", None, Some(&out), false)
            .producer(
                "calls",
                "04",
                "calls",
                1,
                &og_cache::receipt::recipe_hash(1, &[], None),
            )
            .output("table", &g.join("S1/table.tsv"));
        if with_par {
            r.input(
                Kind::Resource,
                "par",
                None,
                Some(&assets.join("par.bed")),
                false,
            )
        } else {
            r
        }
    };
    write(&g.join("S1/table.tsv"), b"rows");
    // A reader that reads the shipped file as well is refused.
    let Err(Refused(why)) = reader(true).token() else {
        panic!("the shipped file cannot vouch for the old calls");
    };
    assert!(
        why.contains("shipped assets cannot verify an old prerequisite"),
        "{why}"
    );
    // One that does not read it is legacy, never verified.
    assert_eq!(reader(false).seal_now(false), Ok(Sealed::Sealed));
    assert_eq!(
        reader(false).hit_detail().map(|(h, _, legacy)| (h, legacy)),
        Ok((Hit::Hit, true))
    );
}

#[test]
fn asset_digests_of_an_earlier_upgrade_record_are_no_evidence() {
    // An earlier og hashed assets/ into the upgrade record at its first look.
    // Such a record still reads, and says nothing about a shipped file.
    let g = upgraded_sample("old-asset-rows");
    let assets = shipped("old-asset-rows-assets", b"par of this release", b"par");
    let key = |rest: &str| {
        let d = scratch("old-asset-rows-key");
        let f = d.join("k");
        write(&f, format!("a/{rest}").as_bytes());
        digest(&f, None).unwrap().sha256[..32].to_owned()
    };
    let now = digest(&assets.join("par.bed"), None).unwrap().sha256;
    step04(&g).token().unwrap();
    let file = g
        .join(og_cache::action::SNAPSHOT)
        .join(og_cache::upgrade::STAMPS);
    let text = fs::read_to_string(&file).unwrap();
    let (_, body) = text.split_once('\n').unwrap();
    let body = format!(
        "{}\tsha256:{now}\n{}\tsha256:{now}\n{body}",
        key(""),
        key("par.bed")
    );
    let d = scratch("old-asset-rows-sum");
    let f = d.join("body");
    write(&f, body.as_bytes());
    let sum = digest(&f, None).unwrap().sha256;
    write(&file, format!("og-stamps-2\t{sum}\n{body}").as_bytes());
    assert!(matches!(
        step04_shipped(&g, &assets).seal_now(true),
        Ok(Sealed::NotAdopted(_))
    ));
    assert_eq!(step04(&g).seal_now(true), Ok(Sealed::Sealed));
}

#[test]
fn a_link_in_place_of_the_staging_folder_or_an_output_publishes_nothing() {
    use std::os::unix::fs::symlink;
    for case in ["folder", "output"] {
        let g = upgraded_sample("staged-link");
        let out = g.join("S1/S1.vcf.gz");
        let elsewhere = scratch("staged-link-elsewhere");
        write(&elsewhere.join("S1.vcf.gz"), b"not this run's");
        write(&elsewhere.join("other"), b"a file of the user");
        let before = fs::read(&out).unwrap();
        let act = step04(&g).stage(Some("stage"));
        let token = act.token().unwrap();
        let stage = g.join("S1/stage");
        if case == "folder" {
            fs::remove_dir_all(&stage).unwrap();
            symlink(&elsewhere, &stage).unwrap();
        } else {
            symlink(elsewhere.join("S1.vcf.gz"), stage.join("S1.vcf.gz")).unwrap();
        }
        let Err(Refused(why)) = act.seal(&token, false) else {
            panic!("{case}: sealed through a link");
        };
        assert!(why.contains("symbolic link"), "{case}: {why}");
        assert_eq!(fs::read(&out).unwrap(), before, "{case}");
        assert!(!receipt_path(&out).exists() && !g.join("S1/other").exists());
        assert!(elsewhere.join("S1.vcf.gz").is_file() && elsewhere.join("other").is_file());
        // A real folder with a real file, as the control.
        let _ = fs::remove_file(&stage);
        let token = act.token().unwrap();
        write(&stage.join("S1.vcf.gz"), b"new calls");
        assert_eq!(act.seal(&token, false), Ok(Sealed::Sealed), "{case}");
        assert_eq!(fs::read(&out).unwrap(), b"new calls", "{case}");
    }
}

#[test]
fn a_folder_the_stamps_saw_is_kept_until_a_file_in_it_changes_comes_or_goes() {
    let g = scratch("folder-kept");
    let cache = g.join("vep_cache");
    fs::create_dir_all(cache.join("homo_sapiens")).unwrap();
    write(&cache.join("homo_sapiens/a.txt"), b"a");
    write(&cache.join("info.txt"), b"info");
    let st = og_cache::upgrade::load_or_record(&g, None)
        .unwrap()
        .unwrap();
    assert!(st.covers(&cache) && st.kept(&cache));
    write(&cache.join("homo_sapiens/new.txt"), b"new");
    assert!(!st.kept(&cache), "a file that came");
    fs::remove_file(cache.join("homo_sapiens/new.txt")).unwrap();
    assert!(st.kept(&cache));
    fs::remove_file(cache.join("info.txt")).unwrap();
    assert!(!st.kept(&cache), "a file that went");
    write(&cache.join("info.txt"), b"info, edited");
    assert!(!st.kept(&cache), "a file that changed");
    let outside = scratch("folder-kept-outside");
    assert!(!st.covers(&outside.join("x.bed")));
}

#[test]
fn identical_replacement_needs_a_prior_digest() {
    for folder in [false, true] {
        for hashed in [false, true] {
            let g = scratch("identical");
            let dir = g.join("tables");
            fs::create_dir(&dir).unwrap();
            let file = dir.join("entry");
            write(&file, b"bytes");
            let out = g.join("result");
            write(&out, b"old");
            let table = if folder { &dir } else { &file };
            let action = Action::new("01", "1")
                .genome_dir(Some(&g))
                .input(Kind::Resource, "table", None, Some(table), false)
                .output("result", &out);
            first_call(&g);
            if hashed {
                action.token().unwrap();
            } else if folder {
                // A digest for the member alone cannot prove the folder.
                Action::new("00", "1")
                    .genome_dir(Some(&g))
                    .input(Kind::Resource, "entry", None, Some(&file), false)
                    .token()
                    .unwrap();
            }
            let copy = g.join("copy");
            fs::copy(&file, &copy).unwrap();
            set_mtime(&copy, mtime(&file));
            fs::rename(copy, file).unwrap();
            let result = action.seal_now(true).unwrap();
            assert_eq!(result == Sealed::Sealed, hashed, "folder={folder}");
            assert_eq!(receipt_path(&out).exists(), hashed);
        }
    }
}

#[test]
fn custom_resources_block_legacy_but_allow_fresh_seals() {
    let g = scratch("custom");
    let dir = scratch("custom-table");
    let table = dir.join("table");
    write(&table, b"first");
    let run = g.join("run");
    fs::create_dir(&run).unwrap();
    let old = run.join("prior");
    let output = run.join("result");
    write(&old, b"old");
    write(&output, b"output");
    let make = |p: &Path| {
        Action::new("01", "1")
            .genome_dir(Some(&g))
            .input(Kind::Resource, "table", None, Some(p), false)
            .output("result", &output)
    };
    let read = |p: &Path| {
        make(p)
            .input(Kind::Require, "prior", None, Some(&old), false)
            .producer(
                "prior",
                "00",
                "prior",
                1,
                &og_cache::receipt::recipe_hash(1, &[], None),
            )
    };
    for resource in [&*dir, &*table] {
        let action = make(resource);
        assert!(matches!(action.seal_now(true), Ok(Sealed::NotAdopted(_))));
        assert!(
            read(resource)
                .token()
                .unwrap_err()
                .0
                .contains("custom resource")
        );
    }
    let action = make(&dir);
    write(&output, b"fresh");
    assert_eq!(action.seal_now(false), Ok(Sealed::Sealed));
    let (hit, _, legacy) = action.hit_detail().unwrap();
    assert_eq!((hit, legacy), (Hit::Hit, false));
    write(&table, b"second");
    assert!(matches!(action.hit(), Ok(Hit::Miss(_))));
}

#[test]
fn a_truncated_upgrade_record_is_damaged() {
    let g = scratch("truncated");
    write(&g.join("item"), b"contents");
    let action = Action::new("01", "1").genome_dir(Some(&g));
    action.token().unwrap();
    let file = g
        .join(og_cache::action::SNAPSHOT)
        .join(og_cache::upgrade::STAMPS);
    let text = fs::read_to_string(&file).unwrap();
    let (partial, _) = text.trim_end().rsplit_once('\n').unwrap();
    write(&file, format!("{partial}\n").as_bytes());
    assert!(action.token().unwrap_err().0.contains("damaged"));
}

/// Edits the receipt beside `output` as JSON.
fn edit_receipt(output: &Path, f: impl Fn(&mut serde_json::Map<String, serde_json::Value>)) {
    let p = receipt_path(output);
    let mut v: serde_json::Value = serde_json::from_str(&fs::read_to_string(&p).unwrap()).unwrap();
    f(v.as_object_mut().unwrap());
    write(&p, v.to_string().as_bytes());
}

/// Step 30 in small: reads the calls of [`step29`] and the same panel.
fn step30(d: &Path) -> Action {
    Action::new("30", "1")
        .input(
            Kind::Require,
            "somatic",
            None,
            Some(&d.join("S1_somatic.vcf.gz")),
            false,
        )
        .producer("somatic", "29", "vcf", 1, &step29_recipe())
        .input(
            Kind::Resource,
            "pon",
            None,
            Some(&d.join("pon.vcf.gz")),
            true,
        )
        .output("report", &d.join("S1_report.tsv"))
}

/// A damaged receipt vouches for nothing: with the panel gone from its
/// lineage, calls made with panel A would pass beside panel B.
#[test]
fn a_receipt_whose_lineage_lost_a_source_is_refused() {
    let d = scratch("damaged-lineage");
    made(&d);
    write(&d.join("pon.vcf.gz"), b"panel A");
    step29(&d, None).seal_now(false).unwrap();
    // Controls: the panel the calls were made with passes, another does not.
    assert!(matches!(step30(&d).hit(), Ok(Hit::Miss(_))));
    write(&d.join("pon.vcf.gz"), b"panel B");
    let Err(Refused(why)) = step30(&d).hit() else {
        panic!("two panels must be refused");
    };
    assert!(why.contains("different pon"), "{why}");
    edit_receipt(&d.join("S1_somatic.vcf.gz"), |o| {
        let gone = o["lineage"].as_object_mut().unwrap().remove("res/pon");
        assert!(gone.is_some());
    });
    assert!(step30(&d).hit().is_err(), "the conflict was hidden");
}

/// With an unreadable legacy mark an adopted result would pass as proven.
#[test]
fn a_receipt_whose_legacy_mark_is_no_boolean_is_refused() {
    for (k, v) in [("legacy", "true"), ("adopted", "yes")] {
        let d = scratch(&format!("damaged-{k}"));
        made(&d);
        step29(&d, None).seal_now(false).unwrap();
        assert!(matches!(step30(&d).hit(), Ok(Hit::Miss(_))), "{k}: control");
        edit_receipt(&d.join("S1_somatic.vcf.gz"), |o| {
            drop(o.insert(k.into(), v.into()))
        });
        assert!(step30(&d).hit().is_err(), "{k}: {v:?} was read as false");
    }
}

/// The record of a task's inputs must be whole: an empty one, or one that
/// lost a file, would pass whatever happened to the files it no longer lists.
#[test]
fn verify_refuses_a_record_that_lost_any_of_its_files() {
    use og_cache::verify::{Failed, cli};
    let d = scratch("verify-damaged");
    let (a, b) = (d.join("a.vcf.gz"), d.join("b.vcf.gz"));
    write(&a, b"a");
    write(&b, b"b");
    let state = d.join(".og-verify");
    let end = || cli(&["--unchanged".to_owned()], &state);
    let args: Vec<String> = [&a, &b]
        .iter()
        .flat_map(|f| [digest(f, None).unwrap().sha256, f.display().to_string()])
        .collect();
    assert_eq!(cli(&args, &state), Ok(()));
    let whole = fs::read_to_string(&state).unwrap();
    let lines: Vec<&str> = whole.split_inclusive('\n').collect();
    assert_eq!(end(), Ok(()), "control: the whole record");
    let refused = |what: &str, text: &str| {
        write(&state, text.as_bytes());
        let Err(Failed::Changed(msg)) = end() else {
            panic!("{what} passed");
        };
        assert!(msg.contains("damaged"), "{what}: {msg}");
    };
    refused("an empty record", "");
    refused(
        "a record cut after a line",
        &lines[..lines.len() - 1].concat(),
    );
    refused("a record without its first line", &lines[1..].concat());
    refused("a record of no file", lines[0]);
    refused("a line twice", &(whole.clone() + lines[lines.len() - 1]));
    refused("a record cut in a line", &whole[..whole.len() - 3]);
    // The whole record still sees a change.
    write(&state, whole.as_bytes());
    write(&b, b"other");
    let Err(Failed::Changed(msg)) = end() else {
        panic!("a changed file passed");
    };
    assert!(msg.contains("changed while"), "{msg}");
}

/// A settled file in `tag`'s folder, and its notes folder with one note.
fn noted(tag: &str) -> (Dir, PathBuf, PathBuf, String, PathBuf) {
    let d = scratch(tag);
    let (f, notes) = (d.join("ref.fa"), d.join("notes"));
    write(&f, b">chr1\nACGT\n");
    fs::create_dir(&notes).unwrap();
    std::thread::sleep(Duration::from_millis(2200));
    let sha = digest(&f, Some(&Memo::with_notes(None, &notes)))
        .unwrap()
        .sha256;
    let mut all = fs::read_dir(&notes).unwrap();
    let note = all.next().expect("a settled file is noted").unwrap().path();
    assert!(all.next().is_none());
    (d, f, notes, sha, note)
}

/// `note` with the digest `sha` and a right checksum: only a forger or og
/// writes this, so a digest that comes back as `sha` came from the note.
fn forge(note: &Path, sha: &str) {
    let text = fs::read_to_string(note).unwrap();
    let body: Vec<&str> = text.split_whitespace().collect();
    let body = body[..body.len() - 2].join(" ") + " " + sha;
    let sum = og_cache::digest::sha256_hex(body.as_bytes());
    write(note, format!("{body} {sum}\n").as_bytes());
}

#[test]
fn a_note_answers_with_no_host_memo_and_only_for_its_file() {
    let (_d, f, notes, sha, note) = noted("notes-use");
    let memo = Memo::with_notes(None, &notes);
    let planted = "0".repeat(64);
    forge(&note, &planted);
    let ask = |p: &Path, m: Option<&Memo>| digest(p, m).unwrap().sha256;
    assert_eq!(ask(&f, Some(&memo)), planted, "the note answers");
    assert_eq!(
        ask(&f, None),
        sha,
        "a call without the notes reads the file"
    );
    // Another path to the same inode is another note.
    let link = f.with_file_name("link.fa");
    std::os::unix::fs::symlink(&f, &link).unwrap();
    assert_eq!(ask(&link, Some(&memo)), sha);
    // The same size and time with other bytes, and the same bytes again.
    let t = mtime(&f);
    write(&f, b">chr1\nTGCA\n");
    set_mtime(&f, t);
    assert_ne!(ask(&f, Some(&memo)), planted);
    assert_ne!(ask(&f, Some(&memo)), sha);
}

#[test]
fn a_damaged_note_is_no_note() {
    let (_d, f, notes, sha, note) = noted("notes-damaged");
    let memo = Memo::with_notes(None, &notes);
    let planted = "0".repeat(64);
    forge(&note, &planted);
    let whole = fs::read(&note).unwrap();
    let again = |what: &str| {
        assert_eq!(digest(&f, Some(&memo)).unwrap().sha256, sha, "{what}");
        // The file was read again and noted again, or the note is a folder.
        if note.is_file() {
            write(&note, &whole);
        }
    };
    for n in 0..whole.len() {
        write(&note, &whole[..n]);
        again(&format!("cut after {n} bytes"));
    }
    for n in 0..whole.len() {
        let mut b = whole.clone();
        b[n] ^= 1;
        write(&note, &b);
        again(&format!("byte {n} changed"));
    }
    write(&note, &[0xff, 0xfe]);
    again("not text");
    fs::remove_file(&note).unwrap();
    std::os::unix::fs::symlink(f.with_file_name("gone"), &note).unwrap();
    again("a dead link");
    fs::remove_file(&note).unwrap();
    fs::create_dir(&note).unwrap();
    again("a folder");
    // Control: the whole note still answers.
    fs::remove_dir(&note).unwrap();
    write(&note, &whole);
    assert_eq!(digest(&f, Some(&memo)).unwrap().sha256, planted);
}

#[test]
fn notes_are_not_taken_of_a_fresh_file_or_in_a_missing_folder() {
    let d = scratch("notes-none");
    let f = d.join("new.vcf");
    write(&f, b"just written");
    let notes = d.join("notes");
    fs::create_dir(&notes).unwrap();
    digest(&f, Some(&Memo::with_notes(None, &notes))).unwrap();
    assert_eq!(fs::read_dir(&notes).unwrap().count(), 0, "changed just now");
    std::thread::sleep(Duration::from_millis(2200));
    let gone = d.join("gone");
    let plain = digest(&f, None).unwrap();
    assert_eq!(
        digest(&f, Some(&Memo::with_notes(None, &gone))).unwrap(),
        plain
    );
    assert!(!gone.exists(), "og makes no notes folder");
}

#[test]
fn notes_beside_a_host_memo_leave_it_as_it_was() {
    let d = scratch("notes-host");
    let (f, notes) = (d.join("ref.fa"), d.join("notes"));
    write(&f, b"reference");
    fs::create_dir(&notes).unwrap();
    std::thread::sleep(Duration::from_millis(2200));
    let one = |dir: &Path| {
        let e = fs::read_dir(dir).unwrap().next().unwrap().unwrap();
        (e.file_name(), fs::read(e.path()).unwrap())
    };
    digest(&f, Some(&Memo::at(d.join("alone")))).unwrap();
    let both = Memo::with_notes(Some(Memo::at(d.join("memo"))), &notes);
    digest(&f, Some(&both)).unwrap();
    // A disk without a real ctime (overlayfs, NFS) keeps no host memo.
    let host = og_cache::digest::ctime_reliable(&f);
    for dir in ["memo", "alone"] {
        assert_eq!(d.join(dir).exists(), host, "{dir}");
    }
    if host {
        assert_eq!(one(&d.join("memo")), one(&d.join("alone")));
    }
    assert_eq!(fs::read_dir(&notes).unwrap().count(), 1);
}

const MIB: usize = 1 << 20;

/// Step 03a in small: a 3 MiB BAM (or `file`), a table and one output, as a
/// step that lets a skip rest on the mark declares it. No memo.
fn step03a(g: &Path, file: &str) -> Action {
    Action::new("03a", "1")
        .genome_dir(Some(g))
        .input(
            Kind::Input,
            "alignment",
            None,
            Some(&g.join("S1").join(file)),
            false,
        )
        .input(Kind::Resource, "table", None, Some(&g.join("table")), false)
        .output("calls", &g.join("S1/S1.vcf.gz"))
        .mark(Some("alignment"))
}

/// The files of [`step03a`], not yet settled.
fn bam_sample(name: &str, file: &str) -> Dir {
    let g = scratch(name);
    fs::create_dir_all(g.join("S1")).unwrap();
    write(&g.join("S1").join(file), &vec![7; 3 * MIB]);
    write(&g.join("table"), b"table");
    write(&g.join("S1/S1.vcf.gz"), b"calls");
    g
}

/// Past the time in which a changed file is not trusted.
fn settle() {
    std::thread::sleep(Duration::from_millis(2300));
}

/// Writes one byte at `at` of `p` and puts its modification time back.
fn edit(p: &Path, at: u64) {
    use std::os::unix::fs::FileExt;
    let t = mtime(p);
    let f = File::options().write(true).open(p).unwrap();
    f.write_all_at(b"X", at).unwrap();
    drop(f);
    set_mtime(p, t);
}

fn marked(a: &Action) -> (Hit, Vec<String>) {
    let (hit, _, _, by) = a.skip().unwrap();
    (hit, by)
}

fn is_miss(h: &Hit) -> bool {
    matches!(h, Hit::Miss(_))
}

#[test]
fn a_skip_without_a_memo_rests_on_the_mark_and_nothing_else_does() {
    let g = bam_sample("mark-skip", "a.bam");
    settle();
    let act = || step03a(&g, "a.bam");
    let whole = act().token().unwrap();
    assert_eq!(act().seal_now(false), Ok(Sealed::Sealed));
    assert_eq!(marked(&act()), (Hit::Hit, vec!["alignment".to_owned()]));
    // The answer is told apart from a whole look, and no seal takes it.
    let (_, quick, _, _) = act().skip().unwrap();
    assert_ne!(quick, whole);
    assert!(matches!(act().seal(&quick, false), Err(Refused(_))));
    assert_eq!(act().token(), Ok(whole.clone()));
    assert_eq!(act().seal_now(false), Ok(Sealed::Sealed));

    // The limit: an edit between the ends, with size and time put back.
    edit(&g.join("S1/a.bam"), 3 * MIB as u64 / 2);
    assert_eq!(marked(&act()), (Hit::Hit, vec!["alignment".to_owned()]));
    // Whatever is not such a skip reads the file and sees it.
    assert!(is_miss(&act().hit().unwrap()));
    assert!(is_miss(&step03a(&g, "a.bam").mark(None).skip().unwrap().0));
    assert_ne!(act().token().unwrap(), whole);
    assert!(matches!(act().seal(&whole, false), Err(Refused(_))));
}

#[test]
fn another_size_time_first_or_last_mib_reads_the_whole_file() {
    let cases = ["size", "first", "last", "time", "other table"];
    let gs: Vec<Dir> = cases
        .iter()
        .map(|c| bam_sample(&format!("mark-{}", c.replace(' ', "-")), "a.bam"))
        .collect();
    settle();
    for (case, g) in cases.iter().zip(&gs) {
        let act = || step03a(g, "a.bam");
        assert_eq!(act().seal_now(false), Ok(Sealed::Sealed));
        assert_eq!(marked(&act()).1.len(), 1, "{case}: the control");
        let bam = g.join("S1/a.bam");
        match *case {
            "size" => {
                let t = mtime(&bam);
                let mut body = fs::read(&bam).unwrap();
                body.insert(MIB, 7);
                write(&bam, &body);
                set_mtime(&bam, t);
            }
            "first" => edit(&bam, MIB as u64 - 1),
            "last" => edit(&bam, 2 * MIB as u64),
            "time" => set_mtime(&bam, mtime(&bam) - Duration::from_nanos(1000)),
            _ => write(&g.join("table"), b"tablf"),
        }
        let (hit, by) = marked(&act());
        if *case == "time" {
            // The same bytes, copied with a new time: read, and still a hit.
            assert_eq!((hit, by), (Hit::Hit, vec![]), "{case}");
        } else {
            assert!(is_miss(&hit), "{case}");
        }
    }
}

#[test]
fn where_the_memo_works_no_mark_is_recorded_or_used() {
    let g = bam_sample("mark-memo", "a.bam");
    if !og_cache::digest::ctime_reliable(&g.join("S1/a.bam")) {
        eprintln!("SKIP: this disk has no real ctime (overlayfs, NFS), so no memo works here");
        return;
    }
    settle();
    let out = g.join("S1/S1.vcf.gz");
    let kept = || step03a(&g, "a.bam").memo(Some(Memo::at(g.join("memo"))));
    assert_eq!(kept().seal_now(false), Ok(Sealed::Sealed));
    assert!(
        og_cache::Receipt::read(&out)
            .unwrap()
            .unwrap()
            .marks
            .is_empty()
    );
    assert_eq!(marked(&kept()), (Hit::Hit, vec![]));
    // A receipt with a mark, from a run without the memo.
    assert_eq!(step03a(&g, "a.bam").seal_now(false), Ok(Sealed::Sealed));
    assert_eq!(
        og_cache::Receipt::read(&out).unwrap().unwrap().marks.len(),
        1
    );
    assert_eq!(marked(&kept()), (Hit::Hit, vec![]));
    edit(&g.join("S1/a.bam"), 3 * MIB as u64 / 2);
    assert!(is_miss(&marked(&kept()).0));
}

/// `OG_CACHE_DIR` can name a folder that nobody can write. No digest is kept
/// there, so the skip rests on the mark, as on a disk without a memo.
#[test]
fn a_memo_that_cannot_be_written_keeps_nothing() {
    let g = bam_sample("mark-memo-blocked", "a.bam");
    let bam = g.join("S1/a.bam");
    // Nobody can make a folder below a file, not even root.
    write(&g.join("file"), b"");
    let blocked = || Memo::at(g.join("file/memo"));
    assert!(!blocked().keeps(&bam));
    assert_eq!(
        Memo::at(g.join("memo")).keeps(&bam),
        og_cache::digest::ctime_reliable(&bam)
    );
    settle();
    let act = || step03a(&g, "a.bam").memo(Some(blocked()));
    assert_eq!(act().seal_now(false), Ok(Sealed::Sealed));
    assert_eq!(marked(&act()), (Hit::Hit, vec!["alignment".to_owned()]));
}

#[test]
fn only_a_settled_bam_or_cram_input_of_a_plain_run_has_a_mark() {
    let fresh = bam_sample("mark-fresh", "a.bam");
    assert_eq!(step03a(&fresh, "a.bam").seal_now(false), Ok(Sealed::Sealed));
    let files = ["a.cram", "A.BAM", "a.vcf.gz", "a.bam.txt"];
    let gs: Vec<Dir> = files
        .iter()
        .map(|f| bam_sample(&format!("mark-{f}"), f))
        .collect();
    let required = bam_sample("mark-required", "a.bam");
    let resumed = bam_sample("mark-resumed", "a.bam");
    settle();
    // Sealed while it was new: no mark, so each skip reads it.
    assert_eq!(marked(&step03a(&fresh, "a.bam")), (Hit::Hit, vec![]));
    for (f, g) in files.iter().zip(&gs) {
        assert_eq!(step03a(g, f).seal_now(false), Ok(Sealed::Sealed));
        let want = usize::from(f.ends_with("cram") || f.ends_with("BAM"));
        let (hit, by) = marked(&step03a(g, f));
        assert_eq!((hit, by.len()), (Hit::Hit, want), "{f}");
    }

    // A run that reads another step's output.
    let calls = required.join("S1/S1.vcf.gz");
    let table = required.join("S1/table.tsv");
    write(&table, b"rows");
    assert_eq!(
        step03a(&required, "a.bam").seal_now(false),
        Ok(Sealed::Sealed)
    );
    let recipe = og_cache::receipt::recipe_hash(1, &[], None);
    let reader = || {
        Action::new("05", "1")
            .genome_dir(Some(&required))
            .input(
                Kind::Input,
                "alignment",
                None,
                Some(&required.join("S1/a.bam")),
                false,
            )
            .input(Kind::Require, "calls", None, Some(&calls), false)
            .producer("calls", "03a", "calls", 1, &recipe)
            .output("table", &table)
            .mark(Some("alignment"))
    };
    assert_eq!(reader().seal_now(false), Ok(Sealed::Sealed));
    assert_eq!(marked(&reader()), (Hit::Hit, vec![]));

    // A run that resumes a workspace.
    let ws = resumed.join("S1/ws");
    write(&ws, b"workspace");
    let configure = step03a(&resumed, "a.bam").output("workspace", &ws);
    assert_eq!(configure.seal_now(false), Ok(Sealed::Sealed));
    assert_eq!(marked(&configure).1.len(), 1);
    assert_eq!(marked(&configure.clone().continues(Some(&ws))).1.len(), 0);
}

#[test]
fn a_file_known_by_its_mark_enters_no_upgrade_snapshot() {
    let g = bam_sample("mark-snapshot", "a.bam");
    settle();
    let act = || step03a(&g, "a.bam");
    assert_eq!(act().seal_now(false), Ok(Sealed::Sealed));
    let d = g.join("S1").join(og_cache::action::SNAPSHOT);
    let held = || og_cache::action::read_snapshot(&g.join("S1")).unwrap();
    assert!(held().contains_key("alignment"), "the control");
    fs::remove_dir_all(&d).unwrap();
    assert_eq!(marked(&act()).1.len(), 1);
    assert!(!held().contains_key("alignment"));
}

/// Step 91 in small: one input, calls, and a staging folder.
fn step91(g: &Path, out: &str) -> Action {
    Action::new("91", "1")
        .genome_dir(Some(g))
        .input(Kind::Input, "in", None, Some(&g.join("S1/in.txt")), false)
        .output("calls", &g.join("S1").join(out))
        .stage(Some(".og-stage-91"))
}

/// A genome folder for [`step91`], with the path its token will create.
fn sample91(name: &str) -> (Dir, PathBuf) {
    let g = scratch(name);
    let st = g.join("S1/.og-stage-91");
    fs::create_dir_all(g.join("S1")).unwrap();
    write(&g.join("S1/in.txt"), b"in 1");
    (g, st)
}

/// The seal of a run on a new input that wrote `files` into staging.
fn run91(g: &Path, out: &str, files: &[(&str, &[u8])]) -> Result<Sealed, Refused> {
    write(&g.join("S1/in.txt"), format!("for {files:?}").as_bytes());
    let st = g.join("S1/.og-stage-91");
    let run = step91(g, out);
    let token = run.token()?;
    for (name, body) in files {
        write(&st.join(name), body);
    }
    run.seal(&token, false)
}

#[test]
fn an_index_of_the_earlier_output_never_stays_beside_the_new_one() {
    let (g, _) = sample91("old-index");
    let s = g.join("S1");
    let calls = "c.vcf.gz";
    run91(
        &g,
        calls,
        &[(calls, b"calls 1"), ("c.vcf.gz.csi", b"index 1")],
    )
    .unwrap();
    assert_eq!(fs::read(s.join("c.vcf.gz.csi")).unwrap(), b"index 1");
    // An index another tool made since, with a receipt, under each name.
    write(&s.join("c.vcf.gz.tbi"), b"index 1");
    write(&s.join("c.vcf.gz.tbi.ogkey"), b"receipt");
    write(&s.join("c.vcf.csi"), b"index 1");
    // The next run writes only the calls.
    run91(&g, calls, &[(calls, b"calls 2")]).unwrap();
    assert_eq!(fs::read(s.join(calls)).unwrap(), b"calls 2");
    let old = [
        "c.vcf.gz.csi",
        "c.vcf.gz.tbi",
        "c.vcf.gz.tbi.ogkey",
        "c.vcf.csi",
    ];
    for f in old {
        assert!(!s.join(f).exists(), "{f} is of the calls before");
    }
    assert_eq!(step91(&g, calls).hit(), Ok(Hit::Hit));
    // A run that writes one keeps its own.
    run91(
        &g,
        calls,
        &[(calls, b"calls 3"), ("c.vcf.gz.csi", b"index 3")],
    )
    .unwrap();
    assert_eq!(fs::read(s.join("c.vcf.gz.csi")).unwrap(), b"index 3");
    // A run that wrote no calls withdraws them with their index.
    assert!(run91(&g, calls, &[]).is_err());
    assert!(!s.join(calls).exists() && !s.join("c.vcf.gz.csi").exists());
}

#[test]
fn a_seal_leaves_an_index_that_is_of_another_file() {
    let (g, _) = sample91("shared-index");
    let s = g.join("S1");
    // `.bai` is of the BAM, never of the CRAM; one dictionary serves both
    // FASTA files while the other one is there.
    for (out, index, other) in [
        ("a.cram", "a.bai", "a.bam"),
        ("r.fa", "r.dict", "r.fasta"),
        ("c.bam", "c.csi", "c.bcf"),
    ] {
        write(&s.join(index), b"index");
        write(&s.join(other), b"data");
        run91(&g, out, &[(out, b"new")]).unwrap();
        assert!(s.join(index).exists(), "{index} is of {other}");
    }
    // With no other file, the dictionary is of the output.
    fs::remove_file(s.join("r.fasta")).unwrap();
    run91(&g, "r.fa", &[("r.fa", b"newer")]).unwrap();
    assert!(!s.join("r.dict").exists());
    // An index that is an output of its own follows its own rule.
    write(&s.join("d.bam"), b"old");
    let act = || step91(&g, "d.bam").output_opt("index", &s.join("d.bam.bai"));
    let t = act().token().unwrap();
    let st = s.join(".og-stage-91");
    fs::create_dir_all(&st).unwrap();
    write(&st.join("d.bam"), b"new");
    write(&st.join("d.bam.bai"), b"index of new");
    assert_eq!(act().seal(&t, false), Ok(Sealed::Sealed));
    assert_eq!(act().hit(), Ok(Hit::Hit));
}

#[test]
fn a_link_in_the_staging_folder_is_refused_and_the_earlier_output_stays() {
    use std::os::unix::fs::symlink;
    let (g, st) = sample91("staged-symlink");
    let s = g.join("S1");
    run91(&g, "result", &[("result", b"earlier")]).unwrap();
    // Readable in staging as ../source, and broken once it is moved.
    write(&s.join("source"), b"source");
    let refused = |name: &str, to: &Path| {
        let token = step91(&g, "result").token().unwrap();
        if name != "result" {
            write(&st.join("result"), b"new");
        }
        symlink(to, st.join(name)).unwrap();
        let got = step91(&g, "result").seal(&token, false);
        let Err(Refused(msg)) = got else {
            panic!("{name} -> {}: {got:?}", to.display());
        };
        assert!(msg.contains("symbolic link"), "{msg}");
        assert_eq!(fs::read(s.join("result")).unwrap(), b"earlier");
        assert!(receipt_path(&s.join("result")).exists());
        assert!(!st.exists(), "the staging folder is gone");
    };
    refused("result", Path::new("../source"));
    refused("result", &s.join("source"));
    // One beside the output would be published just as broken.
    refused("result.csi", Path::new("../source"));
    // A link in place of the staging folder: nothing behind it is touched.
    let behind = g.join("behind");
    fs::create_dir_all(&behind).unwrap();
    write(&behind.join("result"), b"not this run's");
    let token = step91(&g, "result").token().unwrap();
    fs::remove_dir_all(&st).unwrap();
    symlink(&behind, &st).unwrap();
    assert!(step91(&g, "result").seal(&token, false).is_err());
    assert_eq!(fs::read(behind.join("result")).unwrap(), b"not this run's");
    assert_eq!(fs::read(s.join("result")).unwrap(), b"earlier");
}

#[test]
fn a_link_inside_a_staged_folder_is_published_only_when_it_still_leads_there() {
    use std::os::unix::fs::symlink;
    let (g, st) = sample91("staged-folder-link");
    let s = g.join("S1");
    write(&s.join("source"), b"source");
    let seal = |to: &Path| {
        let token = step91(&g, "set").token()?;
        fs::create_dir_all(st.join("set/sub")).unwrap();
        write(&st.join("set/data"), b"data");
        symlink(to, st.join("set/sub/link")).unwrap();
        step91(&g, "set").seal(&token, false)
    };
    // An alias outside staging that leads into it.
    symlink(st.join("set/data"), s.join("alias")).unwrap();
    // Out of the folder, by the staging folder's own name, through the alias,
    // to a file elsewhere, and to nothing.
    for to in [
        Path::new("../../../source"),
        Path::new("../../../.og-stage-91/set/data"),
        &st.join("set/data"),
        &s.join("alias"),
        Path::new("../../../alias"),
        &s.join("source"),
        Path::new("../gone"),
    ] {
        assert!(matches!(seal(to), Err(Refused(_))), "{}", to.display());
        assert!(!s.join("set").exists());
    }
    for to in ["../data", "../../set/data", "../sub/../data"] {
        assert_eq!(seal(Path::new(to)), Ok(Sealed::Sealed), "{to}");
        assert_eq!(fs::read(s.join("set/sub/link")).unwrap(), b"data");
        assert_eq!(step91(&g, "set").hit(), Ok(Hit::Hit));
    }
}

#[test]
fn a_staging_folder_that_cannot_be_listed_is_not_taken_for_an_empty_one() {
    if is_root() {
        eprintln!("skip: root ignores a mode without read");
        return;
    }
    let (g, st) = sample91("staged-unlisted");
    let token = step91(&g, "c.vcf.gz").token().unwrap();
    write(&st.join("c.vcf.gz"), b"calls");
    write(&st.join("c.vcf.gz.csi"), b"index");
    chmod(&st, 0o311);
    let got = step91(&g, "c.vcf.gz").seal(&token, false);
    chmod(&st, 0o755);
    let Err(Refused(msg)) = got else {
        panic!("the index would be lost without a word: {got:?}");
    };
    assert!(msg.contains("cannot read"), "{msg}");
}

#[test]
fn a_folder_with_a_slash_at_its_end_is_the_same_output() {
    use std::os::unix::fs::symlink;
    assert_eq!(receipt_path(Path::new("a/set/")), Path::new("a/set.ogkey"));
    assert_eq!(receipt_path(Path::new("a/set/.")), Path::new("a/set.ogkey"));
    assert_eq!(receipt_path(Path::new("a/set")), Path::new("a/set.ogkey"));
    let g = scratch("slash");
    let old = g.join("S1/set");
    fs::create_dir_all(&old).unwrap();
    write(&g.join("S1/in.txt"), b"in");
    write(&old.join("data"), b"data");
    assert_eq!(step91(&g, "set/").seal_now(true), Ok(Sealed::Sealed));
    for out in ["set/", "set"] {
        assert_eq!(step91(&g, out).hit(), Ok(Hit::Hit), "{out}");
    }
    // The output became a link to a folder elsewhere: the next run replaces
    // the link, and what it leads to stays.
    let elsewhere = g.join("elsewhere");
    fs::rename(&old, &elsewhere).unwrap();
    symlink(&elsewhere, &old).unwrap();
    let st = g.join("S1/.og-stage-91");
    let token = step91(&g, "set/").token().unwrap();
    fs::create_dir_all(st.join("set")).unwrap();
    write(&st.join("set/data"), b"new");
    assert_eq!(step91(&g, "set/").seal(&token, false), Ok(Sealed::Sealed));
    assert_eq!(fs::read(old.join("data")).unwrap(), b"new");
    assert_eq!(fs::read(elsewhere.join("data")).unwrap(), b"data");
}

#[test]
fn two_outputs_with_one_role_or_one_file_are_refused_before_anything_is_published() {
    let (g, st) = sample91("twice");
    fs::create_dir(&st).unwrap();
    let s = g.join("S1");
    write(&s.join("a"), b"earlier");
    write(&st.join("a"), b"a");
    write(&st.join("b"), b"b");
    std::os::unix::fs::symlink(&s, g.join("linked")).unwrap();
    for act in [
        step91(&g, "a").output("calls", &s.join("b")),
        step91(&g, "a").output_opt("calls", &s.join("b")),
        step91(&g, "a").output("other", &s.join("a")),
        step91(&g, "a").output("other", &s.join("a/")),
        step91(&g, "a").output("other", &s.join("./a")),
        step91(&g, "a").output("other", &g.join("linked/a")),
    ] {
        for r in [act.token().map(|_| ()), act.hit().map(|_| ())] {
            let Err(Refused(msg)) = r else {
                panic!("two outputs passed for one")
            };
            assert!(msg.contains("two outputs share"), "{msg}");
        }
        assert!(act.seal("any", false).is_err());
        assert_eq!(fs::read(s.join("a")).unwrap(), b"earlier");
    }
}

/// Step 04 with an optional panel at `pon`.
fn step04_pon(g: &Path, pon: &Path) -> Action {
    step04(g).input(Kind::Resource, "pon", None, Some(pon), true)
}

#[test]
fn a_file_in_a_folder_the_stamps_could_not_read_is_never_one_that_was_not_there() {
    if is_root() {
        eprintln!("skip: root reads every folder");
        return;
    }
    // Not searchable, not listable, neither: the folder of the file, one
    // above it, and the downloads folder itself.
    for (n, mode, at, folder) in [
        (0, 0o600, "panels/pon.vcf.gz", "panels"),
        (1, 0o300, "panels/pon.vcf.gz", "panels"),
        (2, 0o000, "panels/pon.vcf.gz", "panels"),
        (3, 0o000, "panels/deep/pon.vcf.gz", "panels"),
        (4, 0o000, "../unread-dl-4/pon.vcf.gz", "../unread-dl-4"),
        (5, 0o000, "../unread-dl-5/x/pon.vcf.gz", "../unread-dl-5"),
    ] {
        let root = scratch(&format!("unread-{n}"));
        let g = root.join("g");
        fs::create_dir_all(g.join("S1")).unwrap();
        write(&g.join("S1/a.bam"), b"bam A");
        write(&g.join("S1/S1.vcf.gz"), b"calls with the panel");
        let (pon, folder) = match at.strip_prefix("../") {
            Some(rest) => (root.join(rest), root.join(&folder[3..])),
            None => (g.join(at), g.join(folder)),
        };
        fs::create_dir_all(pon.parent().unwrap()).unwrap();
        write(&pon, b"panel");
        let downloads = root.join(format!("unread-dl-{n}"));
        let act = || step04_pon(&g, &pon).downloads_dir(Some(&downloads));
        chmod(&folder, mode);
        // Any first call takes the stamps; another step's keeps running.
        let first = Action::new("00", "1")
            .genome_dir(Some(&g))
            .downloads_dir(Some(&downloads))
            .input(Kind::Input, "bam", None, Some(&g.join("S1/a.bam")), false)
            .output("o", &g.join("o.txt"))
            .hit();
        chmod(&folder, 0o755);
        assert!(matches!(first, Ok(Hit::Miss(_))), "{n}: {first:?}");
        // The panel is gone now: the calls were made with it.
        fs::remove_file(&pon).unwrap();
        let got = act().seal_now(true);
        let Ok(Sealed::Unknown(why)) = got else {
            panic!("{n}: calls made with a panel adopted as made without: {got:?}");
        };
        assert!(why.contains("has no record"), "{n}: {why}");
        // A run without that panel does not rest on the folder.
        let got = step04(&g).downloads_dir(Some(&downloads)).seal_now(true);
        assert_eq!(got, Ok(Sealed::Sealed), "{n}");
    }
}

#[test]
fn a_file_seen_only_through_a_second_link_is_never_one_that_was_not_there() {
    use std::os::unix::fs::symlink;
    let g = upgraded_sample("alias");
    fs::create_dir_all(g.join("one")).unwrap();
    write(&g.join("one/pon.vcf.gz"), b"panel");
    symlink("one", g.join("two")).unwrap();
    first_call(&g);
    fs::remove_file(g.join("one/pon.vcf.gz")).unwrap();
    // The walk lists the folder by one of the two paths, whichever it meets
    // first: the panel is gone by both.
    for dir in ["one", "two"] {
        let got = step04_pon(&g, &g.join(dir).join("pon.vcf.gz")).seal_now(true);
        let kept = matches!(got, Ok(Sealed::NotAdopted(_) | Sealed::Unknown(_)));
        assert!(kept, "{dir}: {got:?}");
    }
    // A link that leads nowhere, or to itself, stops no step.
    let g = upgraded_sample("loop-link");
    symlink("gone", g.join("dangling")).unwrap();
    symlink("itself", g.join("itself")).unwrap();
    symlink("..", g.join("S1/up")).unwrap();
    first_call(&g);
    assert_eq!(step04(&g).seal_now(true), Ok(Sealed::Sealed));
}

/// Every call refuses `act`, by a message with `want`, and `kept` stay.
fn refused_and_kept(what: &str, act: &Action, want: &str, kept: &[&Path]) {
    let calls = [
        ("token", act.token().err()),
        ("hit", act.hit().err()),
        ("seal", act.seal("any", false).err()),
        ("adopt", act.seal("any", true).err()),
    ];
    for (call, r) in calls {
        let Some(Refused(msg)) = r else {
            panic!("{what}: {call} went on");
        };
        assert!(msg.contains(want), "{what}: {call}: {msg}");
        for p in kept {
            assert!(p.exists(), "{what}: {call} removed {}", p.display());
        }
    }
}

#[test]
fn an_output_with_no_name_of_its_own_is_refused() {
    // The token alone: no code may ever get as far as publishing these.
    let up = "has \"..\" in its path";
    for (p, want) in [
        ("/", "no name of its own"),
        (".", "no name of its own"),
        ("", "no name of its own"),
        ("..", up),
        ("a/..", up),
        ("../foo", up),
        ("a/../b", up),
        ("a/../../b", up),
    ] {
        let Err(Refused(msg)) = Action::new("91", "1").output("o", Path::new(p)).token() else {
            panic!("{p:?} passed for an output");
        };
        assert!(msg.contains(want), "{p:?}: {msg}");
    }
}

#[test]
fn a_genome_dir_with_dots_in_it_still_works() {
    let root = scratch("genome-dots");
    fs::create_dir_all(root.join("hop")).unwrap();
    fs::create_dir_all(root.join("genome/S1")).unwrap();
    write(&root.join("genome/S1/in.txt"), b"in 1");
    // `..` after a link is the folder above what the link leads to.
    std::os::unix::fs::symlink("genome/S1", root.join("into")).unwrap();
    for (n, g) in ["hop/../genome", "into/.."].into_iter().enumerate() {
        let g = root.join(g);
        let out = format!("calls{n}");
        assert_eq!(run91(&g, &out, &[(&out, b"calls")]), Ok(Sealed::Sealed));
        assert_eq!(step91(&g, &out).hit(), Ok(Hit::Hit));
        assert_eq!(
            fs::read(root.join("genome/S1").join(&out)).unwrap(),
            b"calls"
        );
        // Only GENOME_DIR itself may have them, and it is no output.
        let more = |p: &Path| step91(&g, &out).output("more", p).token();
        for (p, want) in [("../x", "\"..\""), ("S1/../x", "\"..\""), ("", "no name")] {
            let Err(Refused(msg)) = more(&g.join(p)) else {
                panic!("{p:?} passed for an output");
            };
            assert!(msg.contains(want), "{p:?}: {msg}");
        }
    }
}

#[test]
fn a_seal_never_removes_the_folder_above_its_staging_folder() {
    let root = scratch("above");
    let s = root.join("g/S1");
    let st = s.join("run/.st");
    fs::create_dir_all(&st).unwrap();
    let (above, beside, staged) = (root.join("witness"), s.join("witness"), st.join("x"));
    for p in [&above, &beside, &staged] {
        write(p, b"witness");
    }
    let act = Action::new("91", "1")
        .output("workspace", &s.join("run/.."))
        .stage(Some(".st"));
    // First as a step calls it: a token, then the seal.
    let _ = act.token().map(|t| act.seal(&t, false));
    assert!(beside.exists(), "the seal removed the folder above");
    refused_and_kept("..", &act, "\"..\"", &[&above, &beside, &staged]);
}

#[test]
fn an_output_that_holds_staging_another_output_or_an_input_is_refused() {
    use std::os::unix::fs::symlink;
    let root = scratch("holds");
    let g = root.join("g");
    let s = g.join("S1");
    fs::create_dir_all(s.join("sub/.st")).unwrap();
    fs::create_dir_all(g.join(".st/S1")).unwrap();
    symlink("S1", g.join("link")).unwrap();
    symlink(s.join("sub"), root.join("far")).unwrap();
    let (witness, input, staged) = (s.join("witness"), s.join("in.txt"), s.join("sub/.st/x"));
    for p in [&witness, &input, &staged, &g.join(".st/S1/new")] {
        write(p, b"witness");
    }
    let act = |a: &Path, b: &Path| {
        Action::new("91", "1")
            .output("a", a)
            .output("b", b)
            .genome_dir(Some(&root.join("far/..")))
            .stage(Some(".st"))
    };
    let kept: &[&Path] = &[&witness, &input, &staged];
    let first = act(&g.join("S1"), &s.join("sub/x"));
    let _ = first.token().map(|t| first.seal(&t, false));
    assert!(
        witness.exists(),
        "the seal removed the other output's folder"
    );
    let far = root.join("far/x");
    let up = root.join("far/../sub/x");
    for (what, act) in [
        ("inside", act(&g.join("S1"), &s.join("sub/x"))),
        ("the other order", act(&s.join("sub/x"), &g.join("S1"))),
        (
            "a link to the folder",
            act(&g.join("S1"), &g.join("link/sub/x")),
        ),
        ("a link into it", act(&g.join("S1"), &far)),
        ("a GENOME_DIR with a link and dots", act(&g.join("S1"), &up)),
        (
            "the link itself",
            act(&g.join("link"), &g.join("link/sub/x")),
        ),
        ("staging itself", act(&s.join("sub/.st"), &s.join("sub/x"))),
    ] {
        refused_and_kept(what, &act, "would remove", kept);
    }
    let one = || {
        Action::new("91", "1")
            .output("a", &g.join("S1"))
            .stage(Some(".st"))
    };
    let reads = |p: &Path| one().input(Kind::Input, "in", None, Some(p), true);
    symlink(&input, root.join("in-link")).unwrap();
    for (what, act) in [
        ("an input", reads(&input)),
        ("a linked input", reads(&root.join("in-link"))),
        ("an absent input", reads(&s.join("none.txt"))),
        ("a workspace", one().continues(Some(&input))),
    ] {
        refused_and_kept(what, &act, "would remove", kept);
    }
    // Neighbours whose names start alike, an output below a link, and an
    // input the run rewrites, go on.
    let fine = act(&s.join("sub"), &s.join("sub.txt"));
    assert!(fine.token().is_ok());
    fs::remove_dir_all(s.join(".st")).unwrap();
    fs::remove_dir_all(s.join("sub/.st")).unwrap();
    assert!(act(&far, &s.join("y")).token().is_ok());
    let rewrites = Action::new("91", "1")
        .input(Kind::Input, "in", None, Some(&input), false)
        .output("a", &input);
    assert!(rewrites.token().is_ok());
}

#[test]
fn an_index_output_written_another_way_is_still_the_runs_own() {
    let (g, st) = sample91("index-spelling");
    let s = g.join("S1");
    std::os::unix::fs::symlink("S1", g.join("linked")).unwrap();
    // The index comes first, so the calls are published after it.
    let act = Action::new("91", "1")
        .input(Kind::Input, "in", None, Some(&s.join("in.txt")), false)
        .output("index", &g.join("linked/c.vcf.gz.csi"))
        .output("calls", &s.join("c.vcf.gz"))
        .stage(Some(".og-stage-91"));
    let token = act.token().unwrap();
    write(&st.join("c.vcf.gz"), b"calls");
    write(&st.join("c.vcf.gz.csi"), b"index");
    assert_eq!(act.seal(&token, false), Ok(Sealed::Sealed));
    assert_eq!(fs::read(s.join("c.vcf.gz.csi")).unwrap(), b"index");
    assert_eq!(act.hit(), Ok(Hit::Hit));
}

#[test]
fn a_staged_link_to_what_the_seal_replaces_is_refused() {
    // The receipt would hold the digest of the bytes before.
    let (g, st) = sample91("link-to-replaced");
    let s = g.join("S1");
    run91(&g, "calls", &[("calls", b"calls 1")]).unwrap();
    let act = step91(&g, "calls").output("set", &s.join("set"));
    let token = act.token().unwrap();
    fs::create_dir_all(st.join("set")).unwrap();
    write(&st.join("calls"), b"calls 2");
    std::os::unix::fs::symlink(s.join("calls"), st.join("set/link")).unwrap();
    let got = act.seal(&token, false);
    assert!(
        matches!(got, Err(Refused(_))),
        "{got:?}, then {:?}",
        act.hit()
    );
    assert_eq!(fs::read(s.join("calls")).unwrap(), b"calls 1");
    assert_eq!(step91(&g, "calls").hit(), Ok(Hit::Hit));
}

#[test]
fn out_and_dot_slash_out_are_one_output() {
    let act = Action::new("91", "1")
        .output("a", Path::new("no-such-out"))
        .output("b", Path::new("./no-such-out"));
    let Err(Refused(msg)) = act.token() else {
        panic!("one file passed for two outputs");
    };
    assert!(msg.contains("two outputs share"), "{msg}");
}
#[test]
fn legacy_receipts_from_before_asset_provenance_require_a_fresh_run() {
    let g = scratch("old-policy");
    let out = g.join("output");
    write(&out, b"old");
    let run = Action::new("01", "1").output("result", &out);
    assert_eq!(run.seal_now(true), Ok(Sealed::Sealed));
    assert_eq!(run.hit(), Ok(Hit::Hit));
    let receipt = receipt_path(&out);
    let mut body: serde_json::Value = serde_json::from_slice(&fs::read(&receipt).unwrap()).unwrap();
    body.as_object_mut()
        .unwrap()
        .remove("legacy_policy")
        .unwrap();
    fs::write(&receipt, body.to_string()).unwrap();
    assert!(matches!(run.hit(), Ok(Hit::Miss(_))));
    assert!(matches!(run.seal_now(true), Ok(Sealed::NotAdopted(_))));
    write(&out, b"fresh");
    run.seal_now(false).unwrap();
    assert_eq!(run.hit(), Ok(Hit::Hit));
    assert!(!run.hit_detail().unwrap().2);
}

#[test]
fn unrecorded_assets_cannot_vouch_for_a_receiptless_prerequisite() {
    let g = scratch("unproven-prerequisite");
    let assets = scratch("unproven-checkout");
    let res = assets.join("SENTINEL");
    let prior = g.join("run/prior");
    fs::create_dir(g.join("run")).unwrap();
    write(&prior, b"old");
    write(&res, b"new");
    let reader = Action::new("01", "1")
        .genome_dir(Some(&g))
        .assets_dir(&assets)
        .input(Kind::Resource, "table", None, Some(&res), false)
        .input(Kind::Require, "prior", None, Some(&prior), false)
        .producer("prior", "00", "prior", 1, &r36(1));
    assert_eq!(
        reader.token().unwrap_err().0,
        "ERROR: shipped assets cannot verify an old prerequisite. Run the prerequisite step again."
    );
    let run = Action::new("00", "1")
        .genome_dir(Some(&g))
        .assets_dir(&assets)
        .input(Kind::Resource, "table", None, Some(&res), false)
        .output("prior", &prior);
    write(&prior, b"fresh");
    run.seal_now(false).unwrap();
    assert_eq!(run.hit(), Ok(Hit::Hit));
    assert!(reader.token().is_ok());
}
