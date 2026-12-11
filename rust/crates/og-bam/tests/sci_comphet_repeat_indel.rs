//! A deletion in a tandem repeat can sit at more than one place. The VCF
//! puts it at the left end of the repeat; an aligner may put it at the
//! right end. A read that carries it there shows reference bases at the
//! VCF position, so counting it would turn a cis pair into trans. Whether
//! an indel sits in a repeat comes from the reference FASTA, not from the
//! reads; without it, a pair with an indel is not phased.
use std::fs;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};

use og_bam::comphet::{Reads, Var, phase};
use rust_htslib::bam::{
    self,
    header::HeaderRecord,
    record::{Cigar, CigarString},
};

struct Scratch(PathBuf);
impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// 0-based 10..18 is a CA repeat; 0-based 25 is the second variant's site.
const REFERENCE: &[u8] = b"GATTACAGGTCACACACATGGCATTCGAAGTCCGATAG";

/// Each read: its name, CIGAR and sequence, all starting at 0-based 0.
fn bam(dir: &Scratch, reads: &[(String, Vec<Cigar>, Vec<u8>)]) -> String {
    let path = dir.0.join("reads.bam");
    let mut header = bam::Header::new();
    header.push_record(HeaderRecord::new(b"HD").push_tag(b"SO", "coordinate"));
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "chr1")
            .push_tag(b"LN", 1000),
    );
    {
        let mut writer = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
        for (name, cigar, seq) in reads {
            let mut rec = bam::Record::new();
            rec.set(
                name.as_bytes(),
                Some(&CigarString(cigar.clone())),
                seq,
                &vec![30; seq.len()],
            );
            rec.set_tid(0);
            rec.set_pos(0);
            rec.set_flags(0);
            rec.set_mapq(60);
            writer.write(&rec).unwrap();
        }
    }
    bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
    path.display().to_string()
}

/// `REFERENCE` as chr1 of a FASTA with its `.fai`, in `dir`.
fn fasta(dir: &Scratch) -> String {
    let path = dir.0.join("reference.fa");
    let mut text = b">chr1\n".to_vec();
    text.extend_from_slice(REFERENCE);
    text.push(b'\n');
    fs::write(&path, text).unwrap();
    let n = REFERENCE.len();
    fs::write(
        dir.0.join("reference.fa.fai"),
        format!("chr1\t{n}\t6\t{n}\t{}\n", n + 1),
    )
    .unwrap();
    path.display().to_string()
}

fn scratch(tag: &str) -> Scratch {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    let dir = Scratch(std::env::temp_dir().join(format!(
        "og-comphet-repeat-{tag}-{}-{}",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    )));
    fs::create_dir_all(&dir.0).unwrap();
    dir
}

/// The reference with 0-based `gap` deleted and 0-based `snv` changed to T.
fn carrier(gap: std::ops::Range<usize>, snv: usize) -> Vec<u8> {
    let mut seq = REFERENCE.to_vec();
    seq[snv] = b'T';
    seq.drain(gap);
    seq
}

/// The pair's verdict with the deletion and a C>T SNV at 0-based 25.
fn verdict(deletion: Var, gap: std::ops::Range<usize>, tag: &str) -> (&'static str, String) {
    verdict_with(deletion, gap, 25, true, tag)
}

/// The pair's verdict with the deletion and a C>T SNV at 0-based `snv`,
/// read with or without the reference FASTA.
fn verdict_with(
    deletion: Var,
    gap: std::ops::Range<usize>,
    snv: usize,
    with_reference: bool,
    tag: &str,
) -> (&'static str, String) {
    assert_eq!(REFERENCE[snv], b'C');
    let dir = scratch(tag);
    let len = REFERENCE.len() as u32;
    let k = (gap.end - gap.start) as u32;
    let mut reads = Vec::new();
    // Eight fragments from the copy that carries both variants, with the
    // deletion where the aligner put it, and one from the other copy.
    for i in 0..8 {
        reads.push((
            format!("both-{i}"),
            vec![
                Cigar::Match(gap.start as u32),
                Cigar::Del(k),
                Cigar::Match(len - gap.end as u32),
            ],
            carrier(gap.clone(), snv),
        ));
    }
    reads.push(("other".into(), vec![Cigar::Match(len)], REFERENCE.to_vec()));
    let path = bam(&dir, &reads);
    let mut reads = Reads::open(&path, true).unwrap();
    if with_reference {
        reads = reads.with_reference(&fasta(&dir));
        assert_eq!(reads.reference_problem(), None);
    }
    let snv = i64::try_from(snv + 1).unwrap();
    let snv: Var = ("chr1".into(), snv, "C".into(), "T".into());
    let rows = phase(vec![("GENE".into(), deletion, snv)], Some(&mut reads), None).unwrap();
    if rows[0].note.starts_with("an indel") {
        // Zero counts, not dots: the summary reads the row as unassessed.
        assert_eq!(rows[0].counts, Some((0, 0)), "{}", rows[0].note);
    }
    (rows[0].phase, rows[0].note.clone())
}

#[test]
fn a_cis_pair_with_a_right_shifted_repeat_deletion_is_not_called_trans() {
    // VCF: one CA unit deleted at the left end of the repeat (0-based
    // 10..12, anchor T at 0-based 9). The reads delete the last unit.
    let deletion: Var = ("chr1".into(), 10, "TCA".into(), "T".into());
    let (phase, note) = verdict(deletion.clone(), 16..18, "right");
    assert_eq!(phase, "unknown", "{note}");
    assert!(note.contains("repeat"), "{note}");
    // The same reads with the deletion where the VCF puts it.
    let (phase, note) = verdict(deletion, 10..12, "left");
    assert_eq!(phase, "unknown", "{note}");
}

#[test]
fn a_cis_pair_with_a_right_shifted_repeat_insertion_is_not_called_trans() {
    let dir = scratch("insertion");
    let len = REFERENCE.len() as u32;
    // VCF: one CA unit inserted after the anchor T at 0-based 9. The reads
    // insert it after the last unit, at 0-based 18.
    let mut seq = REFERENCE.to_vec();
    seq[25] = b'T';
    seq.splice(18..18, *b"CA");
    let mut reads: Vec<_> = (0..8)
        .map(|i| {
            (
                format!("both-{i}"),
                vec![Cigar::Match(18), Cigar::Ins(2), Cigar::Match(len - 18)],
                seq.clone(),
            )
        })
        .collect();
    reads.push(("other".into(), vec![Cigar::Match(len)], REFERENCE.to_vec()));
    let path = bam(&dir, &reads);
    let mut reads = Reads::open(&path, true)
        .unwrap()
        .with_reference(&fasta(&dir));
    let insertion: Var = ("chr1".into(), 10, "T".into(), "TCA".into());
    let snv: Var = ("chr1".into(), 26, "C".into(), "T".into());
    let rows = phase(
        vec![("GENE".into(), insertion, snv)],
        Some(&mut reads),
        None,
    )
    .unwrap();
    assert_eq!(rows[0].phase, "unknown", "{}", rows[0].note);
    assert!(rows[0].note.contains("repeat"), "{}", rows[0].note);
    assert_eq!(rows[0].counts, Some((0, 0)), "{}", rows[0].note);
}

#[test]
fn a_deletion_outside_a_repeat_is_still_phased() {
    // 0-based 20..22 (GC after TG, then A): no shift is possible.
    let deletion: Var = ("chr1".into(), 20, "GGC".into(), "G".into());
    let (phase, note) = verdict(deletion, 20..22, "plain");
    assert_eq!(phase, "cis", "{note}");
}

#[test]
fn a_cis_snv_on_the_base_after_a_repeat_deletion_does_not_hide_the_repeat() {
    // The second variant sits on the base right after the deletion's REF
    // (0-based 12, the C that starts the next CA unit). The eight reads
    // from the copy with both variants show T there, and only one read
    // shows the reference C, so a check that took that base from the reads
    // missed the repeat and called the pair trans on 8 of 9 reads.
    let deletion: Var = ("chr1".into(), 10, "TCA".into(), "T".into());
    let (phase, note) = verdict_with(deletion, 16..18, 12, true, "probe-snv");
    assert_eq!(phase, "unknown", "{note}");
    assert_eq!(note, "an indel in a repeat: not phased from the reads");
}

#[test]
fn without_the_reference_a_pair_with_an_indel_is_not_phased() {
    // The same reads as the plain deletion, which the reference phases cis:
    // without the reference, nothing tells a repeat apart, so no verdict.
    let deletion: Var = ("chr1".into(), 20, "GGC".into(), "G".into());
    let (phase, note) = verdict_with(deletion, 20..22, 25, false, "no-reference");
    assert_eq!(phase, "unknown", "{note}");
    assert_eq!(
        note,
        "an indel without the reference sequence: not phased from the reads"
    );
}

#[test]
fn a_right_written_repeat_deletion_is_not_called_trans() {
    // A VCF that is not left-aligned (a caller wrote it so, or step 13 did
    // not normalise it): the last CA unit deleted, anchor A at 0-based 15,
    // REF ACA. The base after REF (0-based 18) is T, so no right shift is
    // possible, but the deletion moves left: its last deleted base A is
    // the anchor. The reads delete the first unit (0-based 10..12) and
    // show aligned bases at the VCF's place, which count as the reference,
    // so a check for a right shift alone called this cis pair trans 8/9.
    let deletion: Var = ("chr1".into(), 16, "ACA".into(), "A".into());
    let (phase, note) = verdict_with(deletion.clone(), 10..12, 25, true, "left-shift");
    assert_eq!(phase, "unknown", "{note}");
    assert_eq!(note, "an indel in a repeat: not phased from the reads");
    // The alleles alone show it: the reference is not needed.
    let (phase, note) = verdict_with(deletion, 10..12, 25, false, "left-shift-no-ref");
    assert_eq!(phase, "unknown", "{note}");
    assert_eq!(note, "an indel in a repeat: not phased from the reads");
}
