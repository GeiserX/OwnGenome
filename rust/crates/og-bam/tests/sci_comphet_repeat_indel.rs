//! A deletion in a tandem repeat can sit at more than one place. The VCF
//! puts it at the left end of the repeat; an aligner may put it at the
//! right end. A read that carries it there shows reference bases at the
//! VCF position, so counting it would turn a cis pair into trans.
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

/// The reference with 0-based `gap` deleted and 0-based 25 changed to T.
fn carrier(gap: std::ops::Range<usize>) -> Vec<u8> {
    let mut seq = REFERENCE.to_vec();
    seq[25] = b'T';
    seq.drain(gap);
    seq
}

fn verdict(deletion: Var, gap: std::ops::Range<usize>, tag: &str) -> (&'static str, String) {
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
            carrier(gap.clone()),
        ));
    }
    reads.push(("other".into(), vec![Cigar::Match(len)], REFERENCE.to_vec()));
    let path = bam(&dir, &reads);
    let mut reads = Reads::open(&path, true).unwrap();
    let snv: Var = ("chr1".into(), 26, "C".into(), "T".into());
    let rows = phase(vec![("GENE".into(), deletion, snv)], Some(&mut reads), None).unwrap();
    if rows[0].note.contains("repeat") {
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
    let mut reads = Reads::open(&path, true).unwrap();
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
