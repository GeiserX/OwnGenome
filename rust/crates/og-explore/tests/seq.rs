//! `og explore seq` on the committed reference slice
//! (`tests/fixtures/explore/ugt1a1.fa`, a public stretch of GRCh38 chr2):
//! the UGT1A1 promoter's `A(TA)6TAA` at its GRCh38 place, and every tile
//! of the slice whole.

use og_explore::seq::{self, SeqError, Window};
use std::path::{Path, PathBuf};

fn fasta() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../tests/fixtures/explore/ugt1a1.fa")
}

fn w(chrom: &str, s: u64, e: u64) -> Window {
    Window {
        chrom: chrom.into(),
        s,
        e,
    }
}

#[test]
fn the_ugt1a1_ta_repeat_is_where_grch38_has_it() {
    // 0-based 233,760,233 is the A before the six TA units.
    let bases = seq::window(&fasta(), &w("chr2", 233_760_233, 233_760_249)).unwrap();
    assert_eq!(bases, "ATATATATATATATAA");
    assert_eq!(&bases[1..13], "TA".repeat(6));
}

#[test]
fn every_tile_of_the_slice_is_whole() {
    let (lo, hi) = (233_754_624u64, 233_783_296u64);
    assert_eq!((hi - lo) % seq::MAX, 0);
    let mut all = String::new();
    for s in (lo..hi).step_by(seq::MAX as usize) {
        let tile = seq::window(&fasta(), &w("chr2", s, s + seq::MAX)).unwrap();
        assert_eq!(tile.len() as u64, seq::MAX, "tile {s}");
        assert!(tile.bytes().all(|b| b"ACGTN".contains(&b)), "tile {s}");
        all.push_str(&tile);
    }
    assert_eq!(all.len() as u64, hi - lo);
    // Past the slice, and off its chromosome, there is no reference.
    for (c, s, e) in [
        ("chr2", hi, hi + 10),
        ("chr2", lo - 10, lo + 10),
        ("chr1", lo, lo + 10),
    ] {
        assert!(
            matches!(
                seq::window(&fasta(), &w(c, s, e)),
                Err(SeqError::NoReference(_))
            ),
            "{c}:{s}-{e}"
        );
    }
}
