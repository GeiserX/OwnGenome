//! The cDNA scan caveat said a locus of exon-to-exon reads "is spliced
//! DNA". The scan pools every exon edge of a contig and does not tie its
//! junctions to one transcript, so the pattern suggests spliced DNA; a
//! deletion or an alignment artifact can look the same.

use og_render::notes::CDNA_SCAN_NOTE;

#[test]
fn red_first_the_cdna_caveat_says_suggests_not_is() {
    assert!(
        !CDNA_SCAN_NOTE.contains("is spliced DNA"),
        "{CDNA_SCAN_NOTE}"
    );
    assert!(
        CDNA_SCAN_NOTE.contains("suggests spliced DNA"),
        "{CDNA_SCAN_NOTE}"
    );
    assert!(
        CDNA_SCAN_NOTE.contains("a deletion or an alignment artifact can look the same"),
        "{CDNA_SCAN_NOTE}"
    );
    assert!(CDNA_SCAN_NOTE.contains("Check the reads before trusting a variant call there."));
}
