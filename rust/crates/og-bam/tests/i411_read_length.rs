//! `og bam read-length`: the read length step 45 hands `og y str-report`,
//! so a repeat is judged against the reads the sample has, not 150 bp.

use std::fs;
use std::path::PathBuf;

/// A SAM file of this process in the temp folder (htslib reads SAM text
/// through the same call as BAM).
fn sam(tag: &str, reads: &[(u16, usize)]) -> PathBuf {
    let path =
        std::env::temp_dir().join(format!("og-read-length-{}-{tag}.sam", std::process::id()));
    let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrY\tLN:100000\n");
    for (i, (flag, len)) in reads.iter().enumerate() {
        let (seq, qual) = if *len == 0 {
            ("*".to_owned(), "*".to_owned())
        } else {
            ("A".repeat(*len), "I".repeat(*len))
        };
        let cigar = if *len == 0 {
            "*".to_owned()
        } else {
            format!("{len}M")
        };
        text.push_str(&format!(
            "r{i}\t{flag}\tchrY\t{}\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}\n",
            1000 + i
        ));
    }
    fs::write(&path, text).unwrap();
    path
}

fn run(path: &str) -> (u8, String, String) {
    let (mut out, mut err) = (Vec::new(), Vec::new());
    let code = og_bam::read_length_cli(&[path.to_owned()], &mut out, &mut err);
    (
        code,
        String::from_utf8(out).unwrap(),
        String::from_utf8(err).unwrap(),
    )
}

#[test]
fn the_longest_primary_read_is_the_read_length() {
    // 100 bp reads, trimmed ones among them; a secondary (0x100) and a
    // supplementary (0x800) record longer than any read, and a record with
    // no sequence, are not reads of the library's length.
    let p = sam(
        "short",
        &[(0, 100), (16, 87), (256, 250), (2048, 250), (0, 0), (0, 64)],
    );
    let (code, out, err) = run(p.to_str().unwrap());
    let _ = fs::remove_file(&p);
    assert_eq!((code, out.as_str()), (0, "100\n"), "{err}");
    let p = sam("long", &[(0, 250), (16, 250)]);
    let (code, out, err) = run(p.to_str().unwrap());
    let _ = fs::remove_file(&p);
    assert_eq!((code, out.as_str()), (0, "250\n"), "{err}");
}

#[test]
fn a_file_without_a_primary_read_is_an_error() {
    let p = sam("none", &[(256, 150), (0, 0)]);
    let (code, out, err) = run(p.to_str().unwrap());
    let _ = fs::remove_file(&p);
    assert_eq!((code, out.as_str()), (2, ""));
    assert!(err.contains("no primary read with a sequence"), "{err}");
    let (code, _, err) = run("/nonexistent/s.bam");
    assert_eq!(code, 2, "{err}");
}
