//! `og longread platform BAM`: the long-read platforms a BAM's read groups
//! name, so a step built for short reads can stay off long reads.
//!
//! ExpansionHunter (step 09) sizes repeats from short-read evidence classes
//! (spanning, flanking and in-repeat reads of one fixed length), and
//! TelomereHunter (step 10) counts telomeric repeats per short read and
//! scales them by the reads with 48-52% GC. On PacBio or Oxford Nanopore
//! reads both still write a result, on a scale that does not apply. Steps
//! 09 and 10 run this first and skip the tool when it names a platform.
//!
//! It reads the header as `og paraphase check-bam` does (no htslib), and
//! prints the long-read platforms (`ONT`, `PACBIO`) of the `@RG` `PL` tags,
//! upper case, sorted, once each, on one line separated by spaces. A short-
//! read BAM, or one with no `PL`, prints nothing. Exit 0 either way, 2 when
//! the BAM cannot be read.

use std::io::Write;

use crate::paraphase::{bam_header, platforms};

const USAGE: &str = "usage: og longread platform BAM
  Prints the long-read platforms (ONT, PACBIO) the BAM's @RG PL tags name,
  on one line; nothing for a short-read BAM. Exit 2 when the BAM cannot be read.
";

/// The platforms whose reads the short-read steps 09 and 10 cannot read.
pub const LONG_READ_PLATFORMS: [&str; 2] = ["ONT", "PACBIO"];

/// The long-read platforms of a SAM header's `@RG` `PL` tags, upper case,
/// sorted, once each.
pub fn long_read_platforms(header: &str) -> Vec<String> {
    let mut found: Vec<String> = platforms(header)
        .into_iter()
        .map(|(_, pl)| pl.trim().to_ascii_uppercase())
        .filter(|pl| LONG_READ_PLATFORMS.contains(&pl.as_str()))
        .collect();
    found.sort();
    found.dedup();
    found
}

/// `og longread platform BAM`.
pub fn platform_cli(args: &[String], out: &mut dyn Write, err: &mut dyn Write) -> u8 {
    if args.iter().any(|a| a == "-h" || a == "--help") {
        let _ = out.write_all(USAGE.as_bytes());
        return 0;
    }
    let [bam] = args else {
        let _ = write!(err, "{USAGE}");
        let _ = writeln!(err, "og longread platform: error: give one BAM");
        return 2;
    };
    match bam_header(bam) {
        Ok(header) => {
            let found = long_read_platforms(&header);
            if !found.is_empty() {
                let _ = writeln!(out, "{}", found.join(" "));
            }
            0
        }
        Err(e) => {
            let _ = writeln!(err, "ERROR: {}", e.0);
            2
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs::File;
    use std::path::{Path, PathBuf};

    fn tmp(tag: &str) -> PathBuf {
        let p = std::env::temp_dir().join(format!("og-platform-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&p);
        std::fs::create_dir_all(&p).unwrap();
        p
    }

    /// A gzip of `raw`.
    fn gz(dir: &Path, name: &str, raw: &[u8]) -> String {
        use flate2::{Compression, write::GzEncoder};
        let p = dir.join(name);
        let mut gz = GzEncoder::new(File::create(&p).unwrap(), Compression::fast());
        gz.write_all(raw).unwrap();
        gz.finish().unwrap();
        p.display().to_string()
    }

    /// A gzip of a BAM start: magic, `l_text`, the text.
    fn bam(dir: &Path, name: &str, text: &str) -> String {
        let mut raw = b"BAM\x01".to_vec();
        raw.extend(i32::try_from(text.len()).unwrap().to_le_bytes());
        raw.extend(text.as_bytes());
        raw.extend([0u8; 64]);
        gz(dir, name, &raw)
    }

    fn run(args: &[&str]) -> (u8, String, String) {
        let args: Vec<String> = args.iter().map(|a| (*a).to_owned()).collect();
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let code = platform_cli(&args, &mut out, &mut err);
        (
            code,
            String::from_utf8(out).unwrap(),
            String::from_utf8(err).unwrap(),
        )
    }

    #[test]
    fn long_read_groups_are_named_and_short_reads_print_nothing() {
        let d = tmp("pl");
        let hifi = bam(&d, "hifi.bam", "@HD\tVN:1.6\n@RG\tID:a\tPL:PACBIO\tSM:s\n");
        assert_eq!(run(&[&hifi]), (0, "PACBIO\n".into(), String::new()));
        let mixed = bam(
            &d,
            "mixed.bam",
            "@RG\tID:a\tPL:ont\n@RG\tID:b\tPL:ILLUMINA\n@RG\tID:c\tPL:PacBio\n@CO\tPL:ONT\n",
        );
        assert_eq!(run(&[&mixed]), (0, "ONT PACBIO\n".into(), String::new()));
        let illumina = bam(&d, "short.bam", "@RG\tID:a\tPL:ILLUMINA\n@RG\tID:b\n");
        assert_eq!(run(&[&illumina]), (0, String::new(), String::new()));
        let none = bam(&d, "none.bam", "@HD\tVN:1.6\n");
        assert_eq!(run(&[&none]), (0, String::new(), String::new()));
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn an_unreadable_bam_or_no_bam_is_an_error() {
        let d = tmp("bad");
        let text = d.join("x.bam");
        std::fs::write(&text, "not a bam").unwrap();
        let (code, out, err) = run(&[text.to_str().unwrap()]);
        assert_eq!((code, out.as_str()), (2, ""));
        assert!(err.starts_with("ERROR: "), "{err}");
        assert_eq!(run(&[]).0, 2);
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn a_truncated_header_is_unreadable_not_short_reads() {
        // A copy cut off inside the header text: l_text announces 200 bytes,
        // the file ends after the first @RG line, before its PL:PACBIO. Read
        // as a whole header it would print nothing, as for short reads, and
        // steps 09 and 10 would run on a long-read BAM.
        let d = tmp("cut");
        let mut raw = b"BAM\x01".to_vec();
        raw.extend(200i32.to_le_bytes());
        raw.extend(b"@HD\tVN:1.6\n@RG\tID:a\tSM:s");
        let cut = gz(&d, "cut.bam", &raw);
        let (code, out, err) = run(&[&cut]);
        assert_eq!((code, out.as_str()), (2, ""), "{err}");
        assert!(
            err.starts_with("ERROR: ") && err.contains("truncated"),
            "{err}"
        );
        // Magic only, no length: unreadable as well.
        let (code, out, _) = run(&[&gz(&d, "magic.bam", b"BAM\x01")]);
        assert_eq!((code, out.as_str()), (2, ""));
        // Control: the same header whole reads as short reads, exit 0.
        let whole = bam(&d, "whole.bam", "@HD\tVN:1.6\n@RG\tID:a\tSM:s");
        assert_eq!(run(&[&whole]), (0, String::new(), String::new()));
        let _ = std::fs::remove_dir_all(&d);
    }
}
