//! `og longread platform BAM`: the long-read platforms a BAM's header names,
//! so a step built for short reads can stay off long reads.
//!
//! ExpansionHunter (step 09) sizes repeats from short-read evidence classes
//! (spanning, flanking and in-repeat reads of one fixed length), and
//! TelomereHunter (step 10) counts telomeric repeats per short read and
//! scales them by the reads with 48-52% GC. On PacBio or Oxford Nanopore
//! reads both still write a result, on a scale that does not apply. Steps
//! 09 and 10 run this first and skip the tool when it names a platform.
//!
//! It reads the header as `og paraphase check-bam` does (no htslib), and
//! prints the long-read platforms (`ONT`, `PACBIO`) it shows, sorted, once
//! each, on one line separated by spaces. A platform shows in
//!   - an `@RG` `PL`: `ONT` or `PACBIO`, or a name archives write for them;
//!   - an `@RG` `DS` word: `basecall_model=` (nanopore), `READTYPE=` (PacBio);
//!   - an `@PG` line: dorado, guppy or pbmm2, or minimap2 or Winnowmap (by its
//!     `PN`, its `ID` or its command, as the program file may have another
//!     name) with a long-read preset as the value of its `-x` option. A file
//!     with a preset's name is no sign, nor is the `-x` of another program.
//!
//! The `@PG` lines count because a BAM with no `PL`, or one relabelled
//! `PL:ILLUMINA`, still names the aligner that wrote it. A short-read BAM
//! prints nothing. Exit 0 either way, 2 when the BAM cannot be read.
//!
//! `long_read_signs` in `scripts/lib/input-validation.sh` reads the same
//! signs before DeepVariant's short-read models, in an image without `og` and
//! from a CRAM too. `tests/fixtures/read_platform_cases.tsv` holds both to
//! the same answers.

use std::io::Write;

use crate::paraphase::bam_header;

const USAGE: &str = "usage: og longread platform BAM
  Prints the long-read platforms (ONT, PACBIO) the BAM's @RG and @PG lines name,
  on one line; nothing for a short-read BAM. Exit 2 when the BAM cannot be read.
";

/// The long-read platform a read group's `PL` names, under the names archives
/// and vendors write too (`NANOPORE`, `OXFORD_NANOPORE`, `PACBIO_SMRT`).
pub fn platform_of_pl(pl: &str) -> Option<&'static str> {
    let key: String = pl
        .chars()
        .filter(char::is_ascii_alphanumeric)
        .map(|c| c.to_ascii_uppercase())
        .collect();
    match key.as_str() {
        "ONT" | "NANOPORE" | "OXFORDNANOPORE" => Some("ONT"),
        "PACBIO" | "PACBIOSMRT" => Some("PACBIO"),
        _ => None,
    }
}

/// The long-read platform a word of a read group's `DS` marks: the model a
/// nanopore basecaller records, or PacBio's read type.
pub fn platform_of_ds_word(word: &str) -> Option<&'static str> {
    let has = |key: &str| word.strip_prefix(key).is_some_and(|v| !v.is_empty());
    if has("basecall_model=") {
        Some("ONT")
    } else if has("READTYPE=") {
        Some("PACBIO")
    } else {
        None
    }
}

/// The platform of a program that reads long reads only, by its name or path.
fn platform_of_program(name: &str) -> Option<&'static str> {
    let base = name.rsplit('/').next().unwrap_or(name).to_ascii_lowercase();
    match base.split('.').next().unwrap_or("") {
        "dorado" => Some("ONT"),
        "pbmm2" => Some("PACBIO"),
        p if p.starts_with("guppy") => Some("ONT"),
        _ => None,
    }
}

/// Whether a name or path is that of minimap2 or of Winnowmap, which takes the
/// same `-x` presets, with or without a version (`minimap2-2.28`) or the suffix
/// that samtools gives a repeated `ID` (`minimap2.1`, `minimap2-5E3A`) behind it.
fn is_minimap2(name: &str) -> bool {
    let base = name.rsplit('/').next().unwrap_or(name).to_ascii_lowercase();
    ["minimap2", "winnowmap"].iter().any(|program| {
        base.strip_prefix(program)
            .is_some_and(|rest| rest.is_empty() || rest.starts_with(['-', '_', '.']))
    })
}

/// The short options that take a value, as in the getopt string of minimap2,
/// and the `-W` of Winnowmap.
const MINIMAP2_TAKES: &str = "wkKtrfvgGIdTsxpMnzABbOEmNuRFCoeUJjW";

/// The values of the `-x` options among the words behind the program: `-x V`,
/// `-ax V`, `-xV` or `-axV`. The value of another option is passed over, so
/// neither an output (`-o map-ont`) nor an input file counts.
fn minimap2_presets<'a>(mut words: impl Iterator<Item = &'a str>) -> Vec<&'a str> {
    let mut presets = Vec::new();
    while let Some(word) = words.next() {
        let Some(flags) = word.strip_prefix('-').filter(|f| !f.starts_with('-')) else {
            continue;
        };
        let Some((at, option)) = flags
            .char_indices()
            .find(|(_, c)| MINIMAP2_TAKES.contains(*c))
        else {
            continue;
        };
        let joined = &flags[at + 1..];
        let value = if joined.is_empty() {
            words.next().unwrap_or("")
        } else {
            joined
        };
        if option == 'x' {
            presets.push(value);
        }
    }
    presets
}

/// The platform of a long-read preset of minimap2 or Winnowmap (`map-pb-clr`).
fn platform_of_preset(preset: &str) -> Option<&'static str> {
    match preset {
        "map-ont" | "lr:hq" | "lr:hqae" => Some("ONT"),
        "map-pb" | "map-pb-clr" | "map-hifi" => Some("PACBIO"),
        _ => None,
    }
}

/// The long-read platforms an `@PG` line shows, with the word that shows each.
pub fn program_signs(line: &str) -> Vec<(&'static str, String)> {
    let mut found = Vec::new();
    let tags = || line.trim_end_matches('\r').split('\t').skip(1);
    // minimap2 writes its own name as PN and ID, whatever its file is called.
    let named_minimap2 = tags()
        .any(|tag| matches!(tag.split_once(':'), Some(("PN" | "ID", name)) if is_minimap2(name)));
    for tag in tags() {
        match tag.split_once(':') {
            Some(("PN" | "ID", name)) => {
                found.extend(platform_of_program(name).map(|p| (p, name.to_owned())));
            }
            Some(("CL", command)) => {
                let mut words = command.split(' ').filter(|w| !w.is_empty());
                let program = words.next().unwrap_or("");
                found.extend(platform_of_program(program).map(|p| (p, program.to_owned())));
                if named_minimap2 || is_minimap2(program) {
                    found.extend(
                        minimap2_presets(words)
                            .into_iter()
                            .filter_map(|v| platform_of_preset(v).map(|p| (p, v.to_owned()))),
                    );
                }
            }
            _ => {}
        }
    }
    found
}

/// The long-read platforms a SAM header shows, sorted, once each.
pub fn long_read_platforms(header: &str) -> Vec<&'static str> {
    let mut found = Vec::new();
    for line in header.split('\n') {
        if line.starts_with("@RG\t") {
            for tag in line.trim_end_matches('\r').split('\t').skip(1) {
                if let Some(pl) = tag.strip_prefix("PL:") {
                    found.extend(platform_of_pl(pl));
                } else if let Some(ds) = tag.strip_prefix("DS:") {
                    found.extend(ds.split([' ', ';']).filter_map(platform_of_ds_word));
                }
            }
        } else if line.starts_with("@PG\t") {
            found.extend(program_signs(line).into_iter().map(|(p, _)| p));
        }
    }
    found.sort_unstable();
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
    fn every_shared_header_case_reads_as_the_shell_check_reads_it() {
        // tests/test_long_read_guard.sh reads the same table through
        // scripts/lib/input-validation.sh.
        let table = include_str!("../../../../tests/fixtures/read_platform_cases.tsv");
        let mut cases = 0;
        for row in table
            .lines()
            .filter(|l| !l.starts_with('#') && !l.starts_with("case\t") && !l.is_empty())
        {
            let cells: Vec<&str> = row.split('\t').collect();
            let [name, want, header] = cells[..] else {
                panic!("not three columns: {row}");
            };
            let header = header
                .replace("\\t", "\t")
                .replace("\\r", "\r")
                .replace("\\n", "\n");
            let want = if want == "-" { "" } else { want };
            assert_eq!(long_read_platforms(&header).join(" "), want, "{name}");
            cases += 1;
        }
        assert!(cases >= 20, "only {cases} cases read");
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
