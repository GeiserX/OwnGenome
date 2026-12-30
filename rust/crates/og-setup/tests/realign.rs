use flate2::{Compression, write::GzEncoder};
use og_io::scratch::ScratchDir;
use og_setup::realign::{groups, inspect, route, trimmed};
use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::Command;

const HEADER: &str = "@RG\tID:a\tLB:one\n@RG\tID:b\tLB:one\n@RG\tID:c\tLB:two\n";
fn read(name: &str, flag: u16, id: &str) -> String {
    format!("{name}\t{flag}\t*\t0\t0\t*\t*\t0\t0\tAC\tII\tRG:Z:{id}\n")
}

#[test]
fn collated_primaries_and_compact_libraries() {
    let mut rg = groups(HEADER, "S").unwrap();
    assert_eq!(rg.iter().map(|g| g.library).collect::<Vec<_>>(), [0, 0, 1]);
    let sam = read("x", 77 | 1024, "a")
        + &read("x", 141, "a")
        + &read("x", 77 | 256, "a")
        + &read("x", 77 | 2048, "a")
        + &read("y", 77 | 512, "b")
        + &read("y", 141 | 512, "b");
    let mut routed = vec![];
    inspect(sam.as_bytes(), &mut rg, |i, _| {
        routed.push(i);
        Ok(())
    })
    .unwrap();
    assert_eq!(routed, [0, 0, 1, 1]);
    assert_eq!((rg[0].primary, rg[0].failed), (2, 0));
    assert_eq!((rg[1].primary, rg[1].failed), (2, 2));
}

#[test]
fn vendor_library_and_platform_unit_allow_spaces_only_in_values() {
    let rg = groups(
        "@RG\tID:a\tLB:PCR Free\tPU:Lane 1\n@RG\tID:b\tLB:PCR Free\tPU:Lane 2\n@RG\tID:c\tLB:PCRFree\n",
        "S.1-2",
    ).unwrap();
    assert_eq!(rg.iter().map(|g| g.library).collect::<Vec<_>>(), [0, 0, 1]);
    for bad in [
        "ID:a b",
        "ID:a\tPL:A B",
        "ID:a\tLB: ",
        "ID:a\tPU:A\rB",
        "ID:a\tPU:A\\tB",
    ] {
        assert!(groups(&format!("@RG\t{bad}"), "S").is_err());
    }
    for sample in ["", ".", "..", "-s", "S 1", "S/1"] {
        assert!(groups(HEADER, sample).is_err());
    }
}

#[test]
fn unpaired_or_ambiguous_groups_fail_without_logging_names() {
    let first = read("private", 77, "a");
    let second = read("private", 141, "a");
    for bad in [
        first.clone(),
        first.clone() + &first + &second,
        first.clone() + &read("private", 141 | 512, "a"),
        first.clone() + &read("private", 141, "b"),
        first.clone() + &read("private", 141, "missing"),
        read("private", 4, "a") + &second,
        first.replace("AC\tII", "AC\t*") + &second,
        first.replace("\t0\t*\t*", "\t0\t1H2M\t*") + &second,
        first.replace("AC\tII", "*\t*") + &second,
    ] {
        let mut rg = groups(HEADER, "S").unwrap();
        let error = inspect(bad.as_bytes(), &mut rg, |_, _| Ok(()))
            .unwrap_err()
            .to_string();
        assert!(!error.contains("private"));
    }
    assert!(groups("@RG\tID:a\tLB:bad\\tSM:fake", "S").is_err());
    assert!(groups("@RG\tID:a\tLB:x\tLB:y", "S").is_err());
    let mut one = groups("", "S").unwrap();
    let sam = (first + &second).replace("\tRG:Z:a", "");
    inspect(sam.as_bytes(), &mut one, |i, _| {
        assert_eq!(i, 0);
        Ok(())
    })
    .unwrap();
}

/// A stand-in for `samtools fastq`: it reads SAM and writes the pairs whose flag has
/// no QC failure.
const FASTQ: &str = r#"#!/bin/sh
awk '/^@/ {next} int($2/512)%2 {next}
  {print "@" $1 "\n" $10 "\n+\n" $11 > (int($2/64)%2 ? "R1" : "R2")}'
for r in R1 R2; do touch $r; gzip -nc $r > $r.fq.gz; rm $r; done
: > singleton.fq
: > other.fq
"#;

/// `route` in a process of its own, because it finds samtools on `PATH`.
#[test]
fn route_child() {
    let Ok(dir) = std::env::var("OG_TEST_ROUTE") else {
        return;
    };
    let dir = Path::new(&dir);
    let sam = fs::read(dir.join("in.sam")).unwrap();
    let mut rows = Vec::new();
    let result = route(&sam[..], &dir.join("reads"), "S", &mut rows);
    fs::write(dir.join("rows"), rows).unwrap();
    fs::write(
        dir.join("error"),
        result.err().map(|e| e.to_string()).unwrap_or_default(),
    )
    .unwrap();
}

/// The rows without the digests, and the error, of `route` on `sam`.
fn routed(dir: &Path, sam: &str) -> (Vec<Vec<String>>, String) {
    use std::os::unix::fs::PermissionsExt;
    fs::create_dir_all(dir.join("bin")).unwrap();
    let tool = dir.join("bin/samtools");
    fs::write(&tool, FASTQ).unwrap();
    fs::set_permissions(&tool, fs::Permissions::from_mode(0o755)).unwrap();
    let _ = fs::remove_dir_all(dir.join("reads"));
    fs::create_dir(dir.join("reads")).unwrap();
    fs::write(dir.join("in.sam"), sam).unwrap();
    let path = std::env::var("PATH").unwrap_or_default();
    let status = Command::new(std::env::current_exe().unwrap())
        .args(["--exact", "route_child"])
        .env("OG_TEST_ROUTE", dir)
        .env("PATH", format!("{}:{path}", dir.join("bin").display()))
        .status()
        .unwrap();
    assert!(status.success());
    let rows = fs::read_to_string(dir.join("rows")).unwrap();
    let rows = rows
        .lines()
        .map(|r| r.split('\t').take(10).map(str::to_owned).collect())
        .collect();
    (rows, fs::read_to_string(dir.join("error")).unwrap())
}

#[test]
fn read_groups_without_retained_pairs_are_left_out_and_counted() {
    let dir = ScratchDir::new("og-realign-route");
    let pair = |name: &str, qc: u16, id: &str| read(name, 77 | qc, id) + &read(name, 141 | qc, id);
    // The first group failed QC, the second has no read, the third is kept.
    let mixed = format!(
        "{HEADER}@RG\tID:d\tLB:two\tPU:Lane 2\n{}{}{}{}",
        pair("w", 512, "a"),
        pair("x", 0, "c"),
        pair("y", 512, "c"),
        pair("z", 0, "d"),
    );
    let (rows, error) = routed(&dir, &mixed);
    assert_eq!(error, "");
    let want = [
        r"g00|1|@RG\tID:g00\tSM:S\tLB:two|1:c|6|4|1|0|0|g00/R1.fq.gz",
        r"g01|1|@RG\tID:g01\tSM:S\tLB:two\tPU:Lane 2|1:d|2|0|1|0|0|g01/R1.fq.gz",
    ];
    assert_eq!(rows.iter().map(|r| r.join("|")).collect::<Vec<_>>(), want);
    // P - Q = 2N holds for each row and P and Q add up to those of the source.
    let mut left: Vec<_> = fs::read_dir(dir.join("reads"))
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    left.sort();
    assert_eq!(left, ["g00", "g01"]);
    for header in [HEADER, "@RG\tID:a\n"] {
        let (rows, error) = routed(&dir, &(header.to_owned() + &pair("w", 512, "a")));
        assert!(rows.is_empty());
        assert!(
            error.contains("no read group has retained pairs (P=2, Q=2)"),
            "{error}"
        );
    }
}

#[test]
fn trimmed_counts_need_synchronised_complete_gzip_pairs() {
    let dir = ScratchDir::new("og-realign");
    let gzip = |text: &str| {
        let mut z = GzEncoder::new(Vec::new(), Compression::default());
        z.write_all(text.as_bytes()).unwrap();
        z.finish().unwrap()
    };
    let data = gzip("@x\nAC\n+\nII\n");
    fs::write(dir.join("R1.fq.gz"), &data).unwrap();
    let mate = dir.join("R2.fq.gz");
    fs::write(&mate, &data).unwrap();
    fs::write(
        dir.join("fastp.json"),
        r#"{"summary":{"before_filtering":{"total_reads":4},"after_filtering":{"total_reads":2}}}"#,
    )
    .unwrap();
    assert_eq!(trimmed(&dir, 2).unwrap(), 1);
    assert!(trimmed(&dir, 1).is_err());
    for broken in [
        gzip("@y\nAC\n+\nII\n"),
        gzip("@x\nAC\n+\n"),
        data[..data.len() - 1].to_vec(),
    ] {
        fs::write(&mate, broken).unwrap();
        assert!(trimmed(&dir, 2).is_err());
    }
}
