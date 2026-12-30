use flate2::{Compression, write::GzEncoder};
use og_io::scratch::ScratchDir;
use og_setup::realign::{groups, inspect, trimmed};
use std::fs;
use std::io::Write;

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
