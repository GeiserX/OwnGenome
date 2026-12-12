//! Synthetic C-alpha traces and matching Ensembl peptides. No network.
use og_map::proteome::prepare;
use std::fs;

fn atom(n: u32, aa: &str) -> String {
    format!(
        "ATOM  {n:5}  CA  {aa} A{n:4}    {x:8.3}{y:8.3}{z:8.3}  1.00 86.25           C  \n",
        x = n as f64 * 3.8,
        y = 0.,
        z = 0.
    )
}

#[test]
fn bind_only_unambiguous_full_length_sequences() {
    let root = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("protein-{}", std::process::id()));
    let models = root.join("models");
    fs::create_dir_all(&models).unwrap();
    let peptides = root.join("peptides.fa");
    fs::write(
        &peptides,
        ">ENSP00000000001.2 pep\nAC\n>ENSP00000000002.1 pep\nAD\n>ENSP00000000003.3 pep\nAG\n",
    )
    .unwrap();
    for (id, aa) in [("P12345", "CYS"), ("P12346", "GLY"), ("P12347", "GLY")] {
        let name = format!("AF-{id}-F1-model_v6.pdb");
        fs::write(models.join(name), atom(1, "ALA") + &atom(2, aa)).unwrap();
    }
    fs::write(
        models.join("AF-P12348-F1-model_v6.pdb"),
        atom(1, "ALA") + &atom(3, "ASP"),
    )
    .unwrap();
    let out = root.join("reference");
    assert_eq!(prepare(&models, &peptides, &out).unwrap(), 1);
    let doc = fs::read_to_string(out.join("ENSP00000000001.2.json")).unwrap();
    assert!(doc.contains("P12345") && doc.contains("AC") && doc.contains("86.25"));
    assert!(
        !out.join("ENSP00000000002.1.json").exists(),
        "a gap shifts residue numbering"
    );
    assert!(
        !out.join("ENSP00000000003.3.json").exists(),
        "multiple accessions"
    );
    assert!(
        prepare(&models, &peptides, &out).is_err(),
        "do not mix releases"
    );
    fs::remove_dir_all(root).unwrap();
}

#[test]
fn failed_or_fragmented_imports_publish_nothing_and_allow_retry() {
    use flate2::{Compression, write::GzEncoder};
    use std::io::Write;
    let root = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("retry-{}", std::process::id()));
    let models = root.join("models");
    fs::create_dir_all(&models).unwrap();
    let peptides = root.join("peptides.fa");
    let record = ">ENSP00000000001.2 pep\r\nAC\r\n";
    fs::write(&peptides, record.repeat(2)).unwrap();
    let out = root.join("cache");
    let plain = atom(1, "ALA") + &atom(2, "CYS");
    let name = models.join("AF-P12345-F1-model_v6.pdb.gz");
    let mut encoder = GzEncoder::new(fs::File::create(name).unwrap(), Compression::default());
    encoder.write_all(plain.as_bytes()).unwrap();
    encoder.finish().unwrap();
    assert!(prepare(&models, &peptides, &out).is_err());
    assert!(!out.exists());
    fs::write(&peptides, record).unwrap();
    let second = models.join("AF-P12345-F2-model_v6.pdb");
    fs::write(&second, &plain).unwrap();
    assert!(prepare(&models, &peptides, &out).is_err());
    assert!(!out.exists());
    fs::remove_file(second).unwrap();
    assert_eq!(prepare(&models, &peptides, &out).unwrap(), 1);
    fs::write(models.join("AF-P12345-F1-model_v6.pdb"), plain).unwrap();
    assert_eq!(prepare(&models, &peptides, &root.join("copy")).unwrap(), 1);
    fs::remove_dir_all(root).unwrap();
}
