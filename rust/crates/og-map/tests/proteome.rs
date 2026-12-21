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
        ">ENSP00000000001.2 pep transcript:ENST00000000001.3\nAC\n>ENSP00000000002.1 pep\nAD\n>ENSP00000000003.3 pep\nAG\n",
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
    assert!(doc.contains(r#""transcript":"ENST00000000001.3""#));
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

#[test]
fn secondary_structure_requires_the_same_accession_sequence_and_chain() {
    let root = std::path::Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("secondary-{}", std::process::id()));
    let models = root.join("models");
    fs::create_dir_all(&models).unwrap();
    let peptides = root.join("peptides.fa");
    fs::write(&peptides, ">ENSP00000000001.2 pep\nACD\n").unwrap();
    fs::write(
        models.join("AF-P12345-F1-model_v6.pdb"),
        atom(1, "ALA") + &atom(2, "CYS") + &atom(3, "ASP"),
    )
    .unwrap();
    let cif = r#"data_AF-P12345-F1
loop_
_struct_conf.beg_label_asym_id
_struct_conf.beg_label_seq_id
_struct_conf.beg_label_comp_id
_struct_conf.conf_type_id
_struct_conf.end_label_asym_id
_struct_conf.end_label_seq_id
_struct_conf.end_label_comp_id
A 1 ALA HELX_RH_AL_P A 2 CYS
A 3 ASP STRN A 3 ASP
#
loop_
_atom_site.label_atom_id
_atom_site.label_seq_id
_atom_site.label_asym_id
_atom_site.label_comp_id
_atom_site.pdbx_sifts_xref_db_acc
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
CA 1 A ALA P12345 3.8 0 0
CA 2 A CYS P12345 7.6 0 0
CA 3 A ASP P12345 11.4 0 0
#
"#;
    for (i, data) in [
        cif.to_string(),
        cif.replace("P12345", "P54321"),
        cif.replace("CA 2 A CYS P12345", "CA 2 A CYS P54321"),
        cif.replace("CA 2 A CYS", "CA 2 A ASP"),
        cif.replace("A 2 CYS", "B 2 CYS"),
        cif.replace("7.6", "8.1"),
        cif.replace("A 3 ASP STRN", "A 2 CYS STRN"),
    ]
    .into_iter()
    .enumerate()
    {
        fs::write(models.join("AF-P12345-F1-model_v6.cif"), data).unwrap();
        let out = root.join(i.to_string());
        prepare(&models, &peptides, &out).unwrap();
        let json = fs::read_to_string(out.join("ENSP00000000001.2.json")).unwrap();
        assert_eq!(json.contains(r#""secondary":"HHE""#), i == 0);
        if i > 0 {
            assert!(!json.contains("secondary"));
        }
    }
    for kind in ["HELX_RH_PI_P", "HELX_RH_3T_P"] {
        let varied = cif
            .replace(
                "A 1 ALA HELX_RH_AL_P A 2 CYS",
                "A 1 ALA HELX_RH_AL_P A 1 ALA\nA 2 CYS HELX_RH_PI_P A 2 CYS",
            )
            .replace("HELX_RH_PI_P", kind)
            .replace("STRN", "HELX_RH_AL_P");
        fs::write(models.join("AF-P12345-F1-model_v6.cif"), varied).unwrap();
        let out = root.join(kind);
        prepare(&models, &peptides, &out).unwrap();
        let json = fs::read_to_string(out.join("ENSP00000000001.2.json")).unwrap();
        assert!(json.contains(r#""secondary":"HHH""#));
    }
    fs::remove_dir_all(root).unwrap();
}
