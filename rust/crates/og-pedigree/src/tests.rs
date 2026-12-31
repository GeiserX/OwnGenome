use super::*;

fn lines(text: &str) -> Vec<String> {
    text.split_inclusive('\n').map(str::to_owned).collect()
}

fn members(text: &str) -> (Members, Vec<String>) {
    let (rows, errors) = parse_pedigree("p.tsv", &lines(text));
    assert!(errors.is_empty(), "{errors:?}");
    build_members(&rows, &HashMap::new(), "p.tsv", "the samplesheet")
}

/// The expected relatedness of each relation; `og family check` reads it
/// (rust/crates/og-steps/tests/family_report.rs checks the verdicts).
#[test]
fn expected_relatedness() {
    let (m, errors) = members(
        "sample\tfather\tmother\tpartner\n\
         gp\t.\t.\t.\ngm\t.\t.\t.\n\
         f\tgp\tgm\t.\nu\tgp\tgm\t.\nm\t.\t.\tf\nw\t.\t.\t.\nw2\t.\t.\t.\n\
         a\tf\tm\t.\nb\tf\tm\t.\nh\tf\tw\t.\nc\tu\tw2\t.\n",
    );
    assert!(errors.is_empty(), "{errors:?}");
    let mut kin = Kinship::new(&m);
    for (x, y, want, label) in [
        ("a", "f", 0.5, "parent-child"),
        ("a", "b", 0.5, "full siblings"),
        ("a", "h", 0.25, "half siblings"),
        ("a", "gp", 0.25, "second degree"),
        ("a", "c", 0.125, "third degree"),
        ("f", "m", 0.0, "partners"),
        ("m", "w", 0.0, "unrelated"),
    ] {
        let got = 2.0 * kin.phi(x, y);
        assert!((got - want).abs() < 1e-9, "{x} {y}: {got}");
        assert_eq!(declared_relationship(x, y, &m, got), label, "{x} {y}");
    }
}

#[test]
fn pedigree_problems_are_named() {
    let (_, e) = parse_pedigree("p.tsv", &lines("kid\tdad\n"));
    assert!(
        e[0].contains("must be a header with a 'sample' column"),
        "{e:?}"
    );
    let (_, e) = parse_pedigree("p.tsv", &lines("sample\tcolour\n"));
    assert_eq!(
        e[0],
        "p.tsv: unknown column colour; the columns are family, sample, sex, father, mother, partner"
    );
    let (_, e) = parse_pedigree("p.tsv", &[]);
    assert_eq!(e, ["p.tsv is empty"]);

    let all = |text: &str| {
        let (rows, _) = parse_pedigree("p.tsv", &lines(text));
        build_members(&rows, &HashMap::new(), "p.tsv", "the samplesheet").1
    };
    let e = all("sample\tsex\tfather\nkid\tmale\tmum\nmum\tfemale\t.\n");
    assert_eq!(e, ["'mum' is the father of 'kid' but its sex is female"]);
    let e = all("sample\tfather\nkid\tkid\n");
    assert_eq!(e, ["p.tsv line 2: 'kid' is named as its own father"]);
    let e = all("sample\tfather\na\tb\nb\ta\n");
    assert!(
        e.iter().all(|l| l.contains("among its own ancestors")) && e.len() == 2,
        "{e:?}"
    );
    let e = all("sample\nkid\nkid\n");
    assert_eq!(
        e,
        ["p.tsv line 3: sample 'kid' has a second row; each person has one"]
    );

    let (rows, _) = parse_pedigree("p.tsv", &lines("sample\tsex\nkid\tmale\n"));
    let declared: HashMap<String, String> = [("kid".to_owned(), "female".to_owned())].into();
    let (_, e) = build_members(&rows, &declared, "p.tsv", "the samplesheet");
    assert_eq!(
        e,
        ["p.tsv line 2: the pedigree says 'kid' is male, the samplesheet says female"]
    );
}

#[test]
fn unnamed_relatives_get_a_member() {
    let (m, errors) = members("sample\tsex\tfather\tmother\nkid\tmale\tdad\tmum\n");
    assert!(errors.is_empty());
    assert_eq!(m.keys().collect::<Vec<_>>(), ["kid", "dad", "mum"]);
    assert_eq!(m["dad"].sex.as_deref(), Some("male"));
    assert!(!m["dad"].row && m["kid"].row);
}

#[test]
fn families_split_by_column() {
    let (rows, _) = parse_pedigree(
        "p.tsv",
        &lines("family\tsample\tfather\nfa\tkid\tdad\nfa\tdad\t.\nfb\tx\t.\n"),
    );
    let (f, e) = split_families(&rows, "p.tsv");
    assert!(e.is_empty(), "{e:?}");
    assert_eq!(
        f.keys().cloned().collect::<Vec<_>>(),
        [Some("fa".to_owned()), Some("fb".to_owned())]
    );
    assert_eq!(f[&Some("fa".to_owned())].len(), 2);
    let (rows, _) = parse_pedigree("p.tsv", &lines("family\tsample\nfa\tkid\n\tdad\n"));
    let (_, e) = split_families(&rows, "p.tsv");
    assert!(!e.is_empty());
}

/// The name given and every name in the file are checked before a family is
/// taken out of it.
#[test]
fn a_new_family_name_is_refused_wherever_it_stands() {
    let dir = std::env::temp_dir().join(format!("og-pedigree-new-name-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("p.tsv");
    let path = file.to_str().unwrap();
    let ask = |text: &str, family: Option<&str>| {
        std::fs::write(path, text).unwrap();
        family_rows(path, family, None).map_err(|d| d.lines.join("|"))
    };
    let dot = |name: &str, instead: &str| {
        format!(
            "family name '{name}' may not start with '.', because that hides the family's folder: remove the dot, \
             for example '{instead}'"
        )
    };
    let two = "family\tsample\ngood\tA\n.fa\tB\n";
    let in_file = format!("{path} line 3: {}", dot(".fa", "fa"));
    for family in [None, Some("good")] {
        assert_eq!(ask(two, family).unwrap_err(), in_file, "{family:?}");
    }
    let one = "sample\nA\nB\n";
    for (name, instead) in [(".fa", "fa"), ("..", "family"), (".-x", "x")] {
        assert_eq!(ask(one, Some(name)).unwrap_err(), dot(name, instead));
        assert_eq!(ask(two, Some(name)).unwrap_err(), dot(name, instead));
    }
    let slash = ask(two, Some("f/a")).unwrap_err();
    assert!(slash.contains("may hold only letters"), "{slash}");
    for (head, column) in [
        ("sample\tSample", "sample"),
        ("##family\tsample\tfamily", "family"),
    ] {
        let said = ask(&format!("{head}\nA\tB\tA\n"), None).unwrap_err();
        let want = format!("{path}: the column '{column}' is in the header twice: keep one");
        assert!(said.contains(&want), "{said}");
        // Every other reader of the file says the same.
        assert!(read_pedigree(path).unwrap().1.contains(&want), "{column}");
        assert!(layout::load(&file).unwrap_err().contains(&want), "{column}");
    }
    let table = "sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced";
    let row = "kid\tmale\tdad\t\t\tyes\tyes";
    std::fs::write(path, format!("{table}\n{row}\n")).unwrap();
    assert_eq!(
        read_members(path).unwrap()["kid"].father.as_deref(),
        Some("dad")
    );
    let want = format!("{path}: the column 'father' is in the header twice: keep one");
    let mixed = table.replace("father", "Father\tfather");
    for text in [
        format!("{table}\tfather\n{row}\t\n"),
        format!("{mixed}\nkid\tmale\tdad\t\t\t\tyes\tyes\ndad\tmale\t\t\t\t\tyes\tyes\n"),
    ] {
        std::fs::write(path, text).unwrap();
        assert_eq!(read_members(path).unwrap_err().lines, [want.as_str()]);
        assert_eq!(layout::load(&file).unwrap_err(), want);
    }
    // One column in other letters is still the column.
    let other = table.replace("father", " Father");
    std::fs::write(path, format!("{other}\n{row}\n")).unwrap();
    let (people, _) = layout::load(&file).unwrap();
    assert_eq!(people["kid"].father.as_deref(), Some("dad"));
    for name in ["_fa", "f.a", "0"] {
        assert!(ask(one, Some(name)).is_ok(), "{name}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// An entry that cannot be read closes the results folder itself; the names
/// before and after it are kept.
#[test]
fn an_entry_that_cannot_be_read_closes_the_folder() {
    let root = std::path::Path::new("results");
    for fails in [true, false] {
        let mut entries: Vec<std::io::Result<std::ffi::OsString>> =
            vec![Ok("kid".into()), Ok("a b".into()), Ok("adult".into())];
        if fails {
            entries.insert(1, Err(std::io::Error::other("cut")));
        }
        let mut closed = Vec::new();
        let open = gate::named(root, entries.into_iter(), &mut closed);
        let open: Vec<&str> = open.iter().map(|(n, _)| n.as_str()).collect();
        assert_eq!(open, ["adult", "kid"], "{fails}");
        assert_eq!(closed.iter().any(|d| d == root), fails);
    }
}

#[test]
fn family_name_collision_ignores_missing_relatives() {
    let dir = std::env::temp_dir().join(format!("og-pedigree-family-name-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let pedigree = dir.join("pedigree.tsv");
    let path = pedigree.to_str().unwrap();
    std::fs::write(
        path,
        "sample\tfather\tmother\tpartner\nA\t 0 \t0\tB\nB\t.\t-9\t0\n",
    )
    .unwrap();

    let (name, rows) = family_rows(path, Some("0"), None).expect("0 means a relative is missing");
    assert_eq!(name.as_deref(), Some("0"));
    let (members, errors) = build_members(&rows, &HashMap::new(), path, "test");
    assert!(errors.is_empty(), "{errors:?}");
    assert_eq!(
        members.keys().map(String::as_str).collect::<Vec<_>>(),
        ["A", "B"]
    );
    assert!(
        members
            .values()
            .all(|member| member.parents().next().is_none())
    );
    assert_eq!(members["A"].partner.as_deref(), Some("B"));
    assert!(members["B"].partner.is_none());

    std::fs::write(
        path,
        "sample\tfather\tmother\tpartner\nA\t dad \tmom\tpartner-only\n",
    )
    .unwrap();
    for name in ["A", "dad", "mom", "partner-only"] {
        let error = family_rows(path, Some(name), None).unwrap_err();
        assert_eq!(error.code, 2);
        assert_eq!(
            error.lines,
            [format!(
                "{path} line 2: the family name '{name}' is also a person's name; its folder would be the \
                 sample's. Give the family another name"
            )]
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn par_is_bed() {
    let dir = std::env::temp_dir().join(format!("og-pedigree-par-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let p = dir.join("par.bed");
    std::fs::write(&p, "chrX\t10\t20\nshort\n").unwrap();
    let par = Par::read(p.to_str()).unwrap();
    assert!(!par.contains("chrX", 10) && par.contains("chrX", 11) && par.contains("chrX", 20));
    assert!(!par.contains("chrX", 21) && !par.contains("chrY", 15));
    // A span shares a base with it when it touches positions 11 to 20.
    assert!(!par.overlaps("chrX", 1, 10) && par.overlaps("chrX", 1, 11));
    assert!(par.overlaps("chrX", 20, 30) && !par.overlaps("chrX", 21, 30));
    assert!(par.overlaps("chrX", 1, 100), "a span that crosses it");
    assert!(!par.overlaps("chrY", 1, 100));
    assert!(par.lists("chrX") && !par.lists("chrY") && !par.lists("X"));
    assert!(Par::read(None).unwrap().is_empty());
    std::fs::write(&p, "chrX\tten\t20\n").unwrap();
    assert!(Par::read(p.to_str()).is_err());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn distantly_related_partners_do_not_say_unrelated() {
    let mut members = Members::new();
    members.insert(
        "A".into(),
        Member {
            partner: Some("B".into()),
            ..Member::default()
        },
    );
    members.insert(
        "B".into(),
        Member {
            partner: Some("A".into()),
            ..Member::default()
        },
    );
    assert_eq!(
        declared_relationship("A", "B", &members, 0.03125),
        "partners"
    );
    assert_eq!(
        declared_relationship("A", "B", &members, 0.125),
        "partners, third degree"
    );
}

#[test]
fn relatives_beyond_third_degree_are_not_declared_unrelated() {
    // d and e are first cousins once removed (1/16), e and f second
    // cousins (1/32): below the third-degree bin, still relatives.
    let (m, errors) = members(
        "sample\tfather\tmother\tpartner\n\
         gp\t.\t.\t.\ngm\t.\t.\t.\n\
         a\tgp\tgm\t.\nb\tgp\tgm\t.\n\
         c\ta\t.\t.\nd\t.\tb\t.\ne\tc\t.\t.\nf\t.\td\t.\n",
    );
    assert!(errors.is_empty(), "{errors:?}");
    let mut kin = Kinship::new(&m);
    for (x, y, want) in [("d", "e", 0.0625), ("e", "f", 0.03125)] {
        let got = 2.0 * kin.phi(x, y);
        assert!((got - want).abs() < 1e-9, "{x} {y}: {got}");
        assert_eq!(
            declared_relationship(x, y, &m, got),
            "fourth degree or more distant",
            "{x} {y}"
        );
    }
}
