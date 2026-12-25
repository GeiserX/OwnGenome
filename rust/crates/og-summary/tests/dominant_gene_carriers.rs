//! The sample's carrier list and the ClinVar hits: one changed copy of a gene
//! that also has a dominant condition is no carrier finding, and a call the
//! caller failed or its reads do not support is low confidence.
use og_summary::collect::carrier::{Carrier, matches_condition};
use og_summary::collect::clinvar::{Floor, Hit};
use og_summary::collect::two_hits::DeletionInputs;
use pycompat::json::Value;
use std::path::{Path, PathBuf};

const ASSETS: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets");
const GOOD: (&str, &str) = ("GT:GQ:DP:AD", "0/1:60:40:20,20");

/// One invented hit: `site` is `CHROM POS REF ALT`.
fn row(site: &str, gene: &str, condition: &str, (format, sample): (&str, &str)) -> Vec<String> {
    let s: Vec<&str> = site.split(' ').collect();
    let info = format!(
        "GENEINFO={gene}:1;CLNSIG=Pathogenic;CLNDN={condition};\
         CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts"
    );
    [
        s[0], s[1], ".", s[2], s[3], ".", "PASS", &info, format, sample,
    ]
    .map(str::to_owned)
    .to_vec()
}

/// The card of `rows`: each row as `group gene`, with its mismatch mark.
fn card(assets: &str, rows: Vec<Vec<String>>) -> Vec<(String, String, bool)> {
    let deletions = DeletionInputs {
        annotsv: Ok(None),
        annotsv_unclassified: None,
        annotsv_doubt: None,
        step35: Ok(None),
    };
    let Value::Object(card) = Carrier::read(assets, &Ok((Floor::default(), rows)), &deletions)
        .unwrap()
        .to_json()
    else {
        panic!("no card")
    };
    let mut out = Vec::new();
    for group in ["carriers", "hom_or_hemizygous", "set_aside", "uncertain"] {
        let Some(Value::Array(rows)) = card.get(group) else {
            continue;
        };
        for r in rows {
            let Value::Object(r) = r else { panic!("{r:?}") };
            let Some(Value::Str(gene)) = r.get("gene") else {
                panic!("{r:?}")
            };
            let mismatch = r.get("carrier_condition_mismatch") == Some(&Value::Bool(true));
            out.push((group.to_owned(), gene.clone(), mismatch));
        }
    }
    out
}

fn found(group: &str, gene: &str, mismatch: bool) -> (String, String, bool) {
    (group.to_owned(), gene.to_owned(), mismatch)
}

#[test]
fn one_changed_copy_of_a_dominant_gene_is_held_for_review() {
    for (site, gene, condition) in [
        ("chr12 112450004 A C", "PTPN11", "Noonan_syndrome"),
        (
            "chr21 31662004 A C",
            "SOD1",
            "Amyotrophic_lateral_sclerosis",
        ),
        ("chr2 166050004 A C", "SCN1A", "SCN1A-related_disorder"),
        ("chr19 11100004 A C", "LDLR", "not_provided"),
        ("chr13 32330004 A C", "BRCA2", "not_provided"),
    ] {
        let one = card(ASSETS, vec![row(site, gene, condition, GOOD)]);
        assert_eq!(one, [found("uncertain", gene, false)], "{condition}");
        // Two changed copies are the same finding as before.
        let both = row(site, gene, condition, ("GT:GQ:DP:AD", "1/1:60:40:0,40"));
        let [(group, _, _)] = &card(ASSETS, vec![both])[..] else {
            panic!("{gene}")
        };
        assert_ne!(group, "carriers", "{gene}");
    }
    // A recessive gene keeps its carriers.
    let cftr = row("chr7 117559593 T A", "CFTR", "Cystic_fibrosis", GOOD);
    assert_eq!(card(ASSETS, vec![cftr]), [found("carriers", "CFTR", false)]);
}

/// TREX1 lies inside ATRIP, so ClinVar names both genes for its variants.
#[test]
fn a_dominant_gene_holds_the_call_for_a_recessive_gene_it_overlaps() {
    let site = "chr3 48466700 A C";
    let genes = "ATRIP:84126|TREX1";
    for condition in ["not_provided", "ATRIP-related_disorder"] {
        assert_eq!(
            card(ASSETS, vec![row(site, genes, condition, GOOD)])
                .iter()
                .map(|(group, gene, _)| (group.as_str(), gene.as_str()))
                .collect::<Vec<_>>(),
            [("uncertain", "ATRIP"), ("uncertain", "TREX1")],
            "{condition}"
        );
    }
    // ClinVar names the recessive condition of ATRIP: that settles it.
    assert_eq!(
        card(ASSETS, vec![row(site, genes, "Seckel_syndrome", GOOD)]),
        [
            found("carriers", "ATRIP", false),
            found("uncertain", "TREX1", true)
        ]
    );
    // Not when it names a disease of TREX1 as well.
    let mixed = "Seckel_syndrome|Familial_chilblain_lupus";
    assert_eq!(
        card(ASSETS, vec![row(site, genes, mixed, GOOD)]),
        [
            found("uncertain", "ATRIP", false),
            found("uncertain", "TREX1", true)
        ]
    );
    let alone = row(site, "ATRIP", "not_provided", GOOD);
    assert_eq!(
        card(ASSETS, vec![alone]),
        [found("carriers", "ATRIP", false)]
    );
}

/// A gene with only a dominant condition is not on the carrier list, so the
/// list cannot say that one changed copy of it matters.
#[test]
fn a_dominant_gene_off_the_list_holds_the_call_too() {
    for (site, other, gene, own) in [
        (
            "chr17 68540000 A C",
            "PRKAR1A:5573",
            "FAM20A",
            "Enamel-renal_syndrome",
        ),
        ("chr12 102958000 A C", "ASCL1:429", "PAH", "Phenylketonuria"),
    ] {
        let genes = format!("{other}|{gene}");
        let one = |condition| card(ASSETS, vec![row(site, &genes, condition, GOOD)]);
        assert_eq!(one("not_provided"), [found("uncertain", gene, false)]);
        assert_eq!(one(own), [found("carriers", gene, false)], "{own}");
        let alone = row(site, gene, "not_provided", GOOD);
        assert_eq!(card(ASSETS, vec![alone]), [found("carriers", gene, false)]);
    }
}

/// A numbered type is another condition: the dominant types 1 and 4 of
/// catecholaminergic polymorphic ventricular tachycardia belong to RYR2 and
/// CALM1, and type 4 of hemochromatosis to SLC40A1.
#[test]
fn another_type_of_a_condition_is_not_the_genes_own() {
    let cpvt = "Catecholaminergic polymorphic ventricular tachycardia";
    for (gene, name, own) in [
        ("CASQ2", cpvt.to_owned(), true),
        ("CASQ2", format!("{cpvt} 2"), true),
        ("CASQ2", format!("{cpvt} 1"), false),
        ("CASQ2", format!("{cpvt} type 4"), false),
        ("TRDN", format!("{cpvt} 5"), true),
        ("TRDN", format!("{cpvt} 1"), false),
        ("HFE", "Hereditary hemochromatosis".to_owned(), true),
        ("HFE", "Hemochromatosis type 1".to_owned(), true),
        ("HFE", "Hemochromatosis type 4".to_owned(), false),
        ("RPE65", "Leber congenital amaurosis 2".to_owned(), true),
        ("RPE65", "Leber congenital amaurosis 7".to_owned(), false),
        ("GAA", "Pompe disease, late-onset".to_owned(), true),
    ] {
        assert_eq!(matches_condition(gene, ".", &name), own, "{gene}: {name}");
    }
}

/// The assets the card reads, with no dominant mark on GJB2.
fn unmarked_gjb2(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("og-summary-gjb2-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let read = |f: &str| std::fs::read_to_string(Path::new(ASSETS).join(f)).unwrap();
    std::fs::write(dir.join("acmg_sf.tsv"), read("acmg_sf.tsv")).unwrap();
    let list: String = read("carrier_genes.tsv")
        .lines()
        .map(|l| match l.starts_with("GJB2\t") {
            true => format!("{}\t.\n", l.rsplit_once('\t').unwrap().0),
            false => format!("{l}\n"),
        })
        .collect();
    std::fs::write(dir.join("carrier_genes.tsv"), list).unwrap();
    dir
}

#[test]
fn gjb2_arg75trp_is_held_on_its_recessive_name_alone() {
    let dfnb1a = "Autosomal_recessive_nonsyndromic_hearing_loss_1A";
    let dir = unmarked_gjb2("site");
    let assets = dir.to_str().unwrap();
    let arg75trp = "chr13 20189359 G A";
    for condition in [
        dfnb1a,
        "Palmoplantar_keratoderma-deafness_syndrome",
        "not_provided",
    ] {
        let hit = row(arg75trp, "GJB2", condition, GOOD);
        assert_eq!(
            card(assets, vec![hit]),
            [found("uncertain", "GJB2", true)],
            "{condition}"
        );
    }
    // The ID names the allele too, and another allele of the gene is a
    // carrier finding on this list.
    let mut by_id = row("13 20189359 G A", "GJB2", dfnb1a, GOOD);
    by_id[2] = "17011".to_owned();
    assert_eq!(
        card(assets, vec![by_id]),
        [found("uncertain", "GJB2", true)]
    );
    let other = row("chr13 20189400 G A", "GJB2", dfnb1a, GOOD);
    assert_eq!(
        card(assets, vec![other]),
        [found("carriers", "GJB2", false)]
    );
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn a_failed_genotype_or_a_skewed_share_of_reads_is_low_confidence_and_no_carrier() {
    let site = "chr7 117559593 T A";
    for (call, doubt) in [
        (GOOD, None),
        (("GT:GQ:DP:AD:FT", "0/1:60:40:20,20:PASS"), None),
        (("GT:GQ:DP:AD:FT", "0/1:60:40:20,20:LowGQ"), Some("LowGQ")),
        (("GT:GQ:DP:AD", "0/1:60:40:34,6"), Some("15.0%")),
        // A missing depth takes nothing away from the ones that are there.
        (("GT:GQ:DP:AD", "0/1:60:40:20,2,."), Some("AD 20,2,.")),
        (("GT:GQ:DP:AD", "0/1:60:40:40,0,."), Some("AD 40,0,.")),
        (("GT:GQ:DP:AD", "0/1:60:40:.,0"), Some("AD .,0")),
        (("GT:GQ:DP:AD", "0/1:60:40:.,2,8"), Some("AD .,2,8")),
        (("GT:GQ:DP:AD", "0/1:60:40:2,.,8"), Some("AD 2,.,8")),
    ] {
        let r = row(site, "CFTR", "Cystic_fibrosis", call);
        let hit = Hit::parse(&r, Floor::default()).unwrap();
        assert_eq!(hit.low_confidence, doubt.is_some(), "{call:?}");
        let said = hit.call_doubt.unwrap_or_default();
        assert!(said.contains(doubt.unwrap_or_default()), "{call:?}: {said}");
        let group = &card(ASSETS, vec![r])[0].0;
        assert_eq!(group == "carriers", doubt.is_none(), "{call:?}: {group}");
    }
}

/// The gene index answers for a symbol in any case and with spaces around it,
/// so the spelling of GENEINFO cannot let an overlap pass.
#[test]
fn an_overlap_counts_however_the_symbols_are_spelled() {
    for (site, genes, held) in [
        ("chr17 68540000 A C", "prkar1a:5573|FAM20A", "FAM20A"),
        ("chr17 68540000 A C", "FAM20A:1| PRKAR1A ", "FAM20A"),
        ("chr3 48466700 A C", "ATRIP:84126|trex1", "ATRIP"),
        ("chr3 48466700 A C", "atrip:84126|TREX1", "ATRIP"),
    ] {
        let rows = card(ASSETS, vec![row(site, genes, "not_provided", GOOD)]);
        assert!(
            rows.contains(&found("uncertain", held, false)),
            "{genes}: {rows:?}"
        );
        assert!(
            rows.iter().all(|(group, ..)| group == "uncertain"),
            "{genes}: {rows:?}"
        );
    }
    // The same spelling of a gene alone is still that gene.
    let alone = row("chr7 117559593 T A", " cftr ", "Cystic_fibrosis", GOOD);
    assert_eq!(
        card(ASSETS, vec![alone]),
        [found("carriers", "CFTR", false)]
    );
}

/// BRIP1 (familial ovarian cancer) and PROS1 (protein S deficiency) have a
/// dominant or semidominant condition that Orphanet does not give them. In
/// the others one changed copy has a reported risk of its own.
#[test]
fn one_copy_of_a_gene_with_a_known_risk_is_held_under_every_name() {
    for (site, gene, own) in [
        ("chr17 61716051 G A", "BRIP1", "Fanconi_anemia"),
        (
            "chr3 93900004 A C",
            "PROS1",
            "Severe_hereditary_thrombophilia_due_to_congenital_protein_S_deficiency",
        ),
        (
            "chr3 129435004 A C",
            "MBD4",
            "MBD4-related_tumor_predisposition_syndrome",
        ),
        ("chr8 89950004 A C", "NBN", "Nijmegen_breakage_syndrome"),
        (
            "chr1 115710004 A C",
            "CASQ2",
            "Catecholaminergic_polymorphic_ventricular_tachycardia_2",
        ),
    ] {
        for condition in ["not_provided", own, &format!("{gene}-related_disorder")] {
            assert_eq!(
                card(ASSETS, vec![row(site, gene, condition, GOOD)]),
                [found("uncertain", gene, false)],
                "{condition}"
            );
        }
    }
}

/// The disease the ACMG list gives a gene is no reason to take another type
/// of it for the condition of the carrier list.
#[test]
fn a_hit_named_for_another_type_never_becomes_a_carrier_row() {
    let cpvt = "Catecholaminergic_polymorphic_ventricular_tachycardia";
    for (site, gene, condition, want) in [
        (
            "chr1 115710004 A C",
            "CASQ2",
            format!("{cpvt}_1"),
            ("uncertain", true),
        ),
        (
            "chr1 115710004 A C",
            "CASQ2",
            format!("{cpvt}_2"),
            ("uncertain", false),
        ),
        (
            "chr6 26092004 A C",
            "HFE",
            "Hemochromatosis_type_4".to_owned(),
            ("uncertain", true),
        ),
        (
            "chr6 26092004 A C",
            "HFE",
            "Hemochromatosis_type_1".to_owned(),
            ("carriers", false),
        ),
    ] {
        assert_eq!(
            card(ASSETS, vec![row(site, gene, &condition, GOOD)]),
            [found(want.0, gene, want.1)],
            "{condition}"
        );
    }
}

/// p.Arg75Trp by its RefSeq contig, and by the names a file can give it where
/// its position is not the GRCh38 one.
#[test]
fn gjb2_arg75trp_is_known_by_its_contig_and_its_names() {
    let dir = unmarked_gjb2("names");
    let assets = dir.to_str().unwrap();
    let dfnb1a = "Autosomal_recessive_nonsyndromic_hearing_loss_1A";
    let mixed = format!("Palmoplantar_keratoderma-deafness_syndrome|{dfnb1a}");
    let elsewhere = "chr13 20763498 G A";
    for (site, id, info) in [
        ("NC_000013.11 20189359 G A", ".", ""),
        ("chr13 20189359 G A", ".", ""),
        (elsewhere, "rs104894402", ""),
        (elsewhere, "17011;rs104894402", ""),
        (elsewhere, ".", ";RS=104894402"),
        (elsewhere, ".", ";CLNHGVS=NM_004004.6:c.223C>T"),
        (elsewhere, ".", ";HGVSp=NP_003995.2:p.Arg75Trp"),
    ] {
        for condition in [dfnb1a, &mixed] {
            let mut hit = row(site, "GJB2", condition, GOOD);
            hit[2] = id.to_owned();
            hit[7] += info;
            assert_eq!(
                card(assets, vec![hit]),
                [found("uncertain", "GJB2", true)],
                "{site} {id} {info} {condition}"
            );
        }
    }
    // Another allele with an ID and names of its own is not it.
    for (id, info) in [
        ("rs80338939", ";CLNHGVS=NM_004004.6:c.35del"),
        ("170110", ";RS=1048944021"),
        (".", ";HGVSp=NP_003995.2:p.Arg75Gln"),
    ] {
        let mut hit = row(elsewhere, "GJB2", dfnb1a, GOOD);
        hit[2] = id.to_owned();
        hit[7] += info;
        assert_eq!(
            card(assets, vec![hit]),
            [found("carriers", "GJB2", false)],
            "{id} {info}"
        );
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A joined allele has no read counts of its own, and a genotype can leave
/// open how many copies have the change: neither is a carrier row.
#[test]
fn an_unresolved_call_is_no_carrier_row() {
    let joined = ";PGP_JOINED_FROM=chr7:117559593:T:A|chr7:117559594:A:C";
    for (sample, info, group, open_phase) in [
        ("0/1:60:40:20,20", "", "carriers", false),
        ("0|1:60:40:20,20", "", "carriers", false),
        ("1/.:60:40:20,20", "", "uncertain", false),
        ("0/0/1:60:40:20,20", "", "uncertain", false),
        ("0|1:60:40:.", joined, "uncertain", false),
        ("0/1:60:40:.", joined, "uncertain", true),
        ("0/0/1:60:40:.", joined, "uncertain", true),
        ("/0/1:60:40:.", joined, "uncertain", true),
    ] {
        let call = ("GT:GQ:DP:AD", sample);
        let mut hit = row("chr7 117559593 TA AC", "CFTR", "Cystic_fibrosis", call);
        hit[7] += info;
        let read = Hit::parse(&hit, Floor::default()).unwrap();
        assert_eq!(read.phase_unresolved, open_phase, "{sample} {info}");
        let rows = card(ASSETS, vec![hit]);
        assert_eq!(rows, [found(group, "CFTR", false)], "{sample} {info}");
    }
}
