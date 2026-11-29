//! The clinical assessment must survive both layouts and all presentations.
use og_summary::collect::{Group, Input, post};
use pycompat::json::{Dump, Value, dumps};
use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
};

const HEADER: &str =
    "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
const TWO: &str = "two pathogenic alleles";
const PHASE: &str = "two variants found, phase not determined; confirm with clinical testing";
const UNCLEAR: &str = "result unclear; confirm with clinical testing";

const LOCI: [&str; 18] = [
    "Auto",
    "NonOverlap",
    "normal-manta",
    "nextflow-report-manta",
    "bash-filtered",
    "fallback-manta",
    "vcf-only-overlapping-sv",
    "vcf-only-overlapping-cn3",
    "Cn0",
    "Cn1",
    "Cn2",
    "Cn3",
    "X0",
    "X1",
    "X2",
    "XWithMissingY",
    "X3",
    "Par",
];
const SHAPES: [&str; 24] = [
    "HomSnv",
    "HomIndel",
    "HomWeak",
    "HomImbalanced",
    "CleanHomWithCleanExtra",
    "CleanHomWithReferenceConflict",
    "Haploid",
    "Partial",
    "MultiAltHom",
    "OpposedPs",
    "Statistical",
    "Unphased",
    "OwnTrans",
    "OwnMixed",
    "OwnDuplicateDifferentCondition",
    "OwnOtherAnnotationOrder",
    "OwnDiscordantThird",
    "OwnUnrelated",
    "OwnUnmarked",
    "OwnForeign",
    "OwnDiseaseMismatch",
    "OwnDiseaseUnspecified",
    "OwnCombinedNoAd",
    "OwnMultiAlt",
];

struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn put(root: &Path, relative: &str, content: &str) {
    let file = root.join(relative);
    fs::create_dir_all(file.parent().unwrap()).unwrap();
    fs::write(file, content).unwrap();
}

fn indexed(file: &Path, input: &str) {
    let mut bgzf = og_io::bgzf::Writer::new(Vec::new(), std::num::NonZeroUsize::MIN).unwrap();
    bgzf.write_all(input.as_bytes()).unwrap();
    let data = bgzf.finish().unwrap();
    let index = og_io::tabix_write::build(data.as_slice()).unwrap();
    fs::write(file, data).unwrap();
    index
        .write_tbi(&file.with_extension("gz.tbi"), true)
        .unwrap();
}

fn get<'a>(value: &'a Value, path: &[&str]) -> &'a Value {
    path.iter().fold(value, |v, k| match v {
        Value::Object(fields) => fields.get(*k).unwrap_or(&Value::Null),
        _ => &Value::Null,
    })
}

fn live_card(v: &Value) -> Option<&Value> {
    match v {
        Value::Array(v) => v.iter().find_map(live_card),
        Value::Object(_) if get(v, &["id"]) == &Value::Str("clinical-filter".into()) => Some(v),
        Value::Object(fields) => fields.values().find_map(live_card),
        _ => None,
    }
}

fn observe(v: &Value, embedded: bool) -> [String; 6] {
    let json = dumps(v, &Dump::default()).unwrap();
    let summary = og_render::model::Summary::parse(&json).unwrap();
    let sf_path: &[&str] = if embedded {
        &["sections", "clinical", "data", "acmg_sf"]
    } else {
        &["sections", "acmg_sf", "data"]
    };
    let live = og_live::results::build("S", v, None).unwrap();
    [
        dumps(get(v, sf_path), &Dump::default()).unwrap(),
        dumps(get(v, &["sections", "carrier", "data"]), &Dump::default()).unwrap(),
        og_render::text::report(&summary).unwrap(),
        og_render::html::report(&summary).unwrap(),
        dumps(live_card(&live).unwrap_or(&Value::Null), &Dump::default()).unwrap(),
        dumps(get(&live, &["findings"]), &Dump::default()).unwrap(),
    ]
}

fn mark(s: &str) -> &str {
    match (s.contains(TWO), s.contains(UNCLEAR), s.contains(PHASE)) {
        (true, _, _) => "two",
        (_, true, true) => "unclear+phase",
        (_, true, _) => "unclear",
        (_, _, true) => "phase",
        _ => "absent",
    }
}

fn probe(root: &Path, locus: &str, shape: &str, failures: &mut Vec<String>) {
    fs::create_dir_all(root).unwrap();
    let x = locus.starts_with('X') || locus == "Par";
    let (chrom, pos, gene, name) = if x {
        (
            "chrX",
            if locus == "Par" { 600_000 } else { 153_730_010 },
            "ABCD1",
            "X-linked_adrenoleukodystrophy",
        )
    } else {
        ("chr1", 45_331_560, "MUTYH", "MUTYH-associated_polyposis")
    };
    let p2 = pos + 40;
    let row = |at: i128, alt: &str, gt: &str, gq: u8, ad: &str, disease: &str| {
        format!(
            "{chrom}\t{at}\t.\tA\t{alt}\t50\tPASS\tGENEINFO={gene}:1;CLNSIG=Pathogenic{disease}\tGT:GQ:DP:AD:PS\t{gt}:{gq}:40:{ad}:81\n"
        )
    };
    let named = format!(";CLNDN={name}");
    let pairlike =
        shape.starts_with("Own") || matches!(shape, "OpposedPs" | "Statistical" | "Unphased");
    let primary = match shape {
        "HomWeak" => row(pos, "T", "1/1", 8, "0,40", &named),
        "HomImbalanced" => row(pos, "T", "1/1", 60, "38,2", &named),
        "HomIndel" => row(pos, "AT", "1/1", 60, "0,40", &named),
        "Haploid" => row(pos, "T", "1", 60, "0,40", &named),
        "Partial" => row(pos, "T", "1/.", 60, "20,20", &named),
        "OwnCombinedNoAd" => row(pos, "T", "0|1", 60, ".", ";PGP_JOINED_FROM=part1|part2"),
        _ if pairlike => row(
            pos,
            "T",
            if shape == "Unphased" { "0/1" } else { "0|1" },
            60,
            "20,20",
            if shape == "OwnDiseaseUnspecified" {
                ""
            } else {
                &named
            },
        ),
        _ => row(pos, "T", "1/1", 60, "0,40", &named),
    };
    let mut hits = primary.clone();
    if shape == "OwnDuplicateDifferentCondition" {
        hits = row(
            pos,
            "T",
            "0|1",
            60,
            "20,20",
            ";CLNDN=Synthetic_other_condition",
        ) + &hits;
    } else if shape == "OwnOtherAnnotationOrder" {
        hits += &row(
            pos,
            "T",
            "0|1",
            60,
            "20,20",
            ";CLNDN=Synthetic_other_condition",
        );
    }
    let mut original = primary;
    if pairlike {
        let partner = row(
            p2,
            "G",
            if shape == "Unphased" { "0/1" } else { "1|0" },
            60,
            "20,20",
            if shape == "OwnDiseaseMismatch" {
                ";CLNDN=Synthetic_other_condition"
            } else {
                &named
            },
        );
        if shape == "OwnMultiAlt" {
            original += &row(pos, "C", "0/1", 60, "20,20", &named);
        }
        original += &partner;
        hits += &partner;
    } else if shape == "MultiAltHom" {
        let other = row(pos, "G", "0/1", 60, "20,20", &named);
        hits += &other;
        original += &other;
    } else if shape == "CleanHomWithReferenceConflict" {
        let other = row(pos, "T", "0/0", 60, "40,0", &named);
        original += &other;
        hits += &other;
    } else if shape == "CleanHomWithCleanExtra" {
        let other = row(p2, "G", "0/1", 60, "20,20", &named);
        hits += &other;
        original += &other;
    }
    let mut pair_rows = String::new();
    let phase_header = "GENE\tCHROM\tPOS_1\tREF_1\tALT_1\tPOS_2\tREF_2\tALT_2\tDISTANCE\tPHASE\tCIS_READS\tTRANS_READS\tPHASE_NOTE";
    if shape.starts_with("Own") {
        let note = if shape == "OwnUnmarked" {
            ""
        } else if shape == "OwnForeign" {
            "\tOTHER"
        } else {
            "\tS"
        };
        pair_rows = format!(
            "{phase_header}{}\n{gene}\t{chrom}\t{pos}\tA\tT\t{p2}\tA\tG\t40\ttrans\t{}\t5\tfixture{note}\n",
            if note.is_empty() {
                ""
            } else {
                "\tPGP_READ_PHASE_V1"
            },
            u8::from(shape == "OwnMixed")
        );
        if shape == "OwnDiscordantThird" || shape == "OwnUnrelated" {
            let p3 = pos + 60;
            let p4 = pos + 80;
            for (at, allele) in [(p3, "C"), (p4, "G")] {
                let extra = row(at, allele, "0/1", 60, "20,20", &named);
                original += &extra;
                hits += &extra;
            }
            let (start, end) = if shape == "OwnDiscordantThird" {
                (pos, p3)
            } else {
                (p3, p4)
            };
            let (a, b) = if shape == "OwnDiscordantThird" {
                ("T", "C")
            } else {
                ("C", "G")
            };
            for (phase, cis, trans) in [("trans", 0, 5), ("cis", 5, 0)] {
                pair_rows += &format!(
                    "{gene}\t{chrom}\t{start}\tA\t{a}\t{end}\tA\t{b}\t20\t{phase}\t{cis}\t{trans}\tfixture\tS\n"
                );
            }
        }
    }
    if shape == "Statistical" {
        hits = hits.replace("GENEINFO=", "PGP_PHASE_SOURCE=statistical;GENEINFO=");
    }
    let (start, end) = if locus == "NonOverlap" {
        (pos + 200, pos + 250)
    } else {
        (pos - 20, pos + 100)
    };
    let structural = |alt: &str, info: &str| {
        format!("{chrom}\t{start}\t.\tN\t{alt}\t.\tPASS\t{info}\tGT\t0/1\n")
    };
    let del = structural("<DEL>", &format!("SVTYPE=DEL;END={end}"));
    if locus.starts_with("vcf-only") {
        let sv = match locus {
            "vcf-only-overlapping-cn3" => structural("<CN3>", &format!("END={end}")),
            "vcf-only-svlen" => structural("<DEL>", &format!("SVLEN=-{}", end - start)),
            _ => del.clone(),
        };
        original = sv + &original;
    }
    let sv_path = match locus {
        "normal-manta" | "NonOverlap" => Some("manta/results/variants/diploidSV.vcf.gz"),
        "nextflow-report-manta" | "UnreadableManta" => Some("manta/diploidSV.vcf.gz"),
        "fallback-manta" => Some("manta2/results/variants/diploidSV.vcf.gz"),
        "bash-filtered" => Some("duphold/S_sv_filtered.vcf.gz"),
        _ => None,
    };
    if let Some(sv_file) = sv_path {
        if locus == "UnreadableManta" {
            put(root, sv_file, "truncated output");
        } else {
            put(root, sv_file, &format!("{HEADER}{del}"));
        }
    }
    if let Some(cn) = locus.strip_prefix("Cn") {
        put(
            root,
            "paralogs/S_cn_intervals.tsv",
            &format!(
                "locus\tname\tchrom\tstart\tend\tstatus\tcopies\texpected\tchange\testimate\treason\nsynthetic\tsynthetic\t{chrom}\t{start}\t{end}\tcalled\t{cn}\t2\t{}\t{cn}\t.\n",
                match cn {
                    "0" | "1" => "deletion",
                    "3" => "duplication",
                    _ => "no change",
                }
            ),
        );
    }
    if x {
        let (xx, yy) = match locus {
            "X0" => ("0", "1"),
            "X1" => ("1", "1"),
            "X3" => ("3", "0"),
            "XWithMissingY" => ("2", "NA"),
            _ => ("2", "0"),
        };
        put(
            root,
            "indexcov/indexcov-indexcov.ped",
            &format!("#sample_id\tsex\tCNchrX\tCNchrY\nS\t2\t{xx}\t{yy}\n"),
        );
    }
    if locus != "UnknownRoster" {
        put(
            root,
            "run_manifest.tsv",
            &format!(
                "run\ttools\tclinvar slivar{}\n",
                match locus {
                    "normal-manta"
                    | "NonOverlap"
                    | "nextflow-report-manta"
                    | "fallback-manta"
                    | "MissingManta"
                    | "UnreadableManta" => " manta",
                    "bash-filtered" => " duphold",
                    "DiscardedCnMeasurements" => " parascopy",
                    _ => "",
                }
            ),
        );
    }
    put(
        root,
        "clinvar/S_clinvar_hits.vcf",
        &format!("{HEADER}{hits}"),
    );
    put(root, "slivar/S_compound_het_pairs.tsv", &pair_rows);
    put(root, "clinical/S_clinical.vcf.gz", HEADER);
    indexed(
        &root.join("clinvar/S_pass.vcf.gz"),
        &format!("{HEADER}{original}"),
    );
    let mut result = post::collect(&Input {
        sample: "S".into(),
        sample_dir: root.to_str().unwrap().into(),
        declared_sex: None,
        assets: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../assets").into(),
        group: Group::All,
        tables: og_summary::collect::group_c::util::default_tables(),
    })
    .unwrap();
    let expected = matches!(locus, "Auto" | "NonOverlap" | "X2" | "XWithMissingY")
        && matches!(
            shape,
            "HomSnv"
                | "HomIndel"
                | "CleanHomWithCleanExtra"
                | "OwnTrans"
                | "OwnMixed"
                | "OwnDuplicateDifferentCondition"
                | "OwnOtherAnnotationOrder"
                | "OwnUnrelated"
        );
    for embedded in [true, false] {
        if !embedded
            && let Value::Object(summary) = &mut result
            && let Some(Value::Object(sections)) = summary.get_mut("sections")
        {
            sections.shift_remove("clinical");
        }
        let views = observe(&result, embedded);
        let marks = views.each_ref().map(|s| mark(s));
        println!(
            "R5\t{locus}/{shape}/{}\t{}\t{}",
            if embedded { "embedded" } else { "standalone" },
            if expected { "two" } else { "provisional" },
            marks.join(",")
        );
        let contradiction = matches!(
            shape,
            "CleanHomWithReferenceConflict" | "MultiAltHom" | "OwnDiscordantThird"
        );
        if marks[1..].iter().any(|&seen| seen != marks[0])
            || if expected {
                marks[0] != "two"
            } else if contradiction {
                !matches!(marks[0], "unclear" | "unclear+phase")
            } else {
                !matches!(marks[0], "phase" | "unclear" | "unclear+phase")
            }
        {
            failures.push(format!("{locus}/{shape}/{embedded}: {marks:?}"));
        }
    }
}

#[test]
fn all_432_shape_and_locus_cases_on_both_layouts() {
    let dir =
        Scratch(std::env::temp_dir().join(format!("og-evidence-matrix-{}", std::process::id())));
    let mut failures = Vec::new();
    for (i, locus) in LOCI.into_iter().enumerate() {
        for (j, shape) in SHAPES.into_iter().enumerate() {
            probe(&dir.0.join(format!("{i}-{j}")), locus, shape, &mut failures);
        }
    }
    assert!(
        failures.is_empty(),
        "{} mismatches\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn missing_and_unreadable_producers_and_svlen_are_not_negative_evidence() {
    let dir =
        Scratch(std::env::temp_dir().join(format!("og-evidence-missing-{}", std::process::id())));
    let mut failures = Vec::new();
    for locus in [
        "UnknownRoster",
        "MissingManta",
        "UnreadableManta",
        "DiscardedCnMeasurements",
        "vcf-only-svlen",
    ] {
        for shape in ["HomSnv", "OwnTrans"] {
            probe(
                &dir.0.join(format!("{locus}-{shape}")),
                locus,
                shape,
                &mut failures,
            );
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
