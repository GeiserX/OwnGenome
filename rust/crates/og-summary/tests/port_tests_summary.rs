//! The collector cases from tests/test_collect_summary.py. The section map
//! lives in the PR alongside the cases already covered by owning crates.

#[path = "port_tests_summary_support/port_tests_summary_fixtures.rs"]
mod fixtures;

use fixtures::*;
use pycompat::json::{Dump, Value, dumps, loads};
use std::fs;

fn at<'a>(value: &'a Value, path: &str) -> &'a Value {
    path.split('.').fold(value, |value, key| match value {
        Value::Object(entries) => entries
            .get(key)
            .unwrap_or_else(|| panic!("missing {key} in {path}")),
        Value::Array(items) => &items[key.parse::<usize>().unwrap()],
        _ => panic!("cannot read {key} in {path}: {value:?}"),
    })
}

fn section<'a>(summary: &'a Value, key: &str) -> &'a Value {
    at(summary, &format!("sections.{key}"))
}

fn data<'a>(summary: &'a Value, key: &str) -> &'a Value {
    at(section(summary, key), "data")
}

fn expect(value: &Value, path: &str, json: &str) {
    assert_eq!(at(value, path), &loads(json).unwrap(), "{path}");
}

#[test]
fn bash_and_nextflow_folders_read_the_same_kinds_of_results() {
    let bash = Sample::new("bash", "S");
    put_bash(&bash);
    let summary = bash.collect();
    let clinvar = data(&summary, "clinvar");
    expect(clinvar, "count", "3");
    expect(clinvar, "hits.0.gene", r#""GENEB""#);
    expect(clinvar, "hits.1.gene", r#""GENEA""#);
    expect(clinvar, "hits.2.gene", r#""GENEC""#);
    assert_eq!(
        at(clinvar, "by_stars"),
        &loads(r#"{"4":0,"3":1,"2":0,"1":1,"0":1}"#).unwrap()
    );
    expect(data(&summary, "coverage"), "mean_depth", "29.5");
    expect(data(&summary, "sex_check"), "inferred_sex", r#""female""#);
    assert_eq!(
        data(&summary, "variants"),
        &loads(r#"{"total":3,"pass":2,"snps":2,"indels":1,"pass_alt_gt":2}"#).unwrap()
    );
    expect(data(&summary, "prs"), "scores.0.pgs_id", r#""PGS000018""#);
    expect(data(&summary, "prs"), "scores.1.pgs_id", r#""PGS000014""#);
    expect(data(&summary, "cpic"), "non_normal", "1");
    expect(data(&summary, "cpic"), "unclassified", "1");
    expect(&summary, "cyp2d6.agree", "true");
    expect(data(&summary, "mito"), "pass", "5");
    expect(data(&summary, "mito"), "heteroplasmic", "3");
    expect(
        data(&summary, "cpsr"),
        "classification",
        r#"{"VUS":2,"Likely_Pathogenic":1}"#,
    );

    let nextflow = Sample::new("nextflow", "S");
    put_nextflow(&nextflow);
    let summary = nextflow.collect();
    expect(section(&summary, "roh"), "state", r#""ok""#);
    expect(
        data(&summary, "roh"),
        "autosomal_over_5mb",
        r#"[{"region":"chr2:1-6000001","mb":6.0}]"#,
    );
    expect(data(&summary, "coverage"), "mean_depth", "31.25");
    expect(
        data(&summary, "hla"),
        "loci.0.alleles",
        r#"["B*07:02:01","B*08:01:01"]"#,
    );
    expect(data(&summary, "pharmcat"), "version", r#""3.2.0""#);
}

#[test]
fn the_run_status_distinguishes_stale_current_failed_and_missing() {
    let stale = Sample::new("stale", "S");
    put_stale(&stale);
    let summary = stale.collect();
    expect(section(&summary, "slivar"), "state", r#""stale""#);
    assert!(
        matches!(at(section(&summary,"slivar"), "note"), Value::Str(s) if s.contains("earlier run"))
    );
    expect(section(&summary, "roh"), "state", r#""ok""#);
    expect(section(&summary, "clinvar"), "state", r#""ok""#);
    expect(&summary, "run.declared_sex", r#""male""#);
    assert!(string(section(&summary, "slivar"), "note").contains("skipped"));
    fs::remove_file(stale.path(RUN)).unwrap();
    let summary = stale.collect();
    let Value::Object(sections) = at(&summary, "sections") else {
        panic!("missing sections")
    };
    assert!(
        sections
            .values()
            .all(|section| string(section, "state") != "stale")
    );

    let failed = Sample::new("failed", "S");
    put_failed(&failed);
    let summary = failed.collect();
    expect(section(&summary, "telomere"), "state", r#""failed""#);
    assert!(string(section(&summary, "telomere"), "note").contains("step 10 failed"));
    expect(section(&summary, "roh"), "state", r#""missing""#);
    expect(&summary, "cyp2d6.calls.pypgx", r#""failed (step 32)""#);
}

#[test]
fn malformed_gzip_is_unreadable_and_plain_text_with_a_gz_suffix_is_readable() {
    let d = Sample::new("gzip", "S");
    put_bash(&d);
    let name = "vcf/S.vcf.gz";
    for (case, bytes) in damaged_vcfs(&d, name) {
        d.put(name, bytes);
        let summary = d.collect();
        assert_eq!(
            string(section(&summary, "variants"), "state"),
            "unreadable",
            "{case}",
        );
        expect(data(&summary, "clinvar"), "count", "3");
    }
    d.put(
        name,
        format!("{VCF}chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n"),
    );
    expect(data(&d.collect(), "variants"), "total", "1");
}

/// A HIGH-impact record of a genotyping array whose allele the cDNA read
/// check flagged is held for both reasons, with the read counts. Without a
/// flag it keeps the array reason alone.
#[test]
fn an_array_high_impact_record_keeps_the_cdna_evidence() {
    const ARRAY: &str = "Genotyping array call. Confirm with clinical testing";
    let d = Sample::new("array-high-cdna", "S");
    d.put(
        CLINVAR,
        format!("{VCF}chr13\t32340300\t1\tG\tA\t50\tPASS\tGENEINFO=BRCA2:675;CLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel\tGT:GQ:DP:AD\t0/1:50:30:15,15\n"),
    );
    let header = VCF.replacen("#CHROM", "##PGP_SOURCE=genotyping_array\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|MAX_AF\">\n#CHROM", 1);
    d.gzip(CLINICAL_VCF, &format!("{header}chr13\t32340300\t.\tG\tA\t50\tPASS\tCSQ=A|stop_gained|HIGH|BRCA2|0.0001\tGT:GQ:DP:AD\t0/1:50:30:15,15\n"));
    let evidence = |d: &Sample| {
        let summary = d.collect();
        let sf = at(data(&summary, "clinical"), "acmg_sf");
        ["high_impact", "not_reported"]
            .iter()
            .flat_map(|k| array(sf, k))
            .find(|x| matches!(x, Value::Object(o) if o.contains_key("consequence")))
            .map(|x| string(x, "call_evidence").to_owned())
            .expect("the HIGH-impact record")
    };
    assert_eq!(evidence(&d), ARRAY);
    d.put("clinvar/S_clinvar_cdna_check.tsv", "chrom\tpos\tref\talt\talt_reads\talt_clipped\tref_reads\tref_clipped\tcdna_check\tcdna_note\nchr13\t32340300\tG\tA\t9\t8\t11\t0\tflagged\tpossible cDNA/transgene contamination: check the reads\n");
    let both = evidence(&d);
    assert!(
        both.starts_with("Genotyping array call. The cDNA read check flagged this allele"),
        "{both}"
    );
    assert!(both.contains("8 of the 9 reads"), "{both}");
}

#[test]
fn clinvar_cdna_checks_match_the_exact_allele() {
    let d = Sample::new("cdna-join", "S");
    put_bash(&d);
    d.put("clinvar/S_clinvar_cdna_check.tsv", "chrom\tpos\tref\talt\talt_reads\talt_clipped\tref_reads\tref_clipped\tcdna_check\tcdna_note\nchr1\t10\tC\tT\t9\t8\t11\t0\tflagged\tpossible cDNA/transgene contamination: check the reads\nchr1\t20\tT\tA\t9\t0\t0\t0\tclear\t\n");
    let summary = d.collect();
    let cv = data(&summary, "clinvar");
    expect(cv, "cdna_flagged", "1");
    expect(cv, "hits.1.cdna.check", r#""flagged""#);
    assert!(string(cv, "hits.1.cdna.note").starts_with("possible cDNA"));
    for i in [0, 2] {
        expect(cv, &format!("hits.{i}.cdna.check"), r#""not_checked""#);
        expect(
            cv,
            &format!("hits.{i}.cdna.note"),
            r#""not in the read-check table""#,
        );
    }
}

#[test]
fn indexed_vep_maps_frequencies_and_rsids_to_the_hit_allele() {
    let d = Sample::new("clinvar-vep", "S");
    let hits = put_clinvar_quality(&d);

    let summary = d.collect();
    let cv = data(&summary, "clinvar");
    expect(cv, "count", "2");
    expect(cv, "low_confidence", "2");
    expect(cv, "by_stars", r#"{"4":0,"3":1,"2":0,"1":1,"0":0}"#);
    expect(cv, "frequency.source", r#""vep/S_vep.vcf.gz""#);
    expect(cv, "frequency.note", "null");
    let Value::Array(found) = at(cv, "hits") else {
        panic!("missing ClinVar hits")
    };
    assert_eq!(found.len(), 4);
    for (gene, af, rsids, low, common, gq, dp) in [
        ("GENEA", "0.03", r#"["rs123"]"#, "true", "true", "12", "6"),
        (
            "GENEB",
            "0.0002",
            r#"["rs9","rs77"]"#,
            "false",
            "false",
            "50",
            "40",
        ),
        ("GENEC", "0.0001", "[]", "false", "false", "45", "35"),
        ("GENED", "null", "[]", "true", "false", "null", "null"),
    ] {
        let hit = row(cv, "hits", "gene", gene);
        expect(hit, "af", af);
        expect(hit, "rsids", rsids);
        expect(hit, "low_confidence", low);
        expect(hit, "common", common);
        expect(hit, "gq", gq);
        expect(hit, "dp", dp);
    }
    let common = row(cv, "hits", "gene", "GENEA");
    expect(common, "gnomad_exome_af", "0.03");
    expect(common, "gnomad_genome_af", "0.02");

    let mut hit_rows = Vec::new();
    og_clinvar::hits::hits(hits.as_bytes(), &mut hit_rows).unwrap();
    let hit_rows = String::from_utf8(hit_rows).unwrap();
    let mut columns: Vec<_> = hit_rows
        .lines()
        .map(|line| {
            let cells: Vec<_> = line.split('\t').collect();
            (cells[6], cells[10], cells[11], cells[12])
        })
        .collect();
    columns.sort_unstable();
    assert_eq!(
        columns,
        [
            ("GENEA", "6", "12", "yes"),
            ("GENEB", "40", "50", "no"),
            ("GENEC", "35", "45", "no"),
            ("GENED", ".", ".", "yes"),
        ]
    );

    let history = "history/20200101T000000/summary.json";
    let mut old = summary.clone();
    let Value::Object(root) = &mut old else {
        unreachable!()
    };
    let Some(Value::Object(sections)) = root.get_mut("sections") else {
        unreachable!()
    };
    let Some(Value::Object(clinvar)) = sections.get_mut("clinvar") else {
        unreachable!()
    };
    let Some(Value::Object(clinvar_data)) = clinvar.get_mut("data") else {
        unreachable!()
    };
    let Some(Value::Array(rows)) = clinvar_data.get_mut("hits") else {
        unreachable!()
    };
    for hit in rows.iter_mut() {
        let Value::Object(row) = hit else {
            unreachable!()
        };
        assert!(row.shift_remove("rsids").is_some());
    }
    d.put(history, dumps(&old, &Dump::default()).unwrap());
    expect(&d.collect(), "new_since.sections", "[]");

    let reclassified = hits.replacen("CLNSIG=Pathogenic", "CLNSIG=Likely_pathogenic", 1);
    d.put(CLINVAR, reclassified);
    expect(&d.collect(), "new_since.sections", r#"["clinvar"]"#);
    fs::remove_file(d.path(history)).unwrap();

    let zero = hits.replace("GQ=30,DP=10", "GQ=0,DP=0");
    d.put(CLINVAR, &zero);
    let mut zero_rows = Vec::new();
    og_clinvar::hits::hits(zero.as_bytes(), &mut zero_rows).unwrap();
    let zero_rows = String::from_utf8(zero_rows).unwrap();
    assert_eq!(
        zero_rows
            .lines()
            .filter(|line| line.ends_with("\tyes"))
            .count(),
        1
    );
    assert!(
        zero_rows
            .lines()
            .any(|line| line.contains("\tGENED\t") && line.ends_with("\tyes"))
    );
    expect(data(&d.collect(), "clinvar"), "count", "3");
    expect(data(&d.collect(), "clinvar"), "low_confidence", "1");
    fs::remove_file(d.path(&format!("{VEP}.tbi"))).unwrap();
    let no_index = d.collect();
    let cv = data(&no_index, "clinvar");
    assert!(matches!(at(cv, "frequency.note"), Value::Str(s) if s.contains("no .tbi")));
    fs::remove_dir_all(d.path("vep")).unwrap();
    let no_vep = d.collect();
    for cv in [cv, data(&no_vep, "clinvar")] {
        assert_eq!(array(cv, "hits").len(), 4);
        for i in 0..4 {
            expect(cv, &format!("hits.{i}.af"), "null");
            expect(cv, &format!("hits.{i}.rsids"), "[]");
        }
    }
}

#[test]
fn either_clinvar_call_floor_marks_a_hit_as_low_confidence() {
    let d = Sample::new("clinvar-one-floor", "S");
    let vcf = VCF.replacen("#CHROM", "##PGP_CALL_FLOOR=GQ=30,DP=10\n#CHROM", 1);
    d.put(
        CLINVAR,
        format!(
            "{vcf}chr1\t100\t.\tC\tT\t50\tPASS\tGENEINFO=GENEA:11;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter\tGT:GQ:DP\t0/1:20:40\n\
             chr1\t200\t.\tG\tA\t50\tPASS\tGENEINFO=GENEB:22;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter\tGT:GQ:DP\t0/1:50:8\n"
        ),
    );
    let summary = d.collect();
    let cv = data(&summary, "clinvar");
    for (gene, gq, dp) in [("GENEA", "20", "40"), ("GENEB", "50", "8")] {
        let hit = row(cv, "hits", "gene", gene);
        expect(hit, "gq", gq);
        expect(hit, "dp", dp);
        assert_eq!(at(hit, "low_confidence"), &Value::Bool(true), "{gene}");
    }
}

#[test]
fn cpsr_preserves_genotype_and_mode_of_inheritance() {
    let d = Sample::new("cpsr-inheritance", "S");
    d.gzip(
        "cpsr/S.cpsr.grch38.classification.tsv.gz",
        concat!(
            "VAR_ID\tSYMBOL\tCLASSIFICATION\tASSERTION_AUTHORITY\tGENOTYPE\tCPG_MOI\n",
            "1_100_A_G\tMUTYH\tPathogenic\tClinVar\theterozygous\tAR\n",
        ),
    );
    let summary = d.collect();
    let cpsr = data(&summary, "cpsr");
    expect(cpsr, "plp.0.genotype", r#""heterozygous""#);
    expect(cpsr, "plp.0.inheritance", r#""AR""#);
}

#[test]
fn cpsr_compares_both_class_columns_and_joins_its_read_checks() {
    let d = Sample::new("cpsr", "S");
    put_cpsr(&d);
    let summary = d.collect();
    let cpsr = data(&summary, "cpsr");
    expect(
        cpsr,
        "classification",
        r#"{"Pathogenic":1,"Likely Pathogenic":2,"Benign":1,"VUS":1}"#,
    );
    expect(cpsr, "final_plp_own_benign", "2");
    expect(cpsr, "low_confidence", "1");
    expect(cpsr, "cdna_flagged", "1");
    for (i, gene, check) in [
        (0, "BRCA2", "clear"),
        (1, "BRCA1", "not_checked"),
        (2, "MSH2", "flagged"),
    ] {
        expect(cpsr, &format!("plp.{i}.gene"), &format!("\"{gene}\""));
        expect(
            cpsr,
            &format!("plp.{i}.cdna.check"),
            &format!("\"{check}\""),
        );
    }
    // APC's final class is ClinVar's Benign: only CPSR's own rules call it
    // P/LP, so it is a disagreement and not a P/LP row.
    assert_eq!(array(cpsr, "plp").len(), 3);
    expect(cpsr, "disagreements.2.gene", r#""APC""#);
    expect(cpsr, "disagreements.2.cdna.check", r#""not_checked""#);
    expect(cpsr, "plp.1.low_confidence", "true");
    expect(cpsr, "disagreements.0.acmg_codes", r#""BA1""#);
    expect(cpsr, "disagreements.1.acmg_codes", r#""BS1""#);
    expect(cpsr, "disagreements.2.acmg_codes", r#""PVS1,PM2""#);
    let disagreements = array(cpsr, "disagreements");
    assert_eq!(disagreements.len(), 3);
    assert_eq!(
        disagreements
            .iter()
            .map(|item| (
                string(item, "gene"),
                string(item, "clinvar"),
                string(item, "cpsr")
            ))
            .collect::<Vec<_>>(),
        [
            ("BRCA2", "Pathogenic", "Benign"),
            ("BRCA1", "Likely Pathogenic", "Likely Benign"),
            ("APC", "Benign", "Pathogenic"),
        ]
    );
    expect(&summary, "databases.cpsr_clinvar_release", r#""20250309""#);

    d.put(
        CLINVAR,
        VCF.replacen("#CHROM", "##PGP_CALL_FLOOR=GQ=0,DP=0\n#CHROM", 1),
    );
    expect(data(&d.collect(), "cpsr"), "low_confidence", "0");

    d.gzip("cpsr/S.cpsr.grch38.classification.tsv.gz", "VAR_ID\tSYMBOL\tCLASSIFICATION\n13_32340300_G_A\tBRCA2\tPathogenic\n5_112800000_T_C\tAPC\tBenign\n");
    let summary = d.collect();
    expect(data(&summary, "cpsr"), "disagreements", "[]");
    expect(data(&summary, "cpsr"), "own_class_column", "null");
}

#[test]
fn cpsr_counts_only_final_plp_rows_as_plp() {
    let d = Sample::new("cpsr-final-class", "S");
    d.gzip(
        "cpsr/S.cpsr.grch38.classification.tsv.gz",
        "VAR_ID\tGENOMIC_CHANGE\tSYMBOL\tCLINVAR_CLASSIFICATION\tCPSR_CLASSIFICATION\tACMG_CODE\tASSERTION_AUTHORITY\tCLASSIFICATION\tDP_CONTROL\n\
         5_112800000_T_C\t5:g.112800000T>C\tAPC\tBenign\tLikely Pathogenic\tPVS1\tClinVar\tBenign\t5\n",
    );
    d.put(
        CLINVAR,
        VCF.replacen("#CHROM", "##PGP_CALL_FLOOR=GQ=30,DP=10\n#CHROM", 1),
    );
    let summary = d.collect();
    let cpsr = data(&summary, "cpsr");
    // Below the depth floor, but its final class is Benign: not a P/LP row.
    expect(cpsr, "plp", "[]");
    expect(cpsr, "low_confidence", "0");
    expect(cpsr, "disagreements.0.gene", r#""APC""#);
    expect(cpsr, "disagreements.0.final", r#""Benign""#);
    expect(cpsr, "disagreements.0.low_confidence", "true");
}

#[test]
fn read_backed_phase_is_kept_in_both_folder_layouts() {
    for (name, nextflow, total, counts) in [
        (
            "pairs-bash",
            false,
            "3",
            r#"{"trans":1,"cis":1,"unknown":1}"#,
        ),
        (
            "pairs-nextflow",
            true,
            "1",
            r#"{"trans":1,"cis":0,"unknown":0}"#,
        ),
    ] {
        let d = Sample::new(name, "S");
        put_comphet(&d, nextflow);
        let summary = d.collect();
        let slivar = data(&summary, "slivar");
        expect(slivar, "compound_het_pairs", total);
        expect(slivar, "compound_het_phase", counts);
        expect(
            slivar,
            "compound_het_trans",
            r#"[{"gene":"G2","variants":"chr1:50 A>G + chr1:90 C>T","reads":"19 of 20"}]"#,
        );
        if nextflow {
            expect(slivar, "prioritized", "1");
        }
    }
}

#[test]
fn legacy_read_backed_phase_is_unknown_in_the_slivar_summary() {
    let d = Sample::new("pairs-legacy", "S");
    put_comphet(&d, false);
    let path = d.path(PAIRS);
    let old = std::fs::read_to_string(&path)
        .unwrap()
        .replace("PGP_READ_PHASE_V2", "PGP_READ_PHASE_V1");
    d.put(PAIRS, old);
    let summary = d.collect();
    let slivar = data(&summary, "slivar");
    expect(slivar, "compound_het_pairs", "3");
    expect(
        slivar,
        "compound_het_phase",
        r#"{"trans":0,"cis":0,"unknown":3}"#,
    );
    expect(slivar, "compound_het_trans", "[]");
}

#[test]
fn couple_rows_follow_the_sample_and_reject_another_couple() {
    let d = Sample::new("couple", "B");
    let empty = d.collect();
    expect(section(&empty, "couple"), "state", r#""missing""#);
    assert!(
        matches!(at(&empty, "not_run"), Value::Array(items) if items.iter().all(|v| !matches!(v, Value::Str(s) if s.contains("Couple"))))
    );
    put_couple(&d);
    let summary = d.collect();
    let couple = data(&summary, "couple");
    expect(section(&summary, "couple"), "step", r#""39""#);
    expect(section(&summary, "couple"), "state", r#""ok""#);
    assert_eq!(array(couple, "shared").len(), 1);
    expect(couple, "partner", r#""A""#);
    expect(couple, "shared.0.gene", r#""NAGA""#);
    expect(couple, "shared.0.own", r#""b-snv""#);
    expect(couple, "shared.0.partner_findings", r#""a-snv""#);
    expect(couple, "x_linked.0.gene", r#""FMR1""#);
    expect(couple, "one_partner", "2");
    let body = fs::read_to_string(d.path(COUPLE)).unwrap();
    // A table from before the cDNA read check columns is not a clear one.
    expect(couple, "one_partner_unconfirmed", "null");
    expect(couple, "shared.0.own_cdna_check", "null");
    expect(couple, "shared.0.partner_cdna_check", "null");
    let checked: String = body
        .lines()
        .enumerate()
        .map(|(i, l)| match i {
            0 => format!("{l}\tcdna_check_a\tcdna_check_b\n"),
            _ => format!("{l}\tnot_checked\tclear\n"),
        })
        .collect();
    d.put(COUPLE, checked);
    let with = d.collect();
    let couple = data(&with, "couple");
    expect(couple, "shared.0.own_cdna_check", r#""clear""#);
    expect(couple, "shared.0.partner_cdna_check", r#""not_checked""#);
    expect(couple, "one_partner", "2");
    expect(couple, "one_partner_unconfirmed", "2");
    for invalid in [
        body.replace("\tB\t", "\tC\t"),
        "gene\tresult\nNAGA\tshared\n".into(),
    ] {
        d.put(COUPLE, invalid);
        expect(section(&d.collect(), "couple"), "state", r#""unreadable""#);
    }
    d.put(COUPLE, COUPLE_HEADER);
    let empty_table = d.collect();
    expect(section(&empty_table, "couple"), "state", r#""ok""#);
    expect(data(&empty_table, "couple"), "partner", "null");
    expect(data(&empty_table, "couple"), "shared", "[]");
}

/// The unconfirmed one-partner count leaves out what the count leaves out:
/// with secondary findings off, a one-partner row in such a gene changes
/// neither number and shows nowhere in the summary.
#[test]
fn a_hidden_secondary_finding_is_in_neither_one_partner_count() {
    let hidden = "ATP7B";
    assert!(og_summary::secondary_findings::hides(hidden));
    let d = Sample::new("couple-hidden", "B");
    d.put(og_summary::secondary_findings::PREFERENCE, "false\n");
    let head = COUPLE_HEADER.replace('\n', "\tcdna_check_a\tcdna_check_b\n");
    let row = |gene: &str, a: &str, b: &str| {
        format!(
            "{gene}\tAR\tACMG\tdisease\tone_partner\tone\tA\t{}\tB\t{}\tx\t{a}\t{b}\n",
            if a == "." { "." } else { "a-only" },
            if b == "." { "." } else { "b-only" },
        )
    };
    let rows = [
        row("GJB2", "clear", "."),
        row("UGT1A1", ".", "not_checked"),
        row("CFTR", "flagged", "."),
    ]
    .concat();
    let mut seen = Vec::new();
    for extra in [
        String::new(),
        row(hidden, "not_checked", "."),
        row(hidden, ".", "flagged"),
    ] {
        d.put(COUPLE, format!("{head}{rows}{extra}"));
        let summary = d.collect();
        let couple = data(&summary, "couple");
        expect(couple, "one_partner", "3");
        expect(couple, "one_partner_unconfirmed", "2");
        seen.push(format!("{couple:?}"));
        assert!(!format!("{:?}", section(&summary, "couple")).contains(hidden));
    }
    assert!(seen.iter().all(|s| *s == seen[0]), "{seen:#?}");
}

#[test]
fn export_counts_are_required_and_join_the_run_status() {
    let d = Sample::new("export", "S");
    put_export(&d);
    let summary = d.collect();
    expect(section(&summary, "consumer_export"), "step", r#""40""#);
    expect(section(&summary, "consumer_export"), "state", r#""ok""#);
    let export = data(&summary, "consumer_export");
    expect(export, "sites", "10");
    expect(export, "called", "7");
    expect(export, "no_call_reasons", r#"{"no-call in the gVCF":3}"#);
    d.put(EXPORT, "key\tvalue\nsites\t10\ncalled\t\nno_call\t3\n");
    expect(
        section(&d.collect(), "consumer_export"),
        "state",
        r#""unreadable""#,
    );
    d.put(
        EXPORT,
        "key\tvalue\nsites\t10\ncalled\t7\nno_call\t3\nno_call: filtered call\tthree\n",
    );
    let summary = d.collect();
    let malformed = section(&summary, "consumer_export");
    expect(malformed, "state", r#""unreadable""#);
    assert!(string(malformed, "note").contains("no_call: filtered call"));
    put_export(&d);
    d.old(EXPORT);
    d.put(
        RUN,
        format!("meta\tstarted_epoch\t{STARTED}\nstep\t40\tskipped (opt-in)\n"),
    );
    expect(
        section(&d.collect(), "consumer_export"),
        "state",
        r#""stale""#,
    );
}

#[test]
fn mosaic_estimates_share_the_qc_table_and_refuse_an_unknown_call() {
    let d = Sample::new("mosaic", "S");
    d.put(
        QC,
        "key\tvalue\nsample\tS\ninferred_sex\tmale\nsex_check\tok\n",
    );
    expect(
        section(&d.collect(), "mosaic_sex_loss"),
        "state",
        r#""missing""#,
    );
    put_mosaic(&d);
    let summary = d.collect();
    let mosaic = section(&summary, "mosaic_sex_loss");
    expect(mosaic, "step", r#""33""#);
    expect(mosaic, "source", r#""qc/S_sample_qc.tsv""#);
    expect(mosaic, "data.loss_depth", "0.298");
    expect(mosaic, "data.loss_af", "null");
    expect(mosaic, "data.x_het_sites", "null");
    expect(mosaic, "data.call", r#""detected""#);
    expect(mosaic, "data.chrom", r#""chrY""#);
    expect(data(&summary, "sample_qc"), "sex_check", r#""ok""#);
    let rows = fs::read_to_string(d.path(QC)).unwrap();
    d.put(QC, rows.replace("0.298", "inf").replace("0.303", "-inf"));
    let nonfinite = d.collect();
    assert!(
        !dumps(&nonfinite, &Dump::default())
            .unwrap()
            .contains("Infinity")
    );
    expect(data(&nonfinite, "mosaic_sex_loss"), "loss_depth", "null");
    expect(
        data(&nonfinite, "mosaic_sex_loss"),
        "loss_depth_high",
        "null",
    );
    d.put(
        QC,
        rows.replace("mosaic_call\tdetected", "mosaic_call\tmaybe"),
    );
    let summary = d.collect();
    let malformed = section(&summary, "mosaic_sex_loss");
    expect(malformed, "state", r#""unreadable""#);
    assert!(string(malformed, "note").contains("mosaic_call"));
}

#[test]
fn unusable_pgx_calls_and_stale_consensus_do_not_claim_agreement() {
    let d = Sample::new("unusable-cyp", "S");
    put_cyp_unusable(&d);
    let summary = d.collect();
    expect(data(&summary, "pypgx"), "genes_called", "1");
    expect(&summary, "cyp2d6.agree", "null");
    expect(
        &summary,
        "cyp2d6.calls.Cyrius",
        r#""*5/*5 (not usable: Filter CYP2D6_depth_unreliable)""#,
    );
    expect(&summary, "cyp2d6.consensus.result", r#""indeterminate""#);
    expect(&summary, "cyp2d6.consensus.passed_to_pharmcat", "false");
    let verdict = fs::read(d.path(CONSENSUS)).unwrap();
    fs::remove_file(d.path(CONSENSUS)).unwrap();
    expect(&d.collect(), "cyp2d6.consensus", "null");
    d.put(CONSENSUS, verdict);
    d.old(CONSENSUS);
    expect(&d.collect(), "cyp2d6.consensus", "null");
}

#[test]
fn prs_keeps_the_group_where_the_effect_was_evaluated() {
    for (group, effect) in [("EUR", PRS_EUR_EFFECT), ("EAS", "")] {
        let d = Sample::new(group, "S");
        put_prs_evaluation(&d, group, effect);
        let summary = d.collect();
        let row = at(data(&summary, "prs"), "scores.0");
        expect(row, "evaluated_in", r#"["EUR","AFR","AMR"]"#);
        expect(row, "effect", &format!("\"{effect}\""));
    }
}

#[test]
fn prs_carries_the_reference_group_size_the_percentile_ranks_among() {
    let d = Sample::new("group-size", "S");
    put_prs_evaluation(&d, "EUR", PRS_EUR_EFFECT);
    let anc = data(&d.collect(), "prs").clone();
    let Value::Object(old) = at(&anc, "ancestry") else {
        panic!("no ancestry block")
    };
    assert!(
        !old.contains_key("group_size"),
        "an older table has no count"
    );
    d.put(
        "ancestry/S_ancestry.tsv",
        "key\tvalue\nsample\tS\nreference_panel\tpgsc_1000G_v1\npopulation\tEUR\nreference_group_size\t503\n",
    );
    expect(data(&d.collect(), "prs"), "ancestry.group_size", r#""503""#);
}

#[test]
fn lineage_reads_both_y_placements_and_the_contamination_check() {
    let d = Sample::new("lineage", "S");
    put_lineage(&d);
    let summary = d.collect();
    expect(
        data(&summary, "haplogroup"),
        "contamination_status",
        r#""YES""#,
    );
    expect(
        data(&summary, "haplogroup"),
        "contamination_level",
        r#""0.12""#,
    );
    // The two lineages haplocheck found are kept beside its verdict.
    expect(
        data(&summary, "haplogroup"),
        "major_haplogroup",
        r#""H1a1""#,
    );
    expect(
        data(&summary, "haplogroup"),
        "minor_haplogroup",
        r#""U5a1""#,
    );
    expect(data(&summary, "y_haplogroup"), "haplogroup", r#""R-M269""#);
    let y = data(&summary, "y_tree");
    expect(y, "haplogroup", r#""R-FT12345""#);
    expect(y, "tree", r#""YFull YTree 14.06.0""#);
    expect(y, "level", r#""24""#);
    expect(y, "path.0.Branch", r#""A0-T""#);
    expect(y, "path.1.Branch", r#""R-FT12345""#);
    put_unplaced_y(&d);
    let summary = d.collect();
    // NA with 3 valid markers: Yleaf read markers and rejected every
    // placement, which is not a lack of markers.
    expect(
        data(&summary, "y_haplogroup"),
        "haplogroup",
        r#""no placement passed Yleaf's quality checks""#,
    );
    d.put(
        "y_haplogroup/S_y_haplogroup.txt",
        "Sample_name\tHg\tHg_marker\tTotal_reads\tValid_markers\tQC-score\tQC-1\tQC-2\tQC-3\nS_sorted\tNA\t\t0\t0\t0\t0\t0\t0\n",
    );
    expect(
        data(&d.collect(), "y_haplogroup"),
        "haplogroup",
        r#""insufficient markers""#,
    );
    put_unplaced_y(&d);
    expect(section(&summary, "y_tree"), "state", r#""ok""#);
    let y = data(&summary, "y_tree");
    // A file without step 37's Placement column cannot tell blocked derived
    // calls from none.
    expect(y, "haplogroup", r#""no supported placement""#);
    expect(y, "path", "[]");
    for (placement, said) in [
        ("no_derived_call", "no branch has a derived call"),
        (
            "no_supported_path",
            "no supported placement: derived calls, but ancestral calls rule out every branch",
        ),
        ("no_snps_called", "no SNP called"),
    ] {
        d.put("y_haplogroup/S_y_tree.txt", format!("Sample_name\tHg\tLevel\tPath_derived\tPath_ancestral\tPath_no_call\tAncestral_in_terminal\tSNPs_called\tMin_depth\tTree\tPositions\tOutvoted_ancestral\tPlacement\nS\tNA\t0\t0\t0\t0\t.\t12\t10\tYFull YTree 14.06.0\tYleaf 4.1.6 tables\t.\t{placement}\n"));
        let summary = d.collect();
        assert_eq!(string(data(&summary, "y_tree"), "haplogroup"), said);
    }
    put_unplaced_y(&d);
    d.put("y_haplogroup/S_y_tree_path.tsv", "Level\tSNPs\n");
    expect(section(&d.collect(), "y_tree"), "state", r#""unreadable""#);
}

#[test]
fn stranger_keeps_ungraded_loci_and_fresh_motifs_separate() {
    let d = Sample::new("repeat-followups", "S");
    put_ungraded_repeat(&d);
    let summary = d.collect();
    let expansions = data(&summary, "expansions");
    expect(
        expansions,
        "not_graded.MUC1",
        r#""the reference repeat is 1200 bases, longer than 300: short reads cannot size it""#,
    );
    expect(expansions, "no_status", "1");
    let muc1 = row(expansions, "loci", "locus", "MUC1");
    assert_eq!(at(muc1, "not_graded"), at(expansions, "not_graded.MUC1"));
    expect(
        expansions,
        "flagged.0.motif.verdict",
        r#""pathogenic_motif""#,
    );
    d.old("expansion_hunter/S_str_motifs.tsv");
    let old = d.collect();
    let hit = at(data(&old, "expansions"), "flagged.0");
    assert!(matches!(hit, Value::Object(row) if !row.contains_key("motif")));
    fs::remove_file(d.path(STR_CATALOG)).unwrap();
    let no_catalog = d.collect();
    expect(data(&no_catalog, "expansions"), "not_graded", "{}");
    let expansions = data(&no_catalog, "expansions");
    expect(expansions, "no_status", "2");
    assert!(
        array(expansions, "loci").iter().all(
            |item| matches!(item, Value::Object(fields) if !fields.contains_key("not_graded"))
        )
    );
}

#[test]
fn the_partial_call_construct_scan_and_always_report_rows_reach_the_summary() {
    let d = Sample::new("construct", "S");
    put_construct(&d);
    let summary = d.collect();
    let cv = data(&summary, "clinvar");
    expect(cv, "hits.1.gene", r#""CFTR""#);
    expect(
        cv,
        "hits.1.genotype",
        r#""one copy, other copy not called ref (1/.)""#,
    );
    expect(cv, "hits.0.cdna.construct", r#""APP Swedish K670N/M671L""#);
    expect(cv, "hits.0.cdna.alt_reads", "12");
    expect(cv, "hits.0.cdna.ref_reads", "10");
    expect(cv, "hits.0.cdna.check", r#""clear""#);
    expect(cv, "construct_sites", "1");
    expect(
        data(&summary, "carrier"),
        "uncertain.0.interpretation",
        r#""result unclear; confirm with clinical testing""#,
    );

    let mut hits = Vec::new();
    og_clinvar::hits::hits(
        std::io::BufReader::new(fs::File::open(d.path(CLINVAR)).unwrap()),
        &mut hits,
    )
    .unwrap();
    let hits = String::from_utf8(hits).unwrap();
    assert_eq!(
        hits.lines()
            .map(|row| row.split('\t').nth(5).unwrap())
            .collect::<Vec<_>>(),
        ["one copy, other copy not called ref (1/.)", "het"]
    );
}

#[test]
fn paralog_counts_keep_the_exon_side_quality_and_not_assessed_state() {
    let d = Sample::new("parascopy", "S");
    put_parascopy(&d);
    let summary = d.collect();
    let p = data(&summary, "parascopy");
    expect(section(&summary, "parascopy"), "state", r#""ok""#);
    assert!(string(p, "reading").starts_with(
        "two SMN1 copies: reduced carrier risk by copy number, not a non-carrier result"
    ));
    assert!(string(p, "reading").contains("2+0"));
    expect(section(&summary, "parascopy"), "step", r#""35""#);
    expect(p, "smn1.cn", "2");
    expect(p, "smn2.cn", "2");
    expect(p, "agcn", r#""4""#);
    expect(p, "agcn_qual", r#""60""#);
    expect(p, "hba.alpha_globin_genes", r#""4""#);
    expect(p, "smn1_marker.status", r#""present""#);
    // put_parascopy's marker table is an older step 35's: its message gave a
    // higher risk of 2+0 from the pooled reads. The summary reads it again
    // from the stored counts and psCN.
    let msg = string(p, "smn1_marker.message");
    assert!(msg.contains("present, 5 of 40 reads carry G"), "{msg}");
    assert!(
        msg.contains("these pooled reads do not resolve whether SMN1 carries the marker"),
        "{msg}"
    );
    assert!(
        !msg.contains("this marker goes with a higher chance"),
        "{msg}"
    );

    d.put(SMN, format!("{SMN_HEADER}{SMN_CARRIER}"));
    let summary = d.collect();
    expect(data(&summary, "parascopy"), "smn1.cn", "1");
    expect(data(&summary, "parascopy"), "smn2.cn", "2");
    expect(
        data(&summary, "parascopy"),
        "reading",
        r#""one SMN1 copy: the pattern of an SMA carrier""#,
    );
    d.put(SMN, format!("{SMN_HEADER}chr5\t70950920\t70953320\tSMN1\tPASS\t3\t35\tPASS\t1,2\t15,16\tchr5:70075496-70077900:+\n"));
    let weak = d.collect();
    let p = data(&weak, "parascopy");
    expect(p, "smn1.cn", "null");
    expect(
        p,
        "smn1.text",
        r#""1 (quality 15, filter PASS), not resolved""#,
    );
    assert!(string(p, "reading").starts_with("SMN1 not resolved"));

    d.put(SMN, format!("{SMN_HEADER}{SMN_ELSEWHERE}"));
    expect(
        data(&d.collect(), "parascopy"),
        "reading",
        r#""no row of step 35's table covers SMN1 exon 7: no carrier reading""#,
    );
    d.put(SMN, format!("{SMN_HEADER}chr5\n{SMN_EXON_7}"));
    expect(data(&d.collect(), "parascopy"), "smn1.cn", "2");

    d.put(SMN, "chrom\tstart\tend\tagCN\nchr5\t1\t2\t4\n");
    expect(
        section(&d.collect(), "parascopy"),
        "state",
        r#""unreadable""#,
    );
}

#[test]
fn clinical_mane_and_call_quality_keep_weak_and_unknown_rows_out_of_the_rare_count() {
    let d = Sample::new("clinical-mane", "S");
    put_clinical_mane(&d, false);
    let summary = d.collect();
    let cl = data(&summary, "clinical");
    let sf = at(cl, "acmg_sf");
    expect(cl, "frequency_unknown", "1");
    expect(cl, "weak_calls", "1");
    // No call of the fixture lacks GQ, DP and AD.
    assert!(!matches!(cl, Value::Object(m) if m.contains_key("unverified_calls")));
    expect(data(&summary, "slivar"), "frequency_unknown", "1");
    expect(sf, "high_impact_rare", "2");
    expect(sf, "high_impact_weak", "2");
    expect(sf, "high_impact_frequency_unknown", "1");

    let Value::Array(rows) = at(sf, "high_impact") else {
        panic!("missing high impact rows")
    };
    let find = |gene: &str| {
        rows.iter()
            .find(|row| matches!(at(row, "gene"), Value::Str(g) if g == gene))
    };
    assert!(find("TTN").is_none() && find("KCNQ1").is_none());
    expect(find("SCN5A").unwrap(), "transcript", r#""CANONICAL""#);
    expect(find("SCN5A").unwrap(), "consequence", r#""stop_gained""#);
    expect(find("BRCA2").unwrap(), "weak_call", "true");
    expect(find("LDLR").unwrap(), "weak_call", "true");
    expect(find("MYBPC3").unwrap(), "weak_call", "false");
    expect(find("DSP").unwrap(), "frequency", r#""unknown""#);
    expect(find("DSP").unwrap(), "frequency_unknown", "true");
    assert!(string(find("BRCA2").unwrap(), "call_note").contains("GQ 12 < 30"));
    let ldlr = string(find("LDLR").unwrap(), "call_note");
    assert!(ldlr.contains("GQ 11") && ldlr.contains("0.29 of the depth on a homozygous call"));

    put_clinical_mane(&d, true);
    let summary = d.collect();
    let sf = at(data(&summary, "clinical"), "acmg_sf");
    expect(sf, "high_impact_rare", "4");
    expect(sf, "high_impact_weak", "0");
}

#[test]
fn calls_with_nothing_to_check_are_counted_apart_from_weak_calls() {
    let d = Sample::new("clinical-unverified", "S");
    put_clinical_mane(&d, false);
    d.put(
        "clinical/S_clinical_summary.tsv",
        "CHROM\tPOS\tREF\tALT\tGT\tIMPACT\tGENE\tConsequence\tFREQ_TIER\tCALL_CHECK\n\
        chr13\t200\tA\tAT\t0/1\tHIGH\tBRCA2\tframeshift_variant\trare\tweak\n\
        chr14\t500\tCTTT\tC\t0/1\tHIGH\tDSP\tframeshift_variant\tunknown\tunknown\n\
        chr11\t400\tG\tA\t1/1\tHIGH\tMYBPC3\tstop_gained\trare\tunknown\n",
    );
    let summary = d.collect();
    let cl = data(&summary, "clinical");
    expect(cl, "weak_calls", "1");
    expect(cl, "unverified_calls", "2");
}

#[test]
fn annotsv_postfilter_preserves_the_phase_used_by_two_hits() {
    const INPUT: &str = "annotsv/S_sv_class4_5.tsv";
    const OUTPUT: &str = "annotsv/S_sv_class4_5_checked.tsv";
    let d = Sample::new("annotsv-phase", "S");
    d.put(CLINVAR, format!("{VCF}chr1\t45332000\t.\tC\tT\t50\tPASS\tGENEINFO=MUTYH:4595;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts\tGT:GQ:DP:AD:PS\t1|0:50:30:15,15:45330000\n"));
    for gt in ["0|1", "0/0", ".|1"] {
        d.put(INPUT, format!(
            "AnnotSV_ID\tSV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tID\tINFO\tFORMAT\tS\tAnnotation_mode\tGene_name\tB_loss_AFmax\tACMG_class\tAnnotSV_ranking_score\n\
             1_45335001_45337000_DEL_1\t1\t45335000\t45337000\t-2000\tDEL\tSV1\tEND=45337000;SVTYPE=DEL;SVCALLER=manta\tGT:PS\t{gt}:45330000\tfull\tMUTYH\t\t4\t0.95\n"
        ));
        assert_eq!(
            og_steps::sv::postfilter::cli(&[
                "--class45".into(),
                d.path(INPUT).display().to_string(),
                "--out".into(),
                d.path(OUTPUT).display().to_string(),
            ]),
            0,
        );
        let checked = fs::read_to_string(d.path(OUTPUT)).unwrap();
        assert!(checked.lines().next().unwrap().ends_with("\tFORMAT\tS"));
        assert!(checked.contains(&format!("GT:PS\t{gt}:45330000")));
        let summary = d.collect();
        let Value::Array(genes) = at(data(&summary, "carrier"), "two_hits.genes") else {
            panic!("missing two-hit gene list");
        };
        assert!(
            genes.is_empty(),
            "structural calls cannot supply a phase witness"
        );
    }
}

#[test]
fn blood_groups_require_the_phenotype_column_and_follow_step_41() {
    let d = Sample::new("blood-groups", "S");
    let summary = d.collect();
    assert!(
        matches!(at(&summary, "not_run"), Value::Array(v) if v.iter().any(|x| matches!(x, Value::Str(s) if s == "Blood groups (predicted)")))
    );
    put_blood_groups(&d);
    let summary = d.collect();
    expect(section(&summary, "bloodtype"), "state", r#""ok""#);
    expect(section(&summary, "bloodtype"), "step", r#""41""#);
    assert!(og_summary::collect::model::RUN_ALL_STEPS.contains(&"41"));
    expect(data(&summary, "bloodtype"), "abo", r#""A1""#);
    assert_eq!(array(data(&summary, "bloodtype"), "systems").len(), 3);
    expect(data(&summary, "bloodtype"), "rhd", r#""D-""#);
    expect(data(&summary, "bloodtype"), "systems.2.system", r#""Kell""#);
    d.put(BLOODTYPE, "system\tantigens\nABO\tA\n");
    let summary = d.collect();
    expect(section(&summary, "bloodtype"), "state", r#""unreadable""#);
    assert!(
        matches!(at(section(&summary, "bloodtype"), "note"), Value::Str(s) if s.contains("phenotype"))
    );
}

/// A run on a chromosome named 1 to 22 is an error, never a count of 0. The
/// other names step 11 leaves out are no error.
#[test]
fn roh_on_chromosomes_without_chr_is_an_error() {
    let d = Sample::new("bare-roh", "S");
    let summary = |d: &Sample| {
        let args = [
            "--sample".into(),
            "S".into(),
            "--roh".into(),
            d.path(ROH).display().to_string(),
        ];
        let (mut out, mut err) = (Vec::new(), Vec::new());
        let rc = og_summary::collect::group_c::roh::cli(&args, &mut out, &mut err);
        (rc, String::from_utf8(err).unwrap())
    };
    for name in ["1", "22"] {
        d.put(
            ROH,
            format!("RG\tS\t{name}\t20000001\t45000000\t25000000\t900\t50\n"),
        );
        let (rc, err) = summary(&d);
        assert_ne!(rc, 0, "{name}");
        assert!(
            err.contains(&format!("has runs on chromosome {name}, not chr{name}")),
            "{err}"
        );
        expect(section(&d.collect(), "roh"), "state", r#""unreadable""#);
    }
    for name in ["X", "MT", "23", "01", "GL000195.1"] {
        d.put(
            ROH,
            format!("RG\tS\t{name}\t20000001\t45000000\t25000000\t900\t50\n"),
        );
        let (rc, err) = summary(&d);
        assert_eq!(rc, 0, "{name}: {err}");
        expect(section(&d.collect(), "roh"), "state", r#""ok""#);
    }
}

#[test]
fn roh_excludes_sex_chromosomes_and_masked_bands() {
    let d = Sample::new("masked-roh", "S");
    put_masked_roh(&d);
    let summary = d.collect();
    let roh = data(&summary, "roh");
    expect(roh, "largest_mb", "7.0");
    expect(roh, "total_mb", "10.5");
    expect(roh, "segments", "2");
    expect(
        roh,
        "autosomal_over_5mb",
        r#"[{"region":"chr2:10000001-17000000","mb":7.0}]"#,
    );
    expect(roh, "sex_chromosome_segments", "1");
    expect(roh, "masked_mb", "46.5");
    for path in ["scripts/11-roh-analysis.sh", "modules/local/roh/main.nf"] {
        let source = fs::read_to_string(std::path::Path::new(REPO).join(path)).unwrap();
        assert!(!source.contains("MASKED_BANDS="), "{path}");
        assert!(source.contains("og roh summary"), "{path}");
    }
    let args = [
        "--sample".into(),
        "S".into(),
        "--roh".into(),
        d.path(ROH).display().to_string(),
    ];
    let mut out = Vec::new();
    let mut err = Vec::new();
    assert_eq!(
        og_summary::collect::group_c::roh::cli(&args, &mut out, &mut err),
        0,
        "{}",
        String::from_utf8_lossy(&err)
    );
    assert_eq!(
        String::from_utf8(out)
            .unwrap()
            .lines()
            .skip(3)
            .collect::<Vec<_>>(),
        ["chr2\t10000001\t17000000\t7000000\t7.0"]
    );
    d.put(ROH, "RG\tS\tchr2\t10000001\t13000000\tinf\t900\t50\n");
    expect(section(&d.collect(), "roh"), "state", r#""unreadable""#);
}

#[test]
fn telomere_counts_require_enough_reads_at_the_observed_depth() {
    let d = Sample::new("telomere", "S");
    for (count, low) in [(40, "true"), (4000, "false")] {
        put_telomere(&d, count);
        let summary = d.collect();
        let telomere = data(&summary, "telomere");
        expect(telomere, "intratelomeric_reads", &count.to_string());
        expect(telomere, "low_reads", low);
        expect(telomere, "depth", "30.0");
        expect(telomere, "read_floor", "2000");
    }
    d.put(
        TELOMERE,
        "PID\tsample\tintratelomeric_reads\ttel_content\nS\ttumor\t61873\t334\n",
    );
    let summary = d.collect();
    let telomere = data(&summary, "telomere");
    expect(telomere, "intratelomeric_reads", "61873");
    assert!(matches!(at(telomere, "read_check"), Value::Str(s) if s.contains("not checked")));
    assert!(matches!(telomere, Value::Object(o) if !o.contains_key("low_reads")));
}

/// A shallow BAM: 20 million 150 bp reads are about 1x, where the
/// depth-scaled floor is 65 reads. 80 reads are too few to be stable, so the
/// floor stays at 500.
#[test]
fn telomere_floor_has_a_minimum_on_a_shallow_bam() {
    let d = Sample::new("telomere-shallow", "S");
    for (count, low) in [(80, "true"), (499, "true"), (500, "false")] {
        d.put(TELOMERE, format!("PID\tsample\ttotal_reads\tread_lengths\tintratel_reads\ttotal_reads_with_tel_gc\ttel_content\nS\ttumor\t20000000\t150\t{count}\t5000000\t16\n"));
        let summary = d.collect();
        let telomere = data(&summary, "telomere");
        expect(telomere, "depth", "1.0");
        expect(telomere, "read_floor", "500");
        expect(telomere, "low_reads", low);
    }
}

/// TelomereHunter writes tel_content 0 when no read falls in its GC
/// normalization bins: that ratio is undefined, not a content of zero.
#[test]
fn telomere_content_is_not_assessed_without_gc_normalization_reads() {
    let d = Sample::new("telomere-zero-gc", "S");
    let head = "PID\tsample\ttotal_reads\tread_lengths\trepeat_threshold_set\trepeat_threshold_used\tintratel_reads\tgc_bins_for_correction\ttotal_reads_with_tel_gc\ttel_content\n";
    d.put(
        TELOMERE,
        format!("{head}S\ttumor\t620000000\t150\tn=7\t10\t4000\t48-52\t0\t0\n"),
    );
    let summary = d.collect();
    let telomere = data(&summary, "telomere");
    expect(telomere, "tel_content", r#""not assessed""#);
    assert!(
        matches!(at(telomere, "content_check"), Value::Str(s) if s.contains("no reads in the 48-52% GC normalization bins"))
    );
    // A content of 0 over a positive count stays a number.
    d.put(
        TELOMERE,
        format!("{head}S\ttumor\t620000000\t150\tn=7\t10\t4000\t48-52\t150000000\t0\n"),
    );
    let summary = d.collect();
    let telomere = data(&summary, "telomere");
    expect(telomere, "tel_content", r#""0""#);
    assert!(matches!(telomere, Value::Object(o) if !o.contains_key("content_check")));
}

#[test]
fn the_readers_agree_on_clinvar_stars() {
    let statuses = [
        ("practice_guideline", 4),
        ("reviewed_by_expert_panel", 3),
        ("criteria_provided,_multiple_submitters,_no_conflicts", 2),
        ("criteria_provided,_single_submitter", 1),
        ("criteria_provided,_conflicting_interpretations", 1),
        ("criteria_provided,_conflicting_classifications", 1),
        ("no_assertion_criteria_provided", 0),
        ("no_classification_provided", 0),
        ("something_new", 0),
        ("", 0),
    ];
    let d = Sample::new("clinvar-stars", "S");
    let mut input = VCF.to_owned();
    for (i, (status, _)) in statuses.iter().enumerate() {
        use std::fmt::Write;
        writeln!(input, "chr1\t{}\t.\tA\tG\t50\tPASS\tGENEINFO=GENEA:11;CLNSIG=Pathogenic;CLNREVSTAT={status}\tGT\t0/1", i + 1).unwrap();
    }
    d.put(CLINVAR, &input);
    let mut hits = Vec::new();
    og_clinvar::hits::hits(input.as_bytes(), &mut hits).unwrap();
    let got = String::from_utf8(hits).unwrap();
    assert_eq!(
        got.lines()
            .map(|line| line.split('\t').next().unwrap().parse::<i128>().unwrap())
            .collect::<Vec<_>>(),
        statuses.map(|(_, stars)| stars),
    );
    let summary = d.collect();
    let hits = array(data(&summary, "clinvar"), "hits");
    let mut actual: Vec<_> = hits
        .iter()
        .map(|hit| {
            let (Value::Int(pos), Value::Int(stars)) = (at(hit, "pos"), at(hit, "stars")) else {
                panic!("position and stars must be integers");
            };
            (*pos, *stars)
        })
        .collect();
    actual.sort_unstable();
    let expected: Vec<_> = statuses
        .iter()
        .enumerate()
        .map(|(i, (_, stars))| (i as i128 + 1, *stars))
        .collect();
    assert_eq!(actual, expected);
}

#[test]
fn clinvar_combined_allele_notes_are_exact_and_keep_star_order() {
    use std::collections::BTreeMap;
    let d = Sample::new("clinvar-combined-alleles", "S");
    for (gt, suffix) in [("0/1", COMBINED_UNPHASED), ("0|1", ""), ("1/1", "")] {
        let rows = combined_hits(gt);
        d.put(CLINVAR, &rows);
        let mut hit_rows = Vec::new();
        og_clinvar::hits::hits(rows.as_bytes(), &mut hit_rows).unwrap();
        let hit_rows = String::from_utf8(hit_rows).unwrap();
        let cli_notes: BTreeMap<_, _> = hit_rows
            .lines()
            .map(|line| {
                let cells: Vec<_> = line.split('\t').collect();
                (cells[2].parse::<i128>().unwrap(), cells[9].to_owned())
            })
            .collect();
        let summary = d.collect();
        let hits = array(data(&summary, "clinvar"), "hits");
        expect(&hits[0], "pos", "30000038");
        let notes: BTreeMap<_, _> = hits
            .iter()
            .map(|hit| {
                let Value::Int(pos) = at(hit, "pos") else {
                    panic!("invalid position")
                };
                (*pos, string(hit, "combined_allele").to_owned())
            })
            .collect();
        let part = format!("part of a combined allele: chr22:30000038 GCCAT>CATGGG{suffix}");
        let one = |other: &str| {
            if gt == "0/1" {
                format!(
                    "unphased: may be one allele with {other} (check ClinVar for a combined record), or on the other copy of the gene (both copies hit); phasing from reads or parents settles it"
                )
            } else {
                format!("possibly one allele with {other}: check ClinVar for a combined record")
            }
        };
        let want = BTreeMap::from([
            (30000037, part.clone()),
            (
                30000038,
                format!("combined allele of chr22:30000037 AGC>A + chr22:30000042 T>TGGG{suffix}"),
            ),
            (30000042, part),
            (30000210, ".".into()),
            (30000300, one("chr22:30000305 C>T")),
            (30000305, one("chr22:30000300 A>G")),
        ]);
        assert_eq!(notes, want, "{gt}");
        assert_eq!(cli_notes, want, "{gt}");
    }
}

#[test]
fn a_called_neighbour_qualifies_a_lone_clinvar_hit_in_the_summary() {
    let d = Sample::new("clinvar-neighbour", "S");
    let rows = format!(
        "{VCF}chr22\t30000210\t4\tC\tT\t50\tPASS\tGENEINFO=SYNTH2:2;CLNSIG=Pathogenic;\
         CLNREVSTAT=criteria_provided,_single_submitter;PGP_NEIGHBOUR=chr22:30000211:C:G:1:unknown:same_gene\tGT\t0/1\n"
    );
    d.put(CLINVAR, &rows);
    // The note the og-render, og-facts and og-live regressions carry.
    let want = "a called variant chr22:30000211 C>G sits 1 bp away (phase unknown, in the hit's gene); the screen matched the individual change; it is not known whether the nearby change sits on the same copy of the gene, and if it does, it may affect how the ClinVar result is interpreted";
    let summary = d.collect();
    let hits = array(data(&summary, "clinvar"), "hits");
    assert_eq!(string(&hits[0], "combined_allele"), ".");
    assert_eq!(string(&hits[0], "neighbour"), want);
    let mut tsv = Vec::new();
    og_clinvar::hits::write_table(rows.as_bytes(), &mut tsv).unwrap();
    let cols: Vec<_> = String::from_utf8(tsv)
        .unwrap()
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect();
    assert_eq!(cols[10], ".");
    assert_eq!(cols[17], want);
}

/// ALG11 overlaps ATP7B, a gene that the preference closes: a hit in ALG11
/// past the end of ATP7B can have a called neighbour inside it.
#[test]
fn a_neighbour_inside_a_hidden_gene_gives_no_position() {
    assert!(og_summary::secondary_findings::hides("ATP7B"));
    let d = Sample::new("clinvar-neighbour-hidden", "S");
    let rows = |near: &str| {
        format!(
            "{VCF}chr13\t52012202\t4\tC\tT\t50\tPASS\tGENEINFO=ALG11:440138;CLNSIG=Pathogenic;\
             CLNREVSTAT=criteria_provided,_single_submitter;CLNDN=ALG11-CDG;\
             PGP_NEIGHBOUR={near}\tGT:GQ:DP:AD\t0/1:60:40:20,20\n"
        )
    };
    let inside = "chr13:52012195:G:A:7:unknown:same_gene";
    let outside = "chr13:52012208:G:A:6:unknown:same_gene";
    // Its first base is the last one of the span.
    let reaching = "chr13:52012198:GTT:G:1:unknown:same_gene";
    for (near, kept) in [
        (inside.to_owned(), false),
        (reaching.to_owned(), false),
        (format!("{inside}|{outside}"), true),
    ] {
        d.put(CLINVAR, rows(&near));
        d.put(og_summary::secondary_findings::PREFERENCE, "true\n");
        let all = dumps(&d.collect(), &Dump::default()).unwrap();
        assert!(all.contains("chr13:5201219"), "{all}");
        d.put(og_summary::secondary_findings::PREFERENCE, "false\n");
        let summary = d.collect();
        let hit = &array(data(&summary, "clinvar"), "hits")[0];
        assert_eq!(string(hit, "gene"), "ALG11");
        let carrier = &array(data(&summary, "carrier"), "carriers")[0];
        for row in [hit, carrier] {
            let Value::Object(row) = row else {
                panic!("{row:?}")
            };
            assert_eq!(row.contains_key("neighbour"), kept, "{near}: {row:?}");
        }
        let json = dumps(&summary, &Dump::default()).unwrap();
        assert!(!json.contains("5201219"), "{near}: {json}");
        assert_eq!(json.contains("chr13:52012208 G>A"), kept, "{near}: {json}");
    }
}

/// The hits of ALG11 read the same whether the sample has a hit in ATP7B, which
/// the preference closes, or not: no position, and no word that tells of it.
#[test]
fn a_linked_hit_inside_a_hidden_gene_changes_nothing() {
    let d = Sample::new("clinvar-linked-hidden", "S");
    let cv = "CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter;CLNDN=ALG11-CDG";
    let row = |pos: u64, change: &str, info: &str, gt: &str| {
        format!("chr13\t{pos}\t4\t{change}\t50\tPASS\t{info};{cv}\tGT:GQ:DP:AD\t{gt}:60:40:20,20\n")
    };
    let (alg11, both) = ("GENEINFO=ALG11:440138", "GENEINFO=ALG11:440138|ATP7B:540");
    // Step 06's own tags: every call of these samples is a hit.
    let tagged = |rows: &str| {
        let text = format!("{VCF}{rows}");
        let mut out = Vec::new();
        og_clinvar::join::tag_near(text.as_bytes(), 10, Some(text.as_bytes()), None, &mut out)
            .unwrap();
        String::from_utf8(out).unwrap()
    };
    let read = |rows: &str, choice: &str| {
        d.put(CLINVAR, tagged(rows));
        d.put(og_summary::secondary_findings::PREFERENCE, choice);
        let summary = d.collect();
        let text = |key: &str| dumps(data(&summary, key), &Dump::default()).unwrap();
        (text("clinvar"), text("carrier"))
    };
    let open = |gt: &str| row(52_012_202, "C\tT", alg11, gt);
    let third = |gt: &str| row(52_012_208, "G\tA", alg11, gt);
    let closed = |gt: &str| row(52_012_195, "G\tA", both, gt);
    let whole = row(
        52_012_195,
        "GTTTTTTC\tATTTTTTT",
        &format!("PGP_JOINED_FROM=chr13:52012195:G:A|chr13:52012202:C:T;{both}"),
        "0/1",
    );
    for (name, with, without) in [
        ("two hits", closed("0/1") + &open("0/1"), open("0/1")),
        ("a hom hit", closed("1/1") + &open("0/1"), open("0/1")),
        // The open pair shares a copy, and the closed one does not.
        (
            "three hits",
            closed("0/1") + &open("0/1") + &third("1/1"),
            open("0/1") + &third("1/1"),
        ),
        // The open hit is a part, so no other hit may be one allele with it.
        (
            "a part",
            closed("0/1") + &whole + &open("0/1") + &third("0/1"),
            open("0/1") + &third("0/1"),
        ),
    ] {
        let all = read(&with, "true\n");
        assert!(all.0.contains("chr13:52012195"), "{name}: {all:?}");
        let (shown, plain) = (read(&with, "false\n"), read(&without, "false\n"));
        assert!(!shown.0.contains("52012195"), "{name}: {shown:?}");
        assert!(shown.1.contains("52012202"), "{name}: {shown:?}");
        assert_eq!(shown, plain, "{name}");
    }

    // A combined record that starts past the closed gene stays. Its first part
    // has its anchor on the last base of that gene.
    let part = "chr13:52012198:GTT:G";
    let whole = row(
        52_012_199,
        "TTAAC\tAAT",
        &format!(
            "PGP_JOINED_FROM={part}|chr13:52012202:C:T;\
             PGP_PART_DOUBT=chr13:52012198_GTT>G:_few_reads;{alg11}"
        ),
        "0/1",
    );
    for choice in ["true\n", "false\n"] {
        let hidden = choice == "false\n";
        let (hits, _) = read(&whole, choice);
        assert_eq!(hits.contains("52012198"), !hidden, "{hits}");
        assert!(
            hits.contains("chr13:52012202 C>T; unphased, so the parts"),
            "{hits}"
        );
        assert!(hits.contains("few reads"), "{hits}");
    }

    // A hit that goes by its gene alone: it lies just past the span.
    let only = "GENEINFO=ATP7B:540";
    for genes in [only, both] {
        let past = row(52_012_199, "G\tA", genes, "0/1");
        let pair = past.clone() + &open("0/1");
        // The open hit names it as a neighbour, as the one-allele link, or,
        // when its records disagree, as both.
        for tags in [
            "PGP_NEIGHBOUR=chr13:52012199:G:A:3:unknown:same_gene",
            "PGP_ONE_ALLELE=chr13:52012199:G:A",
            "PGP_ONE_ALLELE=chr13:52012199:G:A;PGP_NEIGHBOUR=chr13:52012199:G:A:3:unknown:same_gene",
        ] {
            let with = pair.replacen(
                "GENEINFO=ALG11:440138;",
                &format!("{tags};GENEINFO=ALG11:440138;"),
                1,
            );
            assert!(with.contains(tags));
            // The tags as they are: step 06's pass would write its own.
            let put = |rows: &str, choice: &str| {
                d.put(CLINVAR, format!("{VCF}{rows}"));
                d.put(og_summary::secondary_findings::PREFERENCE, choice);
                let summary = d.collect();
                let text = |key: &str| dumps(data(&summary, key), &Dump::default()).unwrap();
                (text("clinvar"), text("carrier"))
            };
            let all = put(&with, "true\n");
            assert!(all.0.contains("chr13:52012199 G>A"), "{genes} {tags}");
            let (shown, plain) = (put(&with, "false\n"), put(&open("0/1"), "false\n"));
            assert!(shown.1.contains("52012202"), "{genes} {tags}: {shown:?}");
            assert!(!shown.0.contains("52012199"), "{genes} {tags}: {shown:?}");
            assert_eq!(shown, plain, "{genes} {tags}");
        }
        // A combined record of an open gene stays, without the name of that part.
        let whole = row(
            52_012_199,
            "GTTC\tATTT",
            &format!(
                "PGP_JOINED_FROM=chr13:52012199:G:A|chr13:52012202:C:T;\
                 PGP_PART_DOUBT=chr13:52012199_G>A:_few_reads;{alg11}"
            ),
            "0/1",
        );
        for (rows, named) in [
            (past.clone() + &whole, "chr13:52012202 C>T"),
            (
                past.clone() + &whole + &row(52_012_202, "C\tT", genes, "0/1"),
                "nearby calls",
            ),
        ] {
            let (hits, _) = read(&rows, "false\n");
            assert!(!hits.contains("chr13:52012199 G>A"), "{genes}: {hits}");
            assert!(
                hits.contains(&format!("{named}; unphased, so the parts")),
                "{genes}: {hits}"
            );
            assert!(
                hits.contains("a part of the combined allele: few reads"),
                "{genes}: {hits}"
            );
        }
    }

    // A summary that an earlier version filtered keeps the text it saved.
    let saved = pycompat::json::loads(
        r#"{"hits":[{"gene":"ALG11","chrom":"chr13","pos":52012202,"ref":"C","alt":"T",
            "combined_allele":"unphased: may be one allele with chr13:52012195 G>A (check ClinVar for a combined record), or on the other copy of the gene (both copies hit); phasing from reads or parents settles it"}]}"#,
    )
    .unwrap();
    let shown = og_summary::secondary_findings::shown_data(true, "clinvar", &saved);
    assert_eq!(string(&array(&shown, "hits")[0], "combined_allele"), ".");
}

#[test]
fn multi_gene_neighbour_scopes_carrier_row_per_gene() {
    let d = Sample::new("clinvar-neighbour-multigene", "S");
    // Multi-gene hit CFTR|PAH (both autosomal-recessive carrier genes) where the
    // nearby call lies only in PAH.
    let rows = format!(
        "{VCF}chr7\t117559590\t4\tATCT\tA\t50\tPASS\tGENEINFO=CFTR:1080|PAH:5053;CLNSIG=Pathogenic;\
         CLNREVSTAT=criteria_provided,_single_submitter;CLNDN=Cystic_fibrosis|Phenylketonuria;PGP_NEIGHBOUR=chr7:117559594:G:T:1:unknown:in+PAH\tGT:GQ:DP:AD\t0/1:60:40:20,20\n"
    );
    d.put(CLINVAR, &rows);
    let summary = d.collect();
    let hits = array(data(&summary, "clinvar"), "hits");
    assert!(string(&hits[0], "neighbour").contains("in PAH"), "{hits:?}");
    let carriers = array(data(&summary, "carrier"), "carriers");
    let cftr = carriers
        .iter()
        .find(|r| string(r, "gene") == "CFTR")
        .expect("CFTR carrier row");
    let pah = carriers
        .iter()
        .find(|r| string(r, "gene") == "PAH")
        .expect("PAH carrier row");
    assert!(
        matches!(cftr, Value::Object(m) if !m.contains_key("neighbour")),
        "CFTR carrier row must not inherit a neighbour that only touched PAH: {cftr:?}"
    );
    assert!(
        string(pah, "neighbour").contains("in PAH"),
        "PAH carrier row must carry its own neighbour: {pah:?}"
    );
    // When the tag marks PAH matched and CFTR unchecked, CFTR gets the unchecked wording.
    let d2 = Sample::new("clinvar-neighbour-multigene-unk", "S");
    d2.put(CLINVAR, rows.replace("in+PAH", "in+PAH/unchecked+CFTR"));
    let summary2 = d2.collect();
    let carriers2 = array(data(&summary2, "carrier"), "carriers");
    let cftr2 = carriers2
        .iter()
        .find(|r| string(r, "gene") == "CFTR")
        .expect("CFTR carrier row");
    assert!(
        string(cftr2, "neighbour").contains("whether it lies in CFTR was not checked"),
        "{cftr2:?}"
    );
}

#[test]
fn hla_concordance_and_kir_keep_the_comparison_and_no_read_reasons() {
    let bash = Sample::new("hla-qc", "S");
    put_hla_qc(&bash, false);
    let expected = fs::read_to_string(bash.path(HLA_CONCORDANCE)).unwrap();
    fs::remove_file(bash.path(HLA_CONCORDANCE)).unwrap();
    og_steps::pgx_rules::hla_concordance(
        bash.path(HLA_GENOTYPES).to_str().unwrap(),
        bash.path(OPTITYPE).to_str().unwrap(),
        bash.path(HLA_CONCORDANCE).to_str().unwrap(),
    )
    .unwrap();
    let written = fs::read_to_string(bash.path(HLA_CONCORDANCE)).unwrap();
    assert_eq!(
        written.lines().collect::<Vec<_>>(),
        expected.lines().collect::<Vec<_>>()
    );
    let summary = bash.collect();
    let hla = data(&summary, "hla");
    for (index, gene, agree) in [
        (0, "HLA-A", "yes"),
        (1, "HLA-B", "no"),
        (2, "HLA-C", "not compared"),
    ] {
        expect(
            hla,
            &format!("optitype.genes.{index}.gene"),
            &format!("\"{gene}\""),
        );
        expect(
            hla,
            &format!("optitype.genes.{index}.agree"),
            &format!("\"{agree}\""),
        );
    }
    expect(hla, "kir.typed.0.gene", r#""KIR2DL1""#);
    expect(hla, "kir.typed.1.gene", r#""KIR3DL1""#);
    expect(hla, "kir.typed.0.quality", r#"["60","35"]"#);
    expect(hla, "kir.typed.1.alleles", r#"["KIR3DL1*0150201"]"#);
    expect(hla, "kir.not_called", r#"["KIR2DS1"]"#);

    let nextflow = Sample::new("hla-qc-nextflow", "S");
    put_hla_qc(&nextflow, true);
    let summary = nextflow.collect();
    let hla = data(&summary, "hla");
    expect(hla, "optitype.genes", "[]");
    expect(
        hla,
        "optitype.reason",
        r#""OptiType not run: no read pairs at HLA-A, HLA-B or HLA-C in this BAM""#,
    );
    expect(hla, "kir.typed", "[]");
    expect(
        hla,
        "kir.reason",
        r#""KIR not typed: T1K found too few reads at the KIR genes in this BAM""#,
    );
}

#[test]
fn pypgx_copy_number_and_probable_cyp2d6_keep_their_evidence() {
    let d = Sample::new("pgx-evidence", "S");
    put_pgx_evidence(&d, "ok");
    let summary = d.collect();
    let pgx = data(&summary, "pypgx");
    expect(
        pgx,
        "cnv_call",
        r#"{"CYP2D6":"Normal","CYP2A6":"Normal","GSTM1":"WholeDel2"}"#,
    );
    expect(pgx, "not_callable", r#"["GSTT1"]"#);
    expect(pgx, "genes_called", "4");
    assert!(
        matches!(data(&summary, "cnvpytor"), Value::Object(fields) if !fields.contains_key("ugt2b17"))
    );
    expect(
        pgx,
        "low_gq",
        r#"[{"gene":"CYP2C19","diplotype":"*1/*2","min_gq":12,"weakest":"chr10:94781859 G>A GQ 12 AD 26,3"}]"#,
    );
    expect(
        &summary,
        "cyp2d6.probable",
        r#"{"diplotype":"*2/*41","phenotype":"Normal Metabolizer","label":"probable (one caller: pypgx)"}"#,
    );
    put_pgx_evidence(&d, "unreliable");
    expect(&d.collect(), "cyp2d6.probable", "null");
    put_pgx_evidence(&d, "ok");
    put_cyrius(&d, "*2/*41", "PASS");
    expect(&d.collect(), "cyp2d6.probable", "null");
    d.put(
        CYRIUS,
        "Sample\tGenotype\tFilter\nS\tNone\tNot_assigned_to_haplotypes\n",
    );
    expect(&d.collect(), "cyp2d6.probable.diplotype", r#""*2/*41""#);
    d.put(PYP, "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\nCYP2D6\t*1/*2\tNormal Metabolizer\tNormal\tBAM\n");
    let summary = d.collect();
    expect(&summary, "cyp2d6.probable", "null");
    expect(data(&summary, "pypgx"), "low_gq", "[]");
    expect(data(&summary, "pypgx"), "not_callable", "[]");
}

/// Step 32 writes one CYP2D6 row. Two rows of the gene that differ are no
/// result, in either order: the diplotype and the proof of one row must not
/// stand beside the copy number of the other.
#[test]
fn cyp2d6_rows_of_pypgx_that_differ_are_no_result_in_either_order() {
    let head = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_variants\tMin_GQ\tWeakest_variant\tDefining_filter\tQuality\n";
    let proof = "called\t2/2 in the VCF\t50\tchr22:42128945 C>T GQ 50 AD 0,40\tPASS\tok (defining ALT copies, phase and sites verified)\n";
    let no_proof = "called\t2/2 in the VCF\t50\tchr22:42130692 G>A GQ 50 AD 0,40\tnot PASS: chr22:42130692 G>A RefCall\tlow-confidence: check the reads\n";
    // The call with the proof and a copy number that is not two plain
    // copies (a duplication, or none from a VCF).
    let dup = format!("CYP2D6\t*4/*4\tPoor Metabolizer\tWholeDup1\tBAM\t{proof}");
    let vcf = format!("CYP2D6\t*4/*4\tPoor Metabolizer\tN/A\tVCF\t{proof}");
    // Another call without the proof, with two plain copies.
    let other = format!("CYP2D6\t*10/*10\tIntermediate Metabolizer\tNormal\tBAM\t{no_proof}");
    // The control: the call, the proof and two plain copies in one row.
    let whole = format!("CYP2D6\t*4/*4\tPoor Metabolizer\tNormal\tBAM\t{proof}");
    let collect = |name: &str, rows: &[&str]| {
        let d = Sample::new(name, "S");
        put_pgx_evidence(&d, "ok");
        d.put(PYP, format!("{head}{}", rows.concat()));
        d.collect()
    };
    for (n, rows) in [
        [dup.as_str(), other.as_str()],
        [other.as_str(), dup.as_str()],
        [vcf.as_str(), other.as_str()],
        [other.as_str(), vcf.as_str()],
        [whole.as_str(), other.as_str()],
        [other.as_str(), whole.as_str()],
        [whole.as_str(), dup.as_str()],
        [dup.as_str(), whole.as_str()],
    ]
    .iter()
    .enumerate()
    {
        let summary = collect(&format!("pgx-two-rows-{n}"), rows);
        expect(&summary, "cyp2d6.probable", "null");
        let pgx = data(&summary, "pypgx");
        expect(
            pgx,
            "cnv_call.CYP2D6",
            r#""not called: pypgx's summary lists CYP2D6 in more than one row, and the rows differ""#,
        );
        expect(pgx, "cyp2d6", r#""not called""#);
    }
    for (n, rows) in [vec![whole.as_str()], vec![whole.as_str(), whole.as_str()]]
        .iter()
        .enumerate()
    {
        let summary = collect(&format!("pgx-one-row-{n}"), rows);
        expect(&summary, "cyp2d6.probable.diplotype", r#""*4/*4""#);
        expect(data(&summary, "pypgx"), "cnv_call.CYP2D6", r#""Normal""#);
    }
    // Each faulty row alone is no probable call either.
    for (n, row) in [&dup, &vcf, &other].into_iter().enumerate() {
        let summary = collect(&format!("pgx-faulty-row-{n}"), &[row.as_str()]);
        expect(&summary, "cyp2d6.probable", "null");
    }
}

/// Step 32 writes `called` beside every diplotype it called. A CYP2D6 row
/// that holds the proof beside another status, or none, is no call and no
/// probable call, and no proof is saved for it. The control is the same row
/// with `called`.
#[test]
fn a_cyp2d6_row_of_pypgx_without_the_status_called_is_no_probable_call() {
    let head = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_variants\tMin_GQ\tWeakest_variant\tDefining_filter\tQuality\n";
    let row = |status: &str| {
        format!(
            "CYP2D6\t*4/*4\tPoor Metabolizer\tNormal\tBAM\t{status}\t2/2 in the VCF\t50\tchr22:42128945 C>T GQ 50 AD 0,40\tPASS\tok (defining ALT copies, phase and sites verified)\n"
        )
    };
    let collect = |name: &str, status: &str| {
        let d = Sample::new(name, "S");
        put_pgx_evidence(&d, "ok");
        d.put(PYP, format!("{head}{}", row(status)));
        d.collect()
    };
    for (n, status) in ["failed", "no call", "", "Called", "no call (depth check)"]
        .into_iter()
        .enumerate()
    {
        let summary = collect(&format!("pgx-status-{n}"), status);
        expect(&summary, "cyp2d6.probable", "null");
        let pgx = data(&summary, "pypgx");
        let said = if status.is_empty() {
            "not called: its row has a diplotype and no status".to_owned()
        } else {
            format!("not called: its row has the status {status}, not called")
        };
        expect(pgx, "cyp2d6", &format!("\"{said}\""));
        let Value::Object(saved) = pgx else {
            panic!("the pypgx data is no object")
        };
        assert!(!saved.contains_key("cyp2d6_evidence"), "{status:?}");
    }
    for (n, status) in ["called", " called "].into_iter().enumerate() {
        let summary = collect(&format!("pgx-status-called-{n}"), status);
        expect(&summary, "cyp2d6.probable.diplotype", r#""*4/*4""#);
        let pgx = data(&summary, "pypgx");
        expect(pgx, "cyp2d6", r#""*4/*4""#);
        // The status step 32 gave the row is saved with the proof.
        expect(pgx, "cyp2d6_evidence.status", r#""called""#);
    }
}

/// Step 32 writes one CYP2D6 row. Two rows with the same call and copy
/// number that differ in any other cell (the lowest genotype quality, the
/// count of defining variants) are two results: no probable call, in
/// either order, and the gene is not counted as called. Step 27 and step
/// 36 read the rows the same way. The control is the row alone.
#[test]
fn cyp2d6_rows_of_pypgx_that_differ_in_any_cell_are_no_probable_call_in_either_order() {
    let head = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_variants\tMin_GQ\tWeakest_variant\tDefining_filter\tQuality\n";
    let row = |variants: &str, gq: &str| {
        format!(
            "CYP2D6\t*4/*4\tPoor Metabolizer\tNormal\tBAM\tcalled\t{variants}\t{gq}\tchr22:42128945 C>T GQ 50 AD 0,40\tPASS\tok (defining ALT copies, phase and sites verified)\n"
        )
    };
    let whole = row("2/2 in the VCF", "50");
    let low_gq = row("2/2 in the VCF", "10");
    let fewer = row("1/2 in the VCF", "50");
    let collect = |name: &str, rows: String| {
        let d = Sample::new(name, "S");
        put_pgx_evidence(&d, "ok");
        d.put(PYP, format!("{head}{rows}"));
        d.collect()
    };
    for (name, rows) in [
        ("whole-gq", format!("{whole}{low_gq}")),
        ("gq-whole", format!("{low_gq}{whole}")),
        ("whole-fewer", format!("{whole}{fewer}")),
        ("fewer-whole", format!("{fewer}{whole}")),
    ] {
        let summary = collect(&format!("pgx-cells-{name}"), rows);
        expect(&summary, "cyp2d6.probable", "null");
        let pgx = data(&summary, "pypgx");
        expect(pgx, "cyp2d6", r#""not called""#);
        expect(pgx, "genes_called", "0");
    }
    let summary = collect("pgx-cells-whole", whole.clone());
    expect(&summary, "cyp2d6.probable.diplotype", r#""*4/*4""#);
    expect(data(&summary, "pypgx"), "genes_called", "1");
    // Prior dosage-only proof from before phase/site verification is rejected.
    let prior = whole.replace(
        "ok (defining ALT copies, phase and sites verified)",
        "ok (defining ALT copies verified)",
    );
    let legacy = collect("pgx-cells-prior-proof", prior);
    expect(&legacy, "cyp2d6.probable", "null");
}

/// The status column is `Status` however the header spells it: with a
/// space after it, or in another case. A row with `failed` there is no
/// probable call and is not counted as called. A header that names the
/// column twice cannot say which cell is the status: the table cannot be
/// read, in either order of the two cells. The control is each header
/// with `called`.
#[test]
fn a_status_column_of_pypgx_that_is_spaced_or_named_twice_gives_no_probable_call() {
    let start = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource";
    let tail = "Defining_variants\tMin_GQ\tWeakest_variant\tDefining_filter\tQuality";
    let cells = "CYP2D6\t*4/*4\tPoor Metabolizer\tNormal\tBAM";
    let proof = "2/2 in the VCF\t50\tchr22:42128945 C>T GQ 50 AD 0,40\tPASS\tok (defining ALT copies, phase and sites verified)";
    let collect = |name: &str, status_head: &str, status: &str| {
        let d = Sample::new(name, "S");
        put_pgx_evidence(&d, "ok");
        d.put(
            PYP,
            format!("{start}\t{status_head}\t{tail}\n{cells}\t{status}\t{proof}\n"),
        );
        d.collect()
    };
    for (n, status_head) in ["Status", "Status ", " Status", "STATUS"]
        .into_iter()
        .enumerate()
    {
        let summary = collect(&format!("pgx-head-failed-{n}"), status_head, "failed");
        expect(&summary, "cyp2d6.probable", "null");
        let pgx = data(&summary, "pypgx");
        expect(
            pgx,
            "cyp2d6",
            r#""not called: its row has the status failed, not called""#,
        );
        expect(pgx, "genes_called", "0");
        let summary = collect(&format!("pgx-head-called-{n}"), status_head, "called");
        expect(&summary, "cyp2d6.probable.diplotype", r#""*4/*4""#);
        expect(data(&summary, "pypgx"), "genes_called", "1");
    }
    for (n, (status_head, status)) in [
        ("Status\tStatus", "failed\tcalled"),
        ("Status\tStatus", "called\tfailed"),
        ("Status\tStatus ", "failed\tcalled"),
    ]
    .into_iter()
    .enumerate()
    {
        let summary = collect(&format!("pgx-head-twice-{n}"), status_head, status);
        expect(&summary, "cyp2d6.probable", "null");
        expect(section(&summary, "pypgx"), "state", r#""unreadable""#);
    }
}

#[test]
fn paraphase_counts_other_regions_and_compares_an_smn1_call() {
    let d = Sample::new("paraphase", "S");
    put_paraphase(&d, 1);
    let summary = d.collect();
    let paralogs = data(&summary, "paralogs");
    expect(section(&summary, "paralogs"), "state", r#""ok""#);
    assert_eq!(array(paralogs, "genes").len(), 4);
    for (i, gene) in ["SMN1", "SMN2", "HBA1", "HBA2"].into_iter().enumerate() {
        expect(paralogs, &format!("genes.{i}.gene"), &format!("\"{gene}\""));
    }
    expect(paralogs, "other_regions", "2");
    expect(paralogs, "other_regions_called", "1");
    expect(paralogs, "smn1.paraphase", "2");
    expect(paralogs, "smn1.parascopy.cn", "1");
    expect(paralogs, "smn1.agree", r#""disagree""#);
    put_paraphase(&d, 2);
    expect(data(&d.collect(), "paralogs"), "smn1.agree", r#""agree""#);
    fs::remove_file(d.path(SMN)).unwrap();
    expect(data(&d.collect(), "paralogs"), "smn1.parascopy", "null");
}

#[test]
fn repeat_sizing_uses_flanking_spanning_and_in_repeat_evidence() {
    let d = Sample::new("repeat-sizing", "S");
    put_repeat_sizing(&d);
    let summary = d.collect();
    let expansions = data(&summary, "expansions");
    let Value::Array(loci) = at(expansions, "loci") else {
        panic!("missing repeat loci")
    };
    assert_eq!(loci.len(), 10);
    assert_eq!(
        loci[..5]
            .iter()
            .map(|item| string(item, "locus"))
            .collect::<Vec<_>>(),
        EH_LOCI
    );
    let locus = |name: &str| {
        loci.iter()
            .find(|row| matches!(at(row, "locus"), Value::Str(s) if s == name))
            .unwrap()
    };
    expect(locus("HTT"), "normal_max", r#""26""#);
    expect(locus("HTT"), "zone", r#""27-35""#);
    assert!(string(locus("HTT"), "zone_label").contains("mostly when passed on by the father"));
    assert!(string(locus("HTT"), "zone_citation").contains("NBK1305"));
    expect(locus("FMR1"), "zone", r#""""#);
    expect(locus("ATXN1"), "zone", r#""""#);
    expect(locus("DMPK"), "zone", r#""35-49""#);
    // ACMG's 2024 DM1 standard calls 35-49 a variable allele; the label
    // gives that term beside GeneReviews' premutation (mutable normal).
    let dmpk = string(locus("DMPK"), "zone_label");
    assert!(dmpk.starts_with("variable allele (ACMG 2024"), "{dmpk}");
    assert!(dmpk.contains("premutation"), "{dmpk}");
    assert!(dmpk.contains("may expand in offspring"), "{dmpk}");
    expect(locus("LOCUS_FL"), "sizing", r#""flanking_only""#);
    expect(locus("LOCUS_SP"), "sizing", r#""sized""#);
    expect(
        locus("LOCUS_LOW"),
        "allele_sizing",
        r#""sized/low_confidence""#,
    );
    expect(locus("LOCUS_LOW"), "sizing", r#""low_confidence""#);
    expect(locus("LOCUS_NC"), "sizing", r#""no_call""#);
    expect(locus("RFC1"), "sizing", r#""in_repeat""#);
    expect(
        expansions,
        "unsized",
        r#"["LOCUS_FL","LOCUS_LOW","LOCUS_NC","RFC1"]"#,
    );
    let Value::Array(flagged) = at(expansions, "flagged") else {
        panic!("missing flags")
    };
    let rfc1 = flagged
        .iter()
        .find(|row| matches!(at(row, "locus"), Value::Str(s) if s == "RFC1"))
        .unwrap();
    expect(rfc1, "rfc1_motif.verdict", r#""benign_motif""#);

    d.old(RFC1);
    let summary = d.collect();
    expect(
        row(data(&summary, "expansions"), "flagged", "locus", "RFC1"),
        "rfc1_motif.verdict",
        r#""not_checked""#,
    );
}

#[test]
fn annotsv_marks_exon_edges_checks_support_and_keeps_downgrades_apart() {
    const RAW: &str = "annotsv/S_sv_class4_5.tsv";
    const CHECKED: &str = "annotsv/S_sv_class4_5_checked.tsv";
    const CONSENSUS_VCF: &str = "sv_merged/S_sv_consensus.vcf.gz";
    let d = Sample::new("annotsv-support", "S");
    let raw = "AnnotSV_ID\tSV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tID\tINFO\tAnnotation_mode\tGene_name\tB_loss_source\tB_loss_AFmax\tACMG_class\tAnnotSV_ranking_score\n\
        20_1000201_1009800_DEL_1\t20\t1000200\t1009800\t-9600\tDEL\tSV1\tEND=1009800;SVTYPE=DEL;SVCALLER=manta\tfull\tFIXG1\tgnomAD-SV_v4.1_DEL_fixture\t0.05\t4\t0.92\n\
        20_10101000_10102999_DEL_1\t20\t10100999\t10102999\t-2000\tDEL\tSV2\tEND=10102999;SVTYPE=DEL;SVCALLER=manta\tfull\tG1;G2;G3;G4;G5\t\t\t5\t1.20\n\
        20_20000001_20450000_DEL_1\t20\t20000000\t20450000\t-450000\tDEL\tSV3\tEND=20450000;SVTYPE=DEL;SVCALLER=manta\tfull\tG9\t\t\t4\t0.90\n";
    d.put(RAW, raw);
    d.put("genes.bed", "20\t1000000\t1010000\t+\tFIXG1\tNM_900001\t1000100\t1009900\t1000000,1006000,1009800,\t1000200,1006100,1010000,\n");
    d.put("rules.tsv", "#chrom\tstart\tend\trule\taction\tname\tsource\nchr20\t19990000\t20500000\tig_tr_locus\tclass_3\tIGFIX\tfixture\n");
    let check = |use_rules: bool| {
        let mut args = vec![
            "--class45".into(),
            d.path(RAW).display().to_string(),
            "--genes".into(),
            d.path("genes.bed").display().to_string(),
            "--out".into(),
            d.path(CHECKED).display().to_string(),
        ];
        if use_rules {
            args.extend(["--rules".into(), d.path("rules.tsv").display().to_string()]);
        }
        assert_eq!(og_steps::sv::postfilter::cli(&args), 0);
    };

    check(false);
    let consensus_header = "##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmanta\tdelly\n";
    d.gzip(CONSENSUS_VCF, &format!("{consensus_header}chr20\t10101000\tx\tN\t<DEL>\t.\tPASS\tSUPP=2;SUPP_VEC=11;SVTYPE=DEL;END=10103000\tGT:ID\t0/1:SV2\t0/1:DELLY2\n"));
    let summary = d.collect();
    let sv = data(&summary, "annotsv");
    expect(section(&summary, "annotsv"), "state", r#""ok""#);
    expect(sv, "count", "3");
    expect(sv, "downgraded", "[]");
    expect(sv, "rows.0.exon_edge", r#""yes""#);
    expect(sv, "rows.0.population_af", "0.05");
    expect(sv, "rows.0.common", "true");
    expect(sv, "rows.1.support", "2");

    check(true);
    let summary = d.collect();
    let sv = data(&summary, "annotsv");
    expect(sv, "count", "2");
    expect(sv, "downgraded.0.sv", r#""20:20000000-20450000""#);
    expect(sv, "downgraded.0.annotsv_class", r#""4""#);
    // Set aside, not reclassified: the call keeps AnnotSV's class.
    expect(sv, "downgraded.0.acmg_class", r#""4""#);
    expect(sv, "downgraded.0.rule", r#""ig_tr_locus""#);
    assert_eq!(array(sv, "downgraded").len(), 1);
    assert!(string(sv, "downgraded.0.rule_detail").contains("IGFIX"));
    assert!(
        array(sv, "rows")
            .iter()
            .all(|row| string(row, "sv") != "20:20000000-20450000")
    );

    check(false);
    d.gzip(CONSENSUS_VCF, consensus_header);
    let summary = d.collect();
    let sv = data(&summary, "annotsv");
    assert_eq!(
        array(sv, "rows")
            .iter()
            .map(|row| at(row, "support"))
            .collect::<Vec<_>>(),
        [&Value::Int(1); 3]
    );

    fs::remove_file(d.path(CONSENSUS_VCF)).unwrap();
    let summary = d.collect();
    assert!(
        array(data(&summary, "annotsv"), "rows")
            .iter()
            .all(|row| at(row, "support") == &Value::Null)
    );
    d.put(CONSENSUS_VCF, b"\x1f\x8b\x08\x00not gzip\n");
    let summary = d.collect();
    expect(data(&summary, "annotsv"), "count", "3");
    assert!(
        matches!(at(data(&summary, "annotsv"), "consensus_note"), Value::Str(s) if s.contains("could not be read"))
    );
    d.put(CHECKED, raw);
    expect(section(&d.collect(), "annotsv"), "state", r#""unreadable""#);
    fs::remove_file(d.path(CHECKED)).unwrap();
    let summary = d.collect();
    expect(section(&summary, "annotsv"), "state", r#""missing""#);
    assert!(
        array(&summary, "not_run")
            .iter()
            .any(|item| matches!(item, Value::Str(s) if s.contains("AnnotSV")))
    );
}

fn array<'a>(value: &'a Value, path: &str) -> &'a [Value] {
    let Value::Array(items) = at(value, path) else {
        panic!("{path} is not an array")
    };
    items
}

fn string<'a>(value: &'a Value, path: &str) -> &'a str {
    let Value::Str(text) = at(value, path) else {
        panic!("{path} is not a string")
    };
    text
}

fn row<'a>(value: &'a Value, path: &str, key: &str, name: &str) -> &'a Value {
    array(value, path)
        .iter()
        .find(|entry| string(entry, key) == name)
        .unwrap_or_else(|| panic!("missing {name} in {path}"))
}

#[test]
fn stranger_flags_full_mutations_and_ignores_its_outdated_vcf() {
    let d = Sample::new("stranger-status", "S");
    put_stranger(&d);
    let summary = d.collect();
    expect(
        section(&summary, "expansions"),
        "source",
        r#""expansion_hunter/S_eh_stranger.vcf""#,
    );
    let expansions = data(&summary, "expansions");
    expect(expansions, "stranger", "true");
    expect(expansions, "no_status", "1");
    expect(
        expansions,
        "flagged",
        r#"[{"locus":"LOCUS_B","repeat_count":"20/75","status":"full_mutation","sizing":"unknown"}]"#,
    );
    assert_eq!(
        array(expansions, "key_loci")
            .iter()
            .map(|item| string(item, "locus"))
            .collect::<Vec<_>>(),
        EH_LOCI
    );

    d.old(STRANGER);
    d.put(STR, fs::read(d.path(STR)).unwrap());
    let summary = d.collect();
    expect(
        section(&summary, "expansions"),
        "source",
        r#""expansion_hunter/S_eh.vcf""#,
    );
    let expansions = data(&summary, "expansions");
    expect(expansions, "stranger", "false");
    expect(expansions, "stranger_outdated", "true");
}

fn repeat_reading<'a>(summary: &'a Value, locus: &str) -> &'a Value {
    row(data(summary, "expansions"), "readings", "locus", locus)
}

fn ugt1a1_call(summary: &Value, genotype: &str, agreement: &str) {
    let ugt = repeat_reading(summary, "UGT1A1");
    assert_eq!(string(ugt, "genotype"), genotype);
    assert_eq!(string(ugt, "agreement"), agreement);
}

#[test]
fn extra_repeats_keep_the_two_cftr_tracts_and_ugt1a1_agreement() {
    let d = Sample::new("extra-repeats-exa", "S");
    put_extra_repeats(&d, extra_repeats_exa());
    let summary = d.collect();
    let expansions = data(&summary, "expansions");
    assert_eq!(
        array(expansions, "loci")
            .iter()
            .map(|locus| string(locus, "locus"))
            .filter(|locus| locus.starts_with("CFTR"))
            .collect::<Vec<_>>(),
        ["CFTR_T", "CFTR_TG"]
    );
    expect(
        expansions,
        "not_graded",
        r#"{"CFTR":"the CFTR tract","UGT1A1":"the UGT1A1 repeat"}"#,
    );
    let cftr = repeat_reading(&summary, "CFTR");
    expect(cftr, "genotype", r#""TG11/TG12 5T/7T""#);
    let pairings = array(cftr, "pairings");
    assert_eq!(pairings.len(), 2);
    assert!(pairings.contains(&Value::Str("TG12-5T/TG11-7T".into())));
    expect(cftr, "five_t", "true");
    expect(cftr, "phase", r#""not_needed""#);
    assert!(string(cftr, "reading").starts_with("5T: 1 copy with the 5T poly-T tract"));
    assert!(string(cftr, "reading").contains("No R117H copy"));
    ugt1a1_call(&summary, "TA6/TA7", "agrees");
    assert!(string(repeat_reading(&summary, "UGT1A1"), "reading").contains("TA6/TA7"));
    let slc6a4 = repeat_reading(&summary, "SLC6A4");
    expect(slc6a4, "status", r#""not_tested""#);
    assert!(string(slc6a4, "source").contains("37032427"));
}

#[test]
fn extra_repeats_without_5t_or_a_pharmcat_call() {
    let d = Sample::new("extra-repeats-exb", "S");
    put_extra_repeats(&d, extra_repeats_exb());
    let summary = d.collect();
    let cftr = repeat_reading(&summary, "CFTR");
    expect(cftr, "genotype", r#""TG11-7T/TG11-7T""#);
    expect(cftr, "five_t", "false");
    assert!(string(cftr, "reading").starts_with("No 5T copy"));
    ugt1a1_call(&summary, "TA6/TA6", "not_compared");
}

#[test]
fn extra_repeats_keep_unknown_phase_and_pharmcat_disagreement() {
    let d = Sample::new("extra-repeats-exc", "S");
    put_extra_repeats(
        &d,
        ExtraRepeats {
            tg: "12/12",
            t: "5/7",
            ugt: "8/8",
            r117h: Some("G/A"),
            pharmcat: Some("*1/*1"),
            ..ExtraRepeats::default()
        },
    );
    let summary = d.collect();
    let cftr = repeat_reading(&summary, "CFTR");
    expect(cftr, "genotype", r#""TG12-5T/TG12-7T""#);
    expect(cftr, "phase", r#""unknown""#);
    assert!(string(cftr, "reading").contains("phase unknown"));
    assert!(string(cftr, "reading").contains("TG12 on the 5T copy"));
    ugt1a1_call(&summary, "TA7/TA7", "differs");
}

#[test]
fn extra_repeats_put_r117h_in_cis_with_two_5t_copies_and_name_ugt1a1_stars() {
    let d = Sample::new("extra-repeats-exd", "S");
    put_extra_repeats(
        &d,
        ExtraRepeats {
            tg: "11/12",
            t: "5/5",
            ugt: "6/9",
            r117h: Some("G/A"),
            ..ExtraRepeats::default()
        },
    );
    let summary = d.collect();
    expect(repeat_reading(&summary, "CFTR"), "phase", r#""in_cis""#);
    assert_eq!(
        string(repeat_reading(&summary, "UGT1A1"), "genotype"),
        "TA5/TA8"
    );
}

#[test]
fn extra_repeats_without_opt_in_explain_how_to_add_the_loci() {
    let d = Sample::new("extra-repeats-exe", "S");
    put_extra_repeats(&d, ExtraRepeats::default());
    let summary = d.collect();
    for locus in ["CFTR", "UGT1A1"] {
        let reading = repeat_reading(&summary, locus);
        expect(reading, "status", r#""not_sized""#);
        assert!(
            string(reading, "reading")
                .contains("STR_EXTRA_LOCI=yes ./scripts/setup.sh --strchive-data <genome_dir>")
        );
    }
    expect(
        repeat_reading(&summary, "SLC6A4"),
        "status",
        r#""not_tested""#,
    );
}

fn combined_ugt1a1_agrees(case: &str, pharmcat: &str) {
    let d = Sample::new(case, "S");
    put_extra_repeats(
        &d,
        ExtraRepeats {
            ugt: "7/8",
            pharmcat: Some(pharmcat),
            ..ExtraRepeats::default()
        },
    );
    ugt1a1_call(&d.collect(), "TA6/TA7", "agrees");
}

#[test]
fn a_ta6_pair_is_not_named_star_1_star_1_beside_a_coding_allele_call() {
    // TA6 is the promoter of *1 and of *6 alike: *6 is a coding variant the
    // repeat does not read, so two TA6 copies are not a *1/*1 haplotype call.
    let d = Sample::new("extra-repeats-ugt1a1-star6", "S");
    put_extra_repeats(
        &d,
        ExtraRepeats {
            ugt: "7/7",
            pharmcat: Some("*6/*6"),
            ..ExtraRepeats::default()
        },
    );
    let summary = d.collect();
    ugt1a1_call(&summary, "TA6/TA6", "agrees");
    let ugt = repeat_reading(&summary, "UGT1A1");
    expect(ugt, "pharmcat", r#""*6/*6""#);
    let reading = string(ugt, "reading");
    assert!(
        reading.starts_with("TA6/TA6 (*1/*1 at the promoter, 7/7 TA units"),
        "{reading}"
    );
    assert!(
        reading.contains("does not read coding alleles such as *6"),
        "{reading}"
    );
    assert!(
        reading.contains("the same number of *28 and *37 copies"),
        "{reading}"
    );
}

#[test]
fn extra_repeats_do_not_compare_an_incomplete_ugt1a1_call() {
    let d = Sample::new("extra-repeats-incomplete-ugt1a1", "S");
    put_extra_repeats(
        &d,
        ExtraRepeats {
            ugt: "7/7",
            ..ExtraRepeats::default()
        },
    );
    let cpic = "Gene\tDiplotype\tPhenotype\tStatus\n\
UGT1A1\t*1/*1\tNormal Metabolizer\t";
    put_cpic_verified(&d, &format!("{cpic}incomplete\n"), None);
    let summary = d.collect();
    ugt1a1_call(&summary, "TA6/TA6", "not_compared");
    let ugt = repeat_reading(&summary, "UGT1A1");
    expect(ugt, "pharmcat", r#"".""#);
    assert!(string(ugt, "reading").contains("Not compared with PharmCAT"));

    put_cpic_verified(&d, &format!("{cpic}normal\n"), None);
    let summary = d.collect();
    ugt1a1_call(&summary, "TA6/TA6", "agrees");
    expect(repeat_reading(&summary, "UGT1A1"), "pharmcat", r#""*1/*1""#);
}

#[test]
fn extra_repeats_do_not_compare_a_non_normal_ugt1a1_call_with_unread_sites() {
    let d = Sample::new("extra-repeats-ugt1a1-unread-sites", "S");
    put_extra_repeats(
        &d,
        ExtraRepeats {
            ugt: "7/8",
            ..ExtraRepeats::default()
        },
    );
    let cpic = "Gene\tDiplotype\tPhenotype\tStatus\n\
UGT1A1\t*1/*28\tIntermediate Metabolizer";
    put_cpic_verified(
        &d,
        &format!("{cpic} [incomplete: positions not read: rs1]\tnon-normal\n"),
        None,
    );

    let summary = d.collect();
    ugt1a1_call(&summary, "TA6/TA7", "not_compared");
    let ugt = repeat_reading(&summary, "UGT1A1");
    expect(ugt, "status", r#""read""#);
    expect(ugt, "pharmcat", r#"".""#);
    let reading = string(ugt, "reading");
    assert!(reading.contains("1 decreased-function allele"), "{reading}");
    assert!(
        reading.contains("did not read all defining positions"),
        "{reading}"
    );

    put_cpic_verified(&d, &format!("{cpic}\tnon-normal\n"), None);
    let summary = d.collect();
    ugt1a1_call(&summary, "TA6/TA7", "agrees");
    expect(
        repeat_reading(&summary, "UGT1A1"),
        "pharmcat",
        r#""*1/*28""#,
    );
}

#[test]
fn extra_repeats_compare_a_combined_pharmcat_allele() {
    combined_ugt1a1_agrees("extra-repeats-exf", "*80+*28/*1");
}

#[test]
fn extra_repeats_compare_a_bracketed_pharmcat_allele() {
    combined_ugt1a1_agrees("extra-repeats-exg", "[*80 + *28]/*1");
}

#[test]
fn extra_repeats_describe_one_r117h_copy_without_5t() {
    let d = Sample::new("extra-repeats-exh", "S");
    put_extra_repeats(
        &d,
        ExtraRepeats {
            t: "7/9",
            r117h: Some("G/A"),
            ..extra_repeats_exb()
        },
    );
    let summary = d.collect();
    let cftr = repeat_reading(&summary, "CFTR");
    expect(cftr, "five_t", "false");
    expect(cftr, "r117h", r#""G/A""#);
    let reading = string(cftr, "reading");
    assert!(reading.contains("R117H (G/A) is read"));
    assert!(reading.contains("7T or 9T copy"));
    assert!(!reading.contains("does not change how a CFTR finding is read"));
}

#[test]
fn extra_repeats_without_a_traits_table_say_r117h_was_not_read() {
    let d = Sample::new("extra-repeats-exi", "S");
    put_extra_repeats(&d, extra_repeats_exb());
    assert!(string(repeat_reading(&d.collect(), "CFTR"), "reading").contains("R117H was not read"));
}

#[test]
fn extra_repeats_do_not_assign_function_to_an_unnamed_ta_length() {
    let d = Sample::new("extra-repeats-exj", "S");
    put_extra_repeats(
        &d,
        ExtraRepeats {
            ugt: "7/11",
            pharmcat: Some("*1/*1"),
            ..ExtraRepeats::default()
        },
    );
    let summary = d.collect();
    ugt1a1_call(&summary, "TA6/TA10", "not_compared");
    let reading = string(repeat_reading(&summary, "UGT1A1"), "reading");
    assert!(reading.contains("not compared with PharmCAT"));
    assert!(!reading.contains("decreased-function"));
}

#[test]
fn extra_repeats_put_two_r117h_copies_on_both_poly_t_lengths() {
    let d = Sample::new("extra-repeats-exk", "S");
    put_extra_repeats(
        &d,
        ExtraRepeats {
            t: "7/9",
            r117h: Some("A/A"),
            ..extra_repeats_exb()
        },
    );
    let summary = d.collect();
    let cftr = repeat_reading(&summary, "CFTR");
    expect(cftr, "five_t", "false");
    let reading = string(cftr, "reading");
    assert!(reading.contains("R117H (A/A) is read: it sits on both copies (7T and 9T)"));
    assert!(!reading.contains("it sits on a 7T or 9T copy"));
}

#[test]
fn extra_repeats_put_two_r117h_copies_on_both_7t_copies() {
    let d = Sample::new("extra-repeats-exl", "S");
    put_extra_repeats(
        &d,
        ExtraRepeats {
            r117h: Some("A/A"),
            ..extra_repeats_exb()
        },
    );
    assert!(
        string(repeat_reading(&d.collect(), "CFTR"), "reading")
            .contains("R117H (A/A) is read: it sits on both 7T copies")
    );
}

#[test]
fn extra_repeats_explain_why_an_unreadable_traits_table_cannot_phase_r117h() {
    let d = Sample::new("extra-repeats-bad-traits", "S");
    put_extra_repeats(
        &d,
        ExtraRepeats {
            tg: "12/12",
            t: "5/7",
            ugt: "7/8",
            ..ExtraRepeats::default()
        },
    );
    d.put(TRAITS, "rsid\tgenotype\tstatus\nrs78655421\tG/A\tcalled\n");
    let summary = d.collect();
    let cftr = repeat_reading(&summary, "CFTR");
    expect(cftr, "phase", r#""not_read""#);
    assert!(string(cftr, "reading").contains("traits table is unreadable"));
}

#[test]
fn extra_repeats_identify_traits_and_pharmcat_tables_from_earlier_runs() {
    let d = Sample::new("extra-repeats-stale-side-tables", "S");
    let status = format!(
        "meta\tstarted_epoch\t{STARTED}\nstep\t09\tok\nstep\t27\tskipped\nstep\t42\tskipped\n"
    );
    put_extra_repeats(
        &d,
        ExtraRepeats {
            tg: "12/12",
            t: "5/7",
            ugt: "7/8",
            r117h: Some("G/A"),
            pharmcat: Some("*1/*28"),
            side_epoch: Some(STARTED - 60),
            run_status: Some(&status),
            ..ExtraRepeats::default()
        },
    );
    let summary = d.collect();
    assert!(
        string(repeat_reading(&summary, "CFTR"), "reading")
            .contains("R117H from step 42's traits table of an earlier run")
    );
    let ugt = repeat_reading(&summary, "UGT1A1");
    expect(ugt, "genotype", r#""TA6/TA7""#);
    expect(ugt, "pharmcat", r#"".""#);
    expect(ugt, "agreement", r#""not_compared""#);
    assert!(
        string(ugt, "reading").contains("step 27's table is from an earlier run"),
        "{}",
        string(ugt, "reading")
    );
}

#[test]
fn a_substitution_in_a_poly_c_tract_is_not_called_a_length_variant() {
    // m.16189T>C changes a base, not the length of the C run.
    let d = Sample::new("mito-polyc-substitution", "S");
    put_mito_calls(&d);
    let summary = d.collect();
    let polyc = array(data(&summary, "mito"), "polyc_heteroplasmic");
    let substitution = |site: &Value| matches!(site, Value::Object(o) if matches!(o.get("substitution"), Some(Value::Bool(true))));
    assert_eq!(
        polyc
            .iter()
            .map(|site| (string(site, "variant"), substitution(site)))
            .collect::<Vec<_>>(),
        [("chrM:302 AC>ACC,A", false), ("chrM:16189 T>C", true)]
    );
}

#[test]
fn mito_polyc_and_allele_specific_annotation_keep_distinct_readings() {
    let d = Sample::new("mito-annotation", "S");
    put_mito_calls(&d);
    let summary = d.collect();
    let mito = data(&summary, "mito");
    expect(mito, "pass", "4");
    expect(mito, "heteroplasmic", "1");
    assert_eq!(
        array(mito, "polyc_heteroplasmic")
            .iter()
            .map(|site| string(site, "variant"))
            .collect::<Vec<_>>(),
        ["chrM:302 AC>ACC,A", "chrM:16189 T>C"]
    );
    expect(
        mito,
        "heteroplasmic_sites",
        r#"[{"pos":3243,"ref":"A","alt":"G","af":0.3,"origin_edge":false,"low_af":false}]"#,
    );

    put_mito_databases(&d);
    annotate_mito(&d, true);
    let table = fs::read_to_string(d.path(MITO_ANNOTATION)).unwrap();
    let mut lines = table.lines().filter(|line| !line.starts_with("# "));
    let headers: Vec<_> = lines.next().unwrap().split('\t').collect();
    let rows: Vec<std::collections::BTreeMap<_, _>> = lines
        .map(|line| headers.iter().copied().zip(line.split('\t')).collect())
        .collect();
    assert_eq!(rows.len(), 6);
    let allele = |pos, reference, alt| {
        rows.iter()
            .find(|row| (row["pos"], row["ref"], row["alt"]) == (pos, reference, alt))
            .unwrap()
    };
    let insertion = allele("302", "A", "AC");
    assert_eq!(
        (insertion["gnomad_af_het"], insertion["af"]),
        ("0.2", "0.4")
    );
    assert_eq!(allele("302", "AC", "A")["af"], "0.1");
    let hit = allele("3243", "A", "G");
    assert_eq!(
        (
            hit["clinvar_significance"],
            hit["clinvar_review"],
            hit["clinvar_condition"],
            hit["gnomad_af_hom"],
            hit["gnomad_af_het"]
        ),
        (
            "Pathogenic",
            "reviewed_by_expert_panel",
            "MELAS",
            "0.00002",
            "0.0003"
        )
    );
    assert_eq!(allele("16189", "T", "C")["clinvar_significance"], ".");

    let summary = d.collect();
    let annotation = at(data(&summary, "mito"), "annotation");
    expect(annotation, "clinvar_plp", "1");
    assert!(
        array(annotation, "variants")
            .iter()
            .all(|item| !matches!(string(item, "pos"), "73" | "9000"))
    );

    // Without a ClinVar file no allele was looked up: the summary gives no
    // count, not a count of 0, and says why.
    annotate_mito(&d, false);
    let summary = d.collect();
    let annotation = at(data(&summary, "mito"), "annotation");
    assert!(
        string(annotation, "clinvar").starts_with("not annotated"),
        "{annotation:?}"
    );
    assert!(
        matches!(annotation, Value::Object(fields) if !fields.contains_key("clinvar_plp")),
        "{annotation:?}"
    );
}

#[test]
fn a_parascopy_locus_whose_regions_differ_keeps_its_reading() {
    let d = Sample::new("parascopy-partial", "S");
    put_parascopy_catalog(&d);
    // A partial PMS2 deletion: one region at 3, the other at 4, both PASS.
    d.put(
        "paralogs/S_pms2_pms2cl_copy_number.tsv",
        format!(
            "{SMN_HEADER}chr7\t5896085\t5940000\tPMS2\tPASS\t4\t40\t.\t.\t.\t*\n\
        chr7\t5940000\t5986844\tPMS2\tPASS\t3\t40\t.\t.\t.\t*\n"
        ),
    );
    let summary = d.collect();
    let pms2 = row(data(&summary, "parascopy"), "loci", "table", "pms2_pms2cl");
    expect(pms2, "status", r#""called""#);
    expect(pms2, "cn", "null");
    assert!(
        string(pms2, "reading").contains("Lynch syndrome"),
        "the catalog's reading stays: {pms2:?}"
    );
    assert!(
        string(pms2, "text").contains("chr7:5940001-5986844 3 (quality 40, filter PASS)")
            && string(pms2, "text").contains("agCN differs between the regions of the locus"),
        "{pms2:?}"
    );
}

#[test]
fn parascopy_catalog_survives_missing_smn_and_unreadable_loci() {
    let d = Sample::new("parascopy-catalog", "S");
    put_parascopy_catalog(&d);
    let summary = d.collect();
    expect(section(&summary, "parascopy"), "state", r#""ok""#);
    let p = data(&summary, "parascopy");
    expect(p, "hba.alpha_globin_genes", r#""4""#);
    assert!(!hba_not_assessed(&summary));
    expect(p, "smn1.cn", "null");
    expect(
        p,
        "reading",
        r#""no SMN1 table (step 35 wrote no SMN copy-number table): no carrier reading""#,
    );
    assert_eq!(
        array(p, "loci")
            .iter()
            .map(|locus| string(locus, "table"))
            .collect::<Vec<_>>(),
        ["gba1", "c4", "amy1", "mine"]
    );
    let locus = |name| row(p, "loci", "table", name);
    let gba = locus("gba1");
    expect(gba, "cn", "4");
    expect(gba, "status", r#""called""#);
    expect(
        gba,
        "text",
        r#""4 (2 region(s), quality 38 or more, filter PASS)""#,
    );
    expect(gba, "genes", r#""GBA1,GBAP1""#);
    assert!(string(gba, "reading").contains("Gaucher"));
    let c4 = locus("c4");
    expect(c4, "cn", "null");
    expect(c4, "status", r#""called""#);
    assert!(
        string(c4, "reading").contains("C4A and C4B together"),
        "a called locus keeps the catalog's reading: {c4:?}"
    );
    assert!(string(c4, "text").contains("chr6:31980532-31990000 5 (quality 40, filter PASS)"));
    assert!(string(c4, "text").contains("4 (quality 12, filter LowQual)"));
    expect(locus("amy1"), "status", r#""not assessed""#);
    expect(
        locus("amy1"),
        "text",
        r#""not assessed: no read over chr1:103745407-103761087""#,
    );
    let mine = locus("mine");
    expect(mine, "cn", "2");
    expect(mine, "genes", r#""mine""#);
    expect(mine, "reading", r#"".""#);

    d.put(C4, "chrom\tstart\tend\tagCN\nchr6\t1\t2\t4\n");
    let summary = d.collect();
    let p = data(&summary, "parascopy");
    expect(row(p, "loci", "table", "c4"), "status", r#""unreadable""#);
    expect(p, "hba.alpha_globin_genes", r#""4""#);

    d.put(
        "paralogs/S_notch2_copy_number.tsv",
        format!("{SMN_HEADER}chr1\t120000000\t120100000\tNOTCH2\tPASS\t<5\t30\t.\t.\t.\t*\n"),
    );
    let summary = d.collect();
    let bound = row(data(&summary, "parascopy"), "loci", "table", "notch2");
    expect(bound, "status", r#""not resolved""#);
    expect(bound, "cn", "null");
    assert!(
        string(bound, "text")
            .ends_with(": no region with a whole copy number, filter PASS and quality 20 or more")
    );
}

fn hba_not_assessed(summary: &Value) -> bool {
    array(summary, "not_assessed")
        .iter()
        .any(|item| matches!(item, Value::Str(text) if text.starts_with("HBA1/HBA2 copy number")))
}

#[test]
fn hba_is_assessed_by_depth_or_by_two_called_paraphase_genes() {
    let d = Sample::new("hba-assessment", "S");
    d.put(SMN, format!("{SMN_HEADER}{SMN_ELSEWHERE}{SMN_EXON_7}"));
    let summary = d.collect();
    assert!(hba_not_assessed(&summary));
    expect(
        data(&summary, "parascopy"),
        "smn1_marker.status",
        r#""not assessed""#,
    );
    d.put(MARKER, "metric\tvalue\nstatus\tmaybe\n");
    expect(
        data(&d.collect(), "parascopy"),
        "smn1_marker.status",
        r#""not assessed""#,
    );

    d.put(HBA, HBA_DEPTH_3);
    let summary = d.collect();
    expect(
        data(&summary, "parascopy"),
        "hba.alpha_globin_genes",
        r#""3""#,
    );
    assert!(!hba_not_assessed(&summary));
    d.put(HBA, HBA_LOW);
    assert!(hba_not_assessed(&d.collect()));

    for path in [SMN, MARKER, HBA] {
        fs::remove_file(d.path(path)).unwrap();
    }
    let summary = d.collect();
    for step in [
        "SMN1/SMN2 copy number (Parascopy, short reads)",
        "Paralog genes (Paraphase, PacBio HiFi)",
    ] {
        assert!(array(&summary, "not_run").contains(&Value::Str(step.into())));
    }
    for (rows, not_assessed) in [
        (format!("{HBA1}{HBA2}"), false),
        ("smn1\tSMN1\t2\tcalled\t.\t4\t90\t31\n".into(), true),
        (HBA1.into(), true),
        (format!("{HBA1}hba\tHBA2\t.\tno call\t.\t.\t90\t31\n"), true),
    ] {
        d.put(PARAPHASE_CN, format!("{PARAPHASE_HEADER}{rows}"));
        assert_eq!(hba_not_assessed(&d.collect()), not_assessed, "{rows}");
    }
}

#[test]
fn cn_tables_read_dosage_only_and_reject_cut_short_rows_and_headers() {
    let only = Sample::new("dosage-only", "S");
    put_dosage_only(&only);
    let summary = only.collect();
    let dosage = array(data(&summary, "parascopy"), "dosage");
    assert_eq!(
        dosage
            .iter()
            .map(|row| string(row, "copies"))
            .collect::<Vec<_>>(),
        ["3"]
    );

    let d = Sample::new("cn-tables", "S");
    d.put(SMN, format!("{SMN_HEADER}{SMN_EXON_7}"));
    put_cn_tables(&d);
    let summary = d.collect();
    let p = data(&summary, "parascopy");
    expect(p, "cyp21a2.finding", r#""deletion""#);
    assert_eq!(
        array(p, "dosage")
            .iter()
            .map(|row| (
                string(row, "locus"),
                string(row, "status"),
                string(row, "copies")
            ))
            .collect::<Vec<_>>(),
        [
            ("HP", "called", "3"),
            ("LCE3BC", "called", "1"),
            ("CCL3L1", "not assessed", ".")
        ],
    );

    for (path, contents) in [
        (DOSAGE, format!("{DOSAGE_HEADER}HP\tcalled\n")),
        (
            INTERVALS,
            format!("{IV_COLS}{INTERVAL_UNCHANGED}AZFc\tAZFc\n"),
        ),
        (DOSAGE, "locus\tstatus\n".into()),
        (INTERVALS, "locus\tname\tstatus\n".into()),
        (SMN, "chrom\tstart\tend\tagCN\n".into()),
    ] {
        d.put(path, &contents);
        expect(
            section(&d.collect(), "parascopy"),
            "state",
            r#""unreadable""#,
        );
        fs::remove_file(d.path(path)).unwrap();
    }

    d.put(SMN, format!("{SMN_HEADER}{SMN_EXON_7}"));
    for (header, status) in [
        ("chrom\tstart\tend\tlocus\n", r#""unreadable""#),
        (SMN_HEADER, r#""not assessed""#),
    ] {
        d.put(GBA, header);
        let summary = d.collect();
        expect(
            row(data(&summary, "parascopy"), "loci", "table", "gba1"),
            "status",
            status,
        );
    }
}

#[test]
fn hla_keeps_single_allele_quality_and_only_withholds_genes_pharmcat_uses() {
    let d = Sample::new("hla-allele-quality", "S");
    put_hla_allele_quality(&d);
    let summary = d.collect();
    let hla = data(&summary, "hla");
    let locus = |name| row(hla, "loci", "gene", name);
    expect(locus("HLA-A"), "alleles", r#"["A*01:01:01"]"#);
    expect(locus("HLA-A"), "quality", r#"["60"]"#);
    expect(locus("HLA-A"), "low_confidence", "false");
    expect(locus("HLA-B"), "quality", r#"["0","40"]"#);
    expect(locus("HLA-B"), "low_confidence", "true");
    expect(locus("HLA-B"), "withheld_from_pharmcat", "true");
    expect(locus("HLA-C"), "low_confidence", "true");
    expect(locus("HLA-C"), "withheld_from_pharmcat", "false");
    let Value::Object(fields) = hla else {
        panic!("missing HLA data")
    };
    for key in ["optitype", "kir"] {
        assert!(matches!(fields.get(key), None | Some(Value::Null)), "{key}");
    }
}

/// Step 36 writes one row for a gene. Rows of HLA-B that differ are no
/// result, whatever their order: an allele T1K did not call at the gene
/// reads uncertain, not absent, because one of the rows may be the one that
/// says the second caller disagrees. The control is the passing row alone.
#[test]
fn hla_rows_of_step36_that_differ_leave_the_markers_uncertain_in_either_order() {
    let t1k = "HLA-A\t2\tHLA-A*01:01:01\t10\t60\tHLA-A*02:01:01\t9\t60\n\
               HLA-B\t2\tHLA-B*07:02:01\t10\t60\tHLA-B*08:01:01\t9\t48\n";
    let agreed = "T1K and OptiType (step 08), which agree at two fields\tT1K, OptiType";
    let head = format!(
        "Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-A\t*01:01/*02:01\tyes\t{agreed}\n"
    );
    let passed = format!("HLA-B\t*07:02/*08:01\tyes\t{agreed}\n");
    let withheld =
        "HLA-B\tindeterminate\tno\tT1K and OptiType disagree at two fields\tT1K, OptiType\n";
    let other = format!("HLA-B\t*57:01/*08:01\tyes\t{agreed}\n");
    let markers = |name: &str, rows: &str| {
        let d = Sample::new(name, "S");
        d.put(HLA_GENOTYPES, t1k);
        d.put(CONSENSUS, format!("{head}{rows}"));
        let summary = d.collect();
        let derived = at(data(&summary, "hla"), "derived");
        let of = |allele: &str| {
            let r = row(derived, "alleles", "allele", allele);
            (
                string(r, "state").to_owned(),
                string(r, "reason").to_owned(),
            )
        };
        (of("B*57:01"), of("B*58:01"), of("A*31:01"))
    };
    for (name, rows) in [
        ("hla-rows-pass-withheld", format!("{passed}{withheld}")),
        ("hla-rows-withheld-pass", format!("{withheld}{passed}")),
        ("hla-rows-pass-other", format!("{passed}{other}")),
        ("hla-rows-other-pass", format!("{other}{passed}")),
    ] {
        let (b57, b58, a31) = markers(name, &rows);
        for (state, reason) in [b57, b58] {
            assert_eq!(state, "uncertain", "{name}");
            assert_eq!(
                reason,
                "step 36's table holds rows of this gene that differ; T1K's call alone does not rule this allele out",
                "{name}"
            );
        }
        assert_eq!(a31.0, "absent", "{name}");
    }
    for (name, rows) in [
        ("hla-rows-pass", passed.clone()),
        ("hla-rows-pass-twice", format!("{passed}{passed}")),
    ] {
        let (b57, b58, _) = markers(name, &rows);
        for (state, reason) in [b57, b58] {
            assert_eq!((state.as_str(), reason.as_str()), ("absent", ""), "{name}");
        }
    }
}

/// Two rows of HLA-B that both withhold the gene, for other reasons, are
/// two results too: the first one must not decide whether T1K's call alone
/// rules a marker out. A row that names the gene in quotes is a row of the
/// gene, and a row cut short (no reason) says nothing of the gene. The
/// markers T1K did not call read uncertain, in either order. The control
/// is the first row alone, and that row twice.
#[test]
fn hla_rows_of_step36_with_other_reasons_or_damage_leave_the_markers_uncertain_in_either_order() {
    let t1k = "HLA-A\t2\tHLA-A*01:01:01\t10\t60\tHLA-A*02:01:01\t9\t60\n\
               HLA-B\t2\tHLA-B*07:02:01\t10\t60\tHLA-B*08:01:01\t9\t48\n";
    let head = "Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-A\t*01:01/*02:01\tyes\tT1K and OptiType (step 08), which agree at two fields\tT1K, OptiType\n";
    let one_allele = "HLA-B\tindeterminate\tno\tOptiType reported only one allele\tT1K, OptiType\n";
    let disagree =
        "HLA-B\tindeterminate\tno\tT1K and OptiType disagree at two fields\tT1K, OptiType\n";
    let quoted = disagree.replacen("HLA-B", "\"HLA-B\"", 1);
    let cut = "HLA-B\tindeterminate\tno\n";
    let markers = |name: &str, rows: String| {
        let d = Sample::new(name, "S");
        d.put(HLA_GENOTYPES, t1k);
        d.put(CONSENSUS, format!("{head}{rows}"));
        let summary = d.collect();
        let derived = at(data(&summary, "hla"), "derived");
        let of = |allele: &str| {
            let r = row(derived, "alleles", "allele", allele);
            (
                string(r, "state").to_owned(),
                string(r, "reason").to_owned(),
            )
        };
        (of("B*57:01"), of("B*58:01"), of("A*31:01"))
    };
    const DIFFER: &str = "step 36's table holds rows of this gene that differ; T1K's call alone does not rule this allele out";
    const DAMAGED: &str = "step 36's table holds a damaged row of this gene; T1K's call alone does not rule this allele out";
    for (name, rows, why) in [
        ("reasons", format!("{one_allele}{disagree}"), DIFFER),
        (
            "reasons-reversed",
            format!("{disagree}{one_allele}"),
            DIFFER,
        ),
        ("quoted", format!("{one_allele}{quoted}"), DIFFER),
        ("quoted-reversed", format!("{quoted}{one_allele}"), DIFFER),
        ("cut", format!("{one_allele}{cut}"), DAMAGED),
        ("cut-reversed", format!("{cut}{one_allele}"), DAMAGED),
        ("cut-alone", cut.to_owned(), DAMAGED),
    ] {
        let (b57, b58, a31) = markers(&format!("hla-withheld-{name}"), rows);
        for (state, reason) in [b57, b58] {
            assert_eq!(
                (state.as_str(), reason.as_str()),
                ("uncertain", why),
                "{name}"
            );
        }
        assert_eq!(a31.0, "absent", "{name}");
    }
    for (name, rows) in [
        ("one", one_allele.to_owned()),
        ("twice", format!("{one_allele}{one_allele}")),
    ] {
        let (b57, b58, _) = markers(&format!("hla-withheld-{name}"), rows);
        for (state, reason) in [b57, b58] {
            assert_eq!((state.as_str(), reason.as_str()), ("absent", ""), "{name}");
        }
    }
}

#[test]
fn roh_upd_and_relationship_depend_on_the_distribution_of_long_runs() {
    let catalog =
        fs::read_to_string(std::path::Path::new(REPO).join("assets/imprinted_regions.tsv"))
            .unwrap();
    let rows: Vec<Vec<_>> = catalog
        .lines()
        .filter(|line| !line.starts_with('#'))
        .skip(1)
        .map(|line| line.split('\t').collect())
        .collect();
    assert_eq!(
        rows.iter().map(|row| row[0]).collect::<Vec<_>>(),
        ["chr6", "chr7", "chr11", "chr14", "chr15", "chr20"]
    );
    assert!(
        rows.iter()
            .all(|row| row[6].split(';').all(|pmid| pmid.parse::<u64>().is_ok()))
    );

    let d = Sample::new("roh-upd", "S");
    put_roh_with_sites(&d, UPD_RUNS);
    let summary = d.collect();
    let roh = data(&summary, "roh");
    expect(roh, "upd_flag.chrom", r#""chr15""#);
    expect(roh, "upd_flag.mb", "81.5");
    expect(roh, "relationship", "null");
    expect(roh, "upd_flag.imprinted.0.maternal_upd", r#""-""#);
    expect(roh, "upd_flag.imprinted.0.paternal_upd", r#""-""#);
    check_f_roh(roh, ROH_UPD_LONG_BP);

    for (runs, chr, region) in [
        (UPD_RUNS, "chr15", "15q11-q13 (SNRPN, UBE3A)"),
        (UPD_DISTAL, "chr15", "15q11-q13 (SNRPN, UBE3A)"),
        (
            "RG\tS\tchr7\t70000001\t110000000\t40000000\t900\t50\n",
            "chr7",
            "7p12 (GRB10), 7q32 (MEST)",
        ),
    ] {
        put_roh_with_sites(&d, runs);
        let summary = d.collect();
        let roh = data(&summary, "roh");
        assert_eq!(string(roh, "upd_flag.chrom"), chr);
        let imprinted = array(roh, "upd_flag.imprinted");
        assert_eq!(imprinted.len(), 1);
        assert_eq!(string(&imprinted[0], "region"), region);
        assert_eq!(string(&imprinted[0], "maternal_upd"), "-");
    }

    put_roh_with_sites(&d, UPD_OVER_HALF);
    let summary = d.collect();
    expect(data(&summary, "roh"), "upd_flag.chrom", r#""chr2""#);

    put_roh_spread(&d);
    let summary = d.collect();
    let roh = data(&summary, "roh");
    expect(roh, "upd_flag", "null");
    check_f_roh(roh, 12 * SPREAD_LENGTH);
    expect(
        roh,
        "relationship",
        r#""first cousins once removed (F 1/32)""#,
    );

    put_roh_with_sites(&d, "RG\tS\tchr2\t10000001\t13000000\t3000000\t900\t50\n");
    let summary = d.collect();
    let roh = data(&summary, "roh");
    expect(roh, "f_roh", "0.0");
    expect(
        roh,
        "relationship",
        r#""below the second-cousin range (F < 1/128); does not exclude distantly related parents""#,
    );

    put_roh_with_sites(&d, "RG\tS\tchr2\t10000001\t15000000\t5000000\t900\t50\n");
    let summary = d.collect();
    let roh = data(&summary, "roh");
    expect(roh, "long_mb", "5.0");
    assert_eq!(array(roh, "autosomal_over_5mb").len(), 1);
}

fn check_f_roh(roh: &Value, bases: u64) {
    let Value::Float(value) = at(roh, "f_roh") else {
        panic!("F_ROH is not numeric")
    };
    assert!((value - bases as f64 / ROH_DENOM).abs() < 0.001, "{value}");
}

#[test]
fn cnvpytor_counts_significant_calls_and_filters_by_sex_and_quality() {
    let d = Sample::new("cnvpytor-filters", "S");
    put_cnv_calls(&d);
    for (sex, kept) in [(Some("female"), "1"), (Some("male"), "2"), (None, "2")] {
        let summary = d.collect_with_sex(sex);
        let cnv = data(&summary, "cnvpytor");
        expect(cnv, "significant", "5");
        expect(cnv, "significant_filtered", kept);
        if sex == Some("female") {
            expect(
                cnv,
                "dropped",
                r#"{"q0":1,"gap":1,"band":1,"chry_female":1}"#,
            );
        }
    }
}

#[test]
fn karyotypes_use_plausible_copy_numbers_and_enough_x_sites() {
    let d = Sample::new("karyotype-copy-numbers", "S");
    for (x, y, name) in KARYOTYPES {
        put_karyotype(&d, x, y);
        let summary = d.collect();
        let want = name.map_or(Value::Null, |name| Value::Str(name.into()));
        for source in ["sex_check", "sample_qc"] {
            assert_eq!(
                at(data(&summary, source), "karyotype"),
                &want,
                "{source}: {x}, {y}"
            );
        }
    }
    for sites in ["10", "", "inf"] {
        put_somalier_ratios(&d, sites, 1.02, 0.49);
        expect(data(&d.collect(), "sample_qc"), "karyotype", "null");
    }
    // One X and almost no chrY depth names 45,X only when 11 or more of
    // somalier's 17 chrY sites had reads (7 or more each, as somalier counts
    // Y_n). With none (an exome or a slice without them) chrY was not
    // measured: a ratio of 0 there is no count, and a man would read 45,X.
    // With a few, the ratio is the depth of those few. A site counts from 7
    // reads, so the ratio of counted sites is never 0: 0.08 is a deep run's
    // 8 reads where the autosomes have 100.
    for (y_sites, y) in [("0", 0.0), ("", 0.0), ("1", 0.08), ("10", 0.08)] {
        put_somalier_ratios_y(&d, "35", y_sites, 0.50, y);
        let summary = d.collect();
        let qc = data(&summary, "sample_qc");
        expect(qc, "karyotype", "null");
        expect(qc, "karyotype_sparse_y", "true");
    }
    put_somalier_ratios_y(&d, "35", "11", 0.50, 0.08);
    let summary = d.collect();
    expect(data(&summary, "sample_qc"), "karyotype", "\"45,X\"");
    assert!(
        !matches!(data(&summary, "sample_qc"), Value::Object(o) if o.contains_key("karyotype_sparse_y"))
    );
}

#[test]
fn acmg_secondary_findings_list_only_panel_genes_and_high_impact() {
    let d = Sample::new("acmg-secondary-findings", "S");
    put_acmg_secondary_findings(&d);
    let summary = d.collect();
    let sf = at(data(&summary, "clinical"), "acmg_sf");
    expect(sf, "version", r#""ACMG SF v3.3""#);
    expect(sf, "genes_on_list", "84");
    let clinvar = array(sf, "clinvar_hits");
    assert_eq!(clinvar.len(), 1);
    expect(&clinvar[0], "gene", r#""BRCA2""#);
    let high_impact = array(sf, "high_impact");
    assert_eq!(high_impact.len(), 1);
    expect(&high_impact[0], "gene", r#""TTN""#);
    expect(&high_impact[0], "consequence", r#""stop_gained""#);
}

#[test]
fn prs_format_copies_the_legacy_score_evaluations_and_applies_to() {
    use og_steps::prs::{self, Args};
    use std::io::Read;

    let d = Sample::new("prs-format-evaluations", "S");
    d.gzip("scores/PGS000018.txt.gz", "#pgs_id=PGS000018\n#HmPOS_build=GRCh38\nhm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\n1\t1100\tA\tG\t0.5\n");
    d.put(
        "plain.tsv",
        "pgs_id\ttrait_reported\nPGS000018\tCoronary artery disease\n",
    );
    d.put("female.tsv", "pgs_id\ttrait_reported\tapplies_to\tppm_id\tancestry\teffect\nPGS000018\tCoronary artery disease\tfemale\tPPM000591\tEUR\tHR 1.53\n");
    d.put(
        "results/sample/match/sample_summary.csv",
        "dataset,accession,match_status,count\nsample,PGS000018,matched,1\n",
    );
    d.gzip("results/sample/score/sample_pgs.txt.gz", "sampleset\tFID\tIID\tPGS\tSUM\tpercentile_MostSimilarPop\nsample\tHG\tHG\tPGS000018\t0.5\t81.2\n");
    d.gzip("results/sample/score/sample_popsimilarity.txt.gz", "sampleset\tFID\tIID\tPC1\tMostSimilarPop\tMostSimilarPop_LowConfidence\tREFERENCE\nsample\tHG\tHG\t0.1\tEAS\tFalse\tFalse\n");
    let shipped = std::path::Path::new(REPO).join("assets/pgs_scores.tsv");
    for (i, (label, applies_to, evaluations)) in [
        (
            shipped,
            "",
            "PGS000018\tPPM000591;PPM000594;PPM000597\tEUR;AFR;AMR\tHR 1.53;HR 1.27;HR 1.53\t1.46-1.60;1.13-1.43;1.23-1.90\tper SD;per SD;per SD\tincident coronary heart disease;incident coronary heart disease;incident coronary heart disease\n",
        ),
        (d.path("plain.tsv"), "", ""),
        (
            d.path("female.tsv"),
            "female",
            "PGS000018\tPPM000591\tEUR\tHR 1.53\n",
        ),
    ]
    .into_iter()
    .enumerate()
    {
        let out = d.path(&format!("formatted-{i}"));
        prs::run(
            &Args {
                scores: d.path("scores"),
                labels: Some(label),
                out: out.clone(),
                alleles: d.path("alleles.tsv"),
                ..Args::default()
            },
            &mut Vec::new(),
        )
        .unwrap();
        assert_eq!(fs::read_dir(&out).unwrap().count(), 4);
        let mut score = String::new();
        flate2::read::GzDecoder::new(fs::File::open(out.join("PGS000018.txt.gz")).unwrap())
            .read_to_string(&mut score)
            .unwrap();
        assert_eq!(
            score,
            "#pgs_id=PGS000018\n#pgs_name=PGS000018\n#trait_reported=Coronary artery disease\n#genome_build=GRCh38\nchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\n1\t1100\tA\tG\t0.5\n"
        );
        assert_eq!(
            fs::read_to_string(out.join(prs::CHRX_FILE)).unwrap(),
            "pgs_id\tchrx_rows\tchrx\nPGS000018\t0\tleft out\n"
        );
        assert_eq!(
            fs::read_to_string(out.join(prs::SCORE_NOTES_FILE)).unwrap(),
            format!(
                "pgs_id\tapplies_to\tambiguous_rows\tambiguous\nPGS000018\t{applies_to}\t0\tdropped\n"
            )
        );
        assert_eq!(
            fs::read_to_string(out.join(prs::EVALS_FILE)).unwrap(),
            format!(
                "pgs_id\tppm_id\tancestry\teffect{}\n{evaluations}",
                // The shipped list gives each effect its interval,
                // contrast and outcome; the other lists give none.
                if evaluations.split('\t').count() > 4 {
                    "\teffect_ci\teffect_contrast\toutcome"
                } else {
                    ""
                }
            )
        );
        if applies_to.is_empty() && !evaluations.is_empty() {
            // The other PRS table scenarios are owned by og-summary/src/prs/tests.rs.
            // Exercise the legacy EAS case through the table verb as well as the reports.
            let mut args = vec![
                "--sample".into(),
                "S".into(),
                "--sampleset".into(),
                "sample".into(),
                "--panel".into(),
                "pgsc_1000G_v1".into(),
                "--input-kind".into(),
                "gvcf".into(),
            ];
            for (flag, path) in [
                ("--results", "results"),
                ("--scores", format!("formatted-{i}").as_str()),
                ("--out", PRS),
            ] {
                args.extend([flag.into(), d.path(path).display().to_string()]);
            }
            fs::create_dir_all(d.path("prs")).unwrap();
            let mut err = Vec::new();
            assert_eq!(
                og_summary::prs::cli(&args, &mut Vec::new(), &mut err),
                0,
                "{}",
                String::from_utf8_lossy(&err)
            );
            let table = fs::read_to_string(d.path(PRS)).unwrap();
            let mut lines = table.lines();
            let header: Vec<_> = lines.next().unwrap().split('\t').collect();
            assert_eq!(&header[12..], ["Evaluated_In", "Effect", "Input"]);
            let cells: std::collections::BTreeMap<_, _> = header
                .into_iter()
                .zip(lines.next().unwrap().split('\t'))
                .collect();
            assert_eq!(
                (
                    cells["Ancestry_Group"],
                    cells["Evaluated_In"],
                    cells["Effect"]
                ),
                ("EAS", "EUR;AFR;AMR", "")
            );
        }
    }
}

/// A quoted cell of the score list can hold a tab. It must stay one cell in
/// the evaluation TSV, the summary TSV and the collected summary, with every
/// column after it in place.
#[test]
fn a_tab_in_a_quoted_label_keeps_every_prs_column_in_place() {
    use og_steps::prs::{self, Args};

    let d = Sample::new("prs-label-tab", "S");
    d.gzip("scores/PGS000018.txt.gz", "#pgs_id=PGS000018\n#HmPOS_build=GRCh38\nhm_chr\thm_pos\teffect_allele\tother_allele\teffect_weight\n1\t1100\tA\tG\t0.5\n");
    d.put(
        "labels.tsv",
        "pgs_id\ttrait_reported\tppm_id\tancestry\teffect\teffect_ci\teffect_contrast\toutcome\n\
         PGS000018\t\"Coronary\tartery disease\"\tPPM000591\tEUR\tHR 1.53\t1.46-1.60\t\"per\tSD\"\t\"incident\tCHD\"\n",
    );
    d.put(
        "results/sample/match/sample_summary.csv",
        "dataset,accession,match_status,count\nsample,PGS000018,matched,1\n",
    );
    d.gzip("results/sample/score/sample_pgs.txt.gz", "sampleset\tFID\tIID\tPGS\tSUM\tpercentile_MostSimilarPop\nsample\tHG\tHG\tPGS000018\t0.5\t81.2\n");
    d.gzip("results/sample/score/sample_popsimilarity.txt.gz", "sampleset\tFID\tIID\tPC1\tMostSimilarPop\tMostSimilarPop_LowConfidence\tREFERENCE\nsample\tHG\tHG\t0.1\tEUR\tFalse\tFalse\n");
    prs::run(
        &Args {
            scores: d.path("scores"),
            labels: Some(d.path("labels.tsv")),
            out: d.path("formatted"),
            alleles: d.path("alleles.tsv"),
            ..Args::default()
        },
        &mut Vec::new(),
    )
    .unwrap();
    // The evaluation TSV reads back as the list it came from.
    let evals = prs::Labels::read(&d.path("formatted").join(prs::EVALS_FILE)).unwrap();
    let [eval] = evals.evals("PGS000018") else {
        panic!("{:?}", evals.evals("PGS000018"))
    };
    assert_eq!(
        (
            eval.ci.as_str(),
            eval.contrast.as_str(),
            eval.outcome.as_str()
        ),
        ("1.46-1.60", "per\tSD", "incident\tCHD")
    );
    let mut args = vec![
        "--sample".into(),
        "S".into(),
        "--sampleset".into(),
        "sample".into(),
        "--panel".into(),
        "pgsc_1000G_v1".into(),
        "--input-kind".into(),
        "gvcf".into(),
    ];
    for (flag, path) in [
        ("--results", "results"),
        ("--scores", "formatted"),
        ("--out", PRS),
    ] {
        args.extend([flag.into(), d.path(path).display().to_string()]);
    }
    fs::create_dir_all(d.path("prs")).unwrap();
    let mut err = Vec::new();
    assert_eq!(
        og_summary::prs::cli(&args, &mut Vec::new(), &mut err),
        0,
        "{}",
        String::from_utf8_lossy(&err)
    );
    let summary = d.collect();
    let row = at(data(&summary, "prs"), "scores.0");
    // The label is a name in every table of the step, so its tab is a space there.
    expect(row, "condition", r#""Coronary artery disease""#);
    expect(row, "pgs_id", r#""PGS000018""#);
    expect(row, "score", r#""0.5""#);
    expect(row, "percentile", r#""81.2""#);
    expect(row, "group", r#""EUR""#);
    expect(row, "evaluated_in", r#"["EUR"]"#);
    expect(
        row,
        "effect",
        r#""HR 1.53 per\tSD (95% CI 1.46-1.60), incident\tCHD (EUR, PPM000591)""#,
    );
}

#[test]
fn secondary_findings_opt_out_keeps_primary_cpsr_and_other_clinvar_results() {
    let d = Sample::new("sf-opt-out", "S");
    d.put(
        CLINVAR,
        format!(
            "{VCF}chr1\t101\t.\tA\tT\t.\tPASS\tGENEINFO=MYH7:1;CLNSIG=Pathogenic\tGT:GQ:DP\t0/1:60:40\n\
             chr1\t102\t.\tA\tC\t.\tPASS\tGENEINFO=BRCA1:2;CLNSIG=Pathogenic\tGT:GQ:DP\t0/1:60:40\n\
             chr1\t103\t.\tA\tG\t.\tPASS\tGENEINFO=CFTR:3;CLNSIG=Pathogenic\tGT:GQ:DP\t0/1:60:40\n"
        ),
    );
    d.gzip(
        "cpsr/S.cpsr.grch38.classification.tsv.gz",
        "SYMBOL\tCLASSIFICATION\tVAR_ID\nMYH7\tPathogenic\t1_101_A_T\nBRCA1\tPathogenic\t1_102_A_C\n",
    );
    d.put(
        "clinical/S_clinical_summary.tsv",
        "GENE\tIMPACT\nMYH7\tHIGH\nBRCA1\tHIGH\n",
    );
    let before = d.collect();
    expect(data(&before, "clinvar"), "count", "3");
    expect(data(&before, "cpsr"), "classification.Pathogenic", "2");

    d.put(RUN, "meta\tcpsr_secondary_findings\tfalse\n");
    let after = d.collect();
    let clinvar = data(&after, "clinvar");
    let cpsr = data(&after, "cpsr");
    let clinical = data(&after, "clinical");
    let Value::Object(sections) = at(&after, "sections") else {
        panic!("no sections")
    };
    let Value::Object(clinical_fields) = clinical else {
        panic!("no clinical data")
    };
    let golden = loads(include_str!("acmg_opt_out.json")).unwrap();
    let Value::Array(hits) = at(clinvar, "hits") else {
        panic!("no ClinVar hits")
    };
    let snapshot = pycompat::json::Value::Array(vec![
        at(clinvar, "count").clone(),
        Value::Array(hits.iter().map(|row| at(row, "gene").clone()).collect()),
        at(cpsr, "classification.Pathogenic").clone(),
        at(cpsr, "plp.0.gene").clone(),
        at(clinical, "variants").clone(),
        Value::Bool(sections.contains_key("acmg_sf") || clinical_fields.contains_key("acmg_sf")),
    ]);
    assert_eq!(snapshot, golden);
    assert!(
        fs::read_to_string(d.path(CLINVAR))
            .unwrap()
            .contains("MYH7")
    );
}

#[test]
fn secondary_findings_opt_out_keeps_pgx_and_filters_result_counts() {
    let d = Sample::new("sf-opt-out-sections", "S");
    let header = VCF.replace(
        "#CHROM",
        "##INFO=<ID=CSQ,Description=\"Format: Allele|IMPACT|SYMBOL\">\n#CHROM",
    );
    let vcf = format!(
        "{header}chr1\t101\t.\tA\tT\t.\tPASS\tPGP_GENE=CFTR;CSQ=T|HIGH|CFTR,T|LOW|MYH7\tGT\t0/1\n\
         chr1\t102\t.\tA\tC\t.\tPASS\tGENEINFO=MYH7:1;CSQ=C|HIGH|CFTR\tGT\t0/1\n\
         chr1\t103\t.\tA\tG\t.\tPASS\tGENEINFO=CFTR:2;CSQ=G|HIGH|CFTR\tGT\t0/1\n"
    );
    d.gzip(CLINICAL_VCF, &vcf);
    d.gzip("slivar/S_prioritized.vcf.gz", &vcf);
    d.put(
        CLINVAR,
        format!(
            "{VCF}chr14\t23412800\t.\tA\tT\t.\tPASS\tGENEINFO=MYH7:1;CLNSIG=Pathogenic\tGT:AD:GQ:DP\t0/1:20,20:60:40\n\
             chr7\t117530000\t.\tA\tG\t.\tPASS\tGENEINFO=CFTR:2;CLNSIG=Pathogenic\tGT:AD:GQ:DP\t0/1:20,20:60:40\n"
        ),
    );
    d.put(
        "annotsv/S_sv_class4_5_checked.tsv",
        "ID\tSV_chrom\tSV_start\tSV_end\tSV_type\tACMG_class\tCaller\tGene_name\tExon_edge\tPopulation_AF\tCommon\n\
         1\t14\t23412800\t23412900\tDEL\t4\tmanta\tMYH7;CFTR\tno\t\tno\n\
         2\t13\t20189500\t20189600\tDEL\t4\tmanta\tGJB2\tno\t\tno\n",
    );
    d.put(
        "exomiser/S_exomiser_top.tsv",
        "rank\tgene\tmoi\texomiser_score\tphenotype_score\tvariant\tgenotype\tconsequence\thgvs\tacmg\tdisease\n\
         1\tMYH7\tAD\t0.9\t0.8\tchr14:23412800\t0/1\tmissense\t.\tP\tCardiomyopathy\n\
         2\tCFTR\tAR\t0.7\t0.6\tchr7:117530000\t0/1\tmissense\t.\tP\tCystic fibrosis\n",
    );
    d.put(
        "couple/S_couple_carrier.tsv",
        format!(
            "{COUPLE_HEADER}MYH7\tAD\tACMG\tCardiomyopathy\tone_partner\t.\tS\tvariant\tB\t.\t.\n\
             CFTR\tAR\tACMG\tCystic fibrosis\tone_partner\t.\tS\tvariant\tB\t.\t.\n"
        ),
    );
    put_cpic_verified(
        &d,
        "Gene\tDiplotype\tPhenotype\tStatus\nRYR1\tfixture\tMalignant Hyperthermia Susceptibility\tnon-normal\n",
        None,
    );
    let before = d.collect();
    for (section, field, n) in [
        ("clinical", "variants", "3"),
        ("slivar", "prioritized", "3"),
        ("annotsv", "count", "2"),
        ("couple", "one_partner", "2"),
    ] {
        expect(data(&before, section), field, n);
    }
    d.put(".owngenome-secondary-findings", "false\n");
    let after = d.collect();
    let snapshot = Value::Object(
        [
            ("clinical_variants", "clinical", "variants"),
            ("slivar_prioritized", "slivar", "prioritized"),
            ("carrier_gene", "carrier", "carriers.0.gene"),
            ("annotsv_variants", "annotsv", "count"),
            ("exomiser_gene", "exomiser", "genes.0.gene"),
            ("couple_one_partner", "couple", "one_partner"),
            ("cpic_non_normal", "cpic", "non_normal"),
            ("cpic_gene", "cpic", "genes.0.gene"),
            ("cpic_phenotype", "cpic", "genes.0.phenotype"),
        ]
        .into_iter()
        .map(|(key, section, field)| (key.into(), at(data(&after, section), field).clone()))
        .collect(),
    );
    assert_eq!(
        snapshot,
        loads(include_str!("acmg_opt_out_sections.json")).unwrap()
    );
    let json = dumps(&after, &Dump::default()).unwrap();
    assert!(!json.contains("MYH7"));
    assert!(!json.contains("ACMG SF"));
}

#[test]
fn couple_table_rejects_mixed_partners_across_rows() {
    let d = Sample::new("couple-mixed", "B");
    let table = concat!(
        "gene\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\n",
        "NAGA\tSchindler\tshared\t25%\tA\ta-snv\tB\tb-snv\texp\n",
        "CFTR\tCF\tshared\t25%\tC\tc-snv\tB\tb-snv\texp\n",
    );
    d.put(COUPLE, table);
    expect(section(&d.collect(), "couple"), "state", r#""unreadable""#);
}

#[test]
fn roh_rejects_nonnumeric_length_and_short_rg_rows() {
    let d = Sample::new("roh-bad-len", "S1");
    d.put(
        "roh/S1_roh.txt",
        "RG\tS1\tchr1\t1000001\t7000000\tnot_a_number\t1000\t50.0\n",
    );
    expect(section(&d.collect(), "roh"), "state", r#""unreadable""#);

    d.put("roh/S1_roh.txt", "RG\tS1\tchr1\t1000001\t7000000\n");
    expect(section(&d.collect(), "roh"), "state", r#""unreadable""#);
    assert!(
        og_summary::collect::group_c::roh::summary_rows(d.path("roh/S1_roh.txt").to_str().unwrap())
            .is_err()
    );
}

#[test]
fn consumer_export_surfaces_male_chrx_het_dropped() {
    let d = Sample::new("consumer-xhet", "S1");
    d.put(
        "consumer_export/S1_consumer_export.tsv",
        concat!(
            "key\tvalue\n",
            "sites\t100\n",
            "called\t95\n",
            "no_call\t5\n",
            "from_reference_blocks\t80\n",
            "male_chrx_het_dropped\t3\n",
        ),
    );
    let summary = d.collect();
    expect(section(&summary, "consumer_export"), "state", r#""ok""#);
    expect(
        data(&summary, "consumer_export"),
        "male_chrx_het_dropped",
        "3",
    );
}

/// A table of this step 32 whose status column has lost its name, or has
/// a name that is not `Status`, is no table of an earlier step 32: the
/// summary cannot read it, whatever the status cell says, so a row that
/// `failed` gives no probable call. A header that ends before the status
/// cell is the same. The controls are the three layouts earlier versions
/// of step 32 wrote, which are read as before.
#[test]
fn a_pypgx_table_with_a_damaged_status_name_is_not_read_as_an_earlier_layout() {
    let start = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource";
    let tail = "Defining_variants\tMin_GQ\tWeakest_variant\tDefining_filter\tQuality";
    let cells = "CYP2D6\t*4/*4\tPoor Metabolizer\tNormal\tBAM";
    let proof = "2/2 in the VCF\t50\tchr22:42128945 C>T GQ 50 AD 0,40\tPASS\tok (defining ALT copies, phase and sites verified)";
    let collect = |name: &str, table: String| {
        let d = Sample::new(name, "S");
        put_pgx_evidence(&d, "ok");
        d.put(PYP, table);
        d.collect()
    };
    for (n, status_head) in ["", "Statu", " "].into_iter().enumerate() {
        for status in ["failed", "called"] {
            let summary = collect(
                &format!("pgx-damaged-{n}-{status}"),
                format!("{start}\t{status_head}\t{tail}\n{cells}\t{status}\t{proof}\n"),
            );
            expect(&summary, "cyp2d6.probable", "null");
            expect(section(&summary, "pypgx"), "state", r#""unreadable""#);
        }
    }
    let summary = collect("pgx-damaged-cut", format!("{start}\n{cells}\tfailed\n"));
    expect(&summary, "cyp2d6.probable", "null");
    expect(section(&summary, "pypgx"), "state", r#""unreadable""#);
    // A table with no `Gene` column was never read, and keeps its note.
    let summary = collect(
        "pgx-damaged-no-gene",
        "Name\tSource\tCNV_call\nCYP2D6\tBAM\tNormal\n".to_owned(),
    );
    expect(section(&summary, "pypgx"), "state", r#""unreadable""#);
    expect(section(&summary, "pypgx"), "note", r#""KeyError: 'Gene'""#);
    for (n, table) in [
        "Gene\tDiplotype\tPhenotype\tActivityScore\tSV_detected\tSource\nCYP2C19\t*1/*2\tIntermediate Metabolizer\t1.0\tNo\tVCF\n",
        "Gene\tDiplotype\tPhenotype\tSV_detected\tSource\nCYP2C19\t*1/*2\tIntermediate Metabolizer\tNo\tVCF\n",
        "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\nCYP2C19\t*1/*2\tIntermediate Metabolizer\tN/A\tVCF\n",
    ]
    .into_iter()
    .enumerate()
    {
        let summary = collect(&format!("pgx-earlier-{n}"), table.to_owned());
        expect(data(&summary, "pypgx"), "genes_called", "1");
    }
}

/// The CYP2D6 depth check gives one status. A check that says `unreliable`
/// and `ok`, or `ok` beside any other text, is not `ok`, whichever comes
/// last: no probable call. Step 36 reads the check by the same rule. The
/// control is `ok` alone and `ok` twice.
#[test]
fn depth_statuses_of_the_cyp2d6_check_that_differ_give_no_probable_call_in_either_order() {
    let collect = |name: &str, statuses: &[&str]| {
        let d = Sample::new(name, "S");
        put_pgx_evidence(&d, "ok");
        let mut check = "metric\tvalue\n".to_owned();
        for status in statuses {
            check.push_str(&format!("status\t{status}\n"));
        }
        check.push_str("message\tCYP2D6 depth check\ngene_depth_all\t18.53\ngene_mapq1_share\t0.91\ngene_mapq20_share\t0.84\nbody_depth_all\t30.10\nbody_mapq1_share\t0.99\nbody_mapq20_share\t0.97\n");
        d.put(DEPTH_CHECK, check);
        d.collect()
    };
    for (name, statuses) in [
        ("unreliable-ok", ["unreliable", "ok"]),
        ("ok-unreliable", ["ok", "unreliable"]),
        ("ok-spaced", ["ok", "ok "]),
        ("spaced-ok", ["ok ", "ok"]),
        ("ok-blank", ["ok", ""]),
        ("blank-ok", ["", "ok"]),
    ] {
        let summary = collect(&format!("pgx-depth-{name}"), &statuses);
        expect(&summary, "cyp2d6.probable", "null");
    }
    for (name, statuses) in [("one", &["ok"][..]), ("twice", &["ok", "ok"][..])] {
        let summary = collect(&format!("pgx-depth-{name}"), statuses);
        expect(&summary, "cyp2d6.probable.diplotype", r#""*2/*41""#);
    }
}

const PYPGX_ELEVEN: &str = "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_variants\tMin_GQ\tWeakest_variant\tDefining_filter\tQuality\n";

/// The count of called genes is a count of genes. It takes a row only
/// with a status on its list (`called`, and `ok` and `normal` of earlier
/// tables): a text the list does not hold (`depth check failed`, `not
/// called`, `invalid`, none) is no call, whatever the diplotype. A row
/// with no gene name is no gene, and a gene listed twice is one gene.
#[test]
fn the_count_of_called_genes_takes_named_genes_once_and_only_with_a_listed_status() {
    let row = |gene: &str, pair: &str, status: &str| {
        format!(
            "{gene}\t{pair}\tNormal Metabolizer\tN/A\tVCF\t{status}\tnone\tN/A\tN/A\tnone\tN/A\n"
        )
    };
    let count = |name: &str, rows: &[String], want: &str| {
        let d = Sample::new(&format!("pgx-count-{name}"), "S");
        d.put(PYP, format!("{PYPGX_ELEVEN}{}", rows.concat()));
        let summary = d.collect();
        assert_eq!(
            at(data(&summary, "pypgx"), "genes_called"),
            &loads(want).unwrap(),
            "{name}"
        );
    };
    let not_counted = [
        (
            "depth-check-failed",
            row("CYP2B6", "*1/*6", "depth check failed"),
        ),
        ("not-called", row("CYP3A5", "*1/*3", "not called")),
        ("invalid", row("TPMT", "*1/*3A", "invalid")),
        ("no-status", row("NUDT15", "*1/*3", "")),
        ("no-name", row("", "*1/*2", "called")),
        ("spaces-for-a-name", row("  ", "*1/*2", "called")),
    ];
    for (name, row) in &not_counted {
        count(name, std::slice::from_ref(row), "0");
    }
    let dpyd = row("DPYD", "*1/*1", "called");
    count("twice", &[dpyd.clone(), dpyd.clone()], "1");
    let counted = [
        dpyd.clone(),
        row("SLCO1B1", "*1/*5", "ok"),
        row("UGT1A1", "*1/*28", "normal"),
    ];
    count("listed", &counted, "3");
    let mut all: Vec<String> = not_counted.iter().map(|(_, row)| row.clone()).collect();
    all.extend(counted);
    all.push(dpyd);
    count("together", &all, "3");
}

/// The copy-number call is one cell of a gene's one result, for every
/// gene pypgx calls from the BAM. Two rows of a gene that give another
/// copy number are no result, in either order: the last row must not
/// choose between two copies and a duplication. The control is the row
/// alone, and the row twice.
#[test]
fn bam_gene_rows_of_pypgx_that_differ_give_no_copy_number_in_either_order() {
    let row = |gene: &str, cnv: &str| {
        format!(
            "{gene}\t*1/*1\tNormal Metabolizer\t{cnv}\tBAM\tcalled\tnone\tN/A\tN/A\tnone\tN/A\n"
        )
    };
    let collect = |name: &str, rows: String| {
        let d = Sample::new(name, "S");
        d.put(PYP, format!("{PYPGX_ELEVEN}{rows}"));
        d.collect()
    };
    for gene in ["CYP2B6", "CYP2A6", "GSTM1"] {
        let (normal, dup) = (row(gene, "Normal"), row(gene, "WholeDup1"));
        for (order, rows) in [
            ("normal-dup", format!("{normal}{dup}")),
            ("dup-normal", format!("{dup}{normal}")),
        ] {
            let summary = collect(&format!("pgx-cnv-{gene}-{order}"), rows);
            let pgx = data(&summary, "pypgx");
            expect(
                pgx,
                &format!("cnv_call.{gene}"),
                &format!(
                    r#""not called: pypgx's summary lists {gene} in more than one row, and the rows differ""#
                ),
            );
            expect(pgx, "genes_called", "0");
        }
        for (order, rows) in [
            ("one", normal.clone()),
            ("twice", format!("{normal}{normal}")),
        ] {
            let summary = collect(&format!("pgx-cnv-{gene}-{order}"), rows);
            let pgx = data(&summary, "pypgx");
            expect(pgx, &format!("cnv_call.{gene}"), r#""Normal""#);
            expect(pgx, "genes_called", "1");
        }
    }
}

/// The summary reads step 36's CYP2D6 row with the parser and the rule
/// of step 27 and the export. A row that is cut short says nothing of
/// the gene, and rows that differ in the reason or in the evidence are
/// two results, in either order: neither is a call passed to PharmCAT.
/// The control is the whole row alone, twice, and beside a copy whose
/// reason has a space before it.
#[test]
fn a_cyp2d6_row_of_step36_that_is_cut_short_or_differs_is_not_passed_to_pharmcat() {
    let head = "Gene\tResult\tOutside_call\tReason\tEvidence\n";
    let whole = "CYP2D6\t*1/*2\tyes\tpypgx and Cyrius agree; the depth check passed\tpypgx: *1/*2; Cyrius: *1/*2; depth check: ok\n";
    let other_reason = whole.replace("the depth check passed", "no depth check ran");
    let other_evidence = whole.replace("depth check: ok", "depth check: not run");
    let spaced = whole.replace("\tpypgx and Cyrius agree", "\t pypgx and Cyrius agree");
    let cut = "CYP2D6\t*1/*2\tyes\n";
    let collect = |name: &str, rows: String| {
        let d = Sample::new(name, "S");
        put_cyp_unusable(&d);
        d.put(CONSENSUS, format!("{head}{rows}"));
        d.collect()
    };
    for (name, rows) in [
        ("cut", cut.to_owned()),
        ("cut-whole", format!("{cut}{whole}")),
        ("whole-cut", format!("{whole}{cut}")),
        ("reasons", format!("{whole}{other_reason}")),
        ("reasons-reversed", format!("{other_reason}{whole}")),
        ("evidence", format!("{whole}{other_evidence}")),
        ("evidence-reversed", format!("{other_evidence}{whole}")),
    ] {
        let summary = collect(&format!("pgx-step36-{name}"), rows);
        expect(&summary, "cyp2d6.consensus.passed_to_pharmcat", "false");
        expect(&summary, "cyp2d6.consensus.result", r#""unreadable""#);
    }
    for (name, rows) in [
        ("whole", whole.to_owned()),
        ("twice", format!("{whole}{whole}")),
        ("spaced", format!("{whole}{spaced}")),
        ("spaced-first", format!("{spaced}{whole}")),
    ] {
        let summary = collect(&format!("pgx-step36-{name}"), rows);
        expect(&summary, "cyp2d6.consensus.passed_to_pharmcat", "true");
        expect(&summary, "cyp2d6.consensus.result", r#""*1/*2""#);
        expect(
            &summary,
            "cyp2d6.consensus.reason",
            r#""pypgx and Cyrius agree; the depth check passed""#,
        );
    }
}

/// A reason of step 36 is read without the spaces around it, once, for
/// the comparison of two rows, for what is kept and for what the reason
/// starts with. Two rows that withhold HLA-B because the callers disagree,
/// one with a space before the reason, are one result: the markers read
/// as under the row alone, in either order. With the first reason kept
/// as written, the order chose between uncertain and absent.
#[test]
fn hla_rows_of_step36_whose_reasons_differ_in_spaces_read_the_same_in_either_order() {
    let t1k = "HLA-A\t2\tHLA-A*01:01:01\t10\t60\tHLA-A*02:01:01\t9\t60\n\
               HLA-B\t2\tHLA-B*07:02:01\t10\t60\tHLA-B*08:01:01\t9\t48\n";
    let head = "Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-A\t*01:01/*02:01\tyes\tT1K and OptiType (step 08), which agree at two fields\tT1K, OptiType\n";
    let disagree =
        "HLA-B\tindeterminate\tno\tT1K and OptiType disagree at two fields\tT1K, OptiType\n";
    let led = disagree.replace(
        "\tT1K and OptiType disagree",
        "\t T1K and OptiType disagree",
    );
    let tailed = disagree.replace("two fields\t", "two fields \t");
    let markers = |name: &str, rows: String| {
        let d = Sample::new(name, "S");
        d.put(HLA_GENOTYPES, t1k);
        d.put(CONSENSUS, format!("{head}{rows}"));
        let summary = d.collect();
        let derived = at(data(&summary, "hla"), "derived");
        let of = |allele: &str| {
            let r = row(derived, "alleles", "allele", allele);
            (
                string(r, "state").to_owned(),
                string(r, "reason").to_owned(),
            )
        };
        (of("B*57:01"), of("B*58:01"), of("A*31:01"))
    };
    let alone = markers("hla-spaces-alone", disagree.to_owned());
    assert_eq!(alone.0.0, "uncertain", "{alone:?}");
    assert_eq!(alone.1.0, "uncertain", "{alone:?}");
    assert_eq!(alone.2.0, "absent", "{alone:?}");
    for (name, rows) in [
        ("led-alone", led.clone()),
        ("led-first", format!("{led}{disagree}")),
        ("led-last", format!("{disagree}{led}")),
        ("tailed-first", format!("{tailed}{disagree}")),
        ("tailed-last", format!("{disagree}{tailed}")),
    ] {
        assert_eq!(
            markers(&format!("hla-spaces-{name}"), rows),
            alone,
            "{name}"
        );
    }
}

/// The summary of a sample whose pypgx evidence stands, with these status
/// rows in its CYP2D6 depth check.
fn collected_with_depth_rows(name: &str, check: &str) -> Value {
    let d = Sample::new(name, "S");
    put_pgx_evidence(&d, "ok");
    d.put(DEPTH_CHECK, format!("metric\tvalue\n{check}message\tCYP2D6 depth check\ngene_depth_all\t18.53\ngene_mapq1_share\t0.91\ngene_mapq20_share\t0.84\nbody_depth_all\t30.10\nbody_mapq1_share\t0.99\nbody_mapq20_share\t0.97\n"));
    d.collect()
}

/// A status row of the CYP2D6 depth check that gives no status (the line
/// ends at the key, or the value is empty) is a damaged row. The summary
/// reads the file with the reader of step 36, so the row is not dropped
/// and `ok` is not the status: no probable call, in either order. The
/// control is the `ok` row alone.
#[test]
fn a_depth_status_row_with_no_value_gives_no_probable_call() {
    let summary = collected_with_depth_rows("pgx-depth-cut-control", "status\tok\n");
    expect(&summary, "cyp2d6.probable.diplotype", r#""*2/*41""#);
    for (name, check) in [
        ("bare-ok", "status\nstatus\tok\n"),
        ("ok-bare", "status\tok\nstatus\n"),
        ("blank-ok", "status\t\nstatus\tok\n"),
        ("ok-blank", "status\tok\nstatus\t\n"),
        ("bare", "status\n"),
    ] {
        let summary = collected_with_depth_rows(&format!("pgx-depth-cut-{name}"), check);
        expect(&summary, "cyp2d6.probable", "null");
        expect(
            data(&summary, "pypgx"),
            "depth_check.status",
            r#""unreliable (a status row of the depth check has no value)""#,
        );
    }
}

/// The status key of the CYP2D6 depth check counts with spaces around it
/// and in any case, so `unreliable` under `status ` is a status of the
/// file: no probable call beside an `ok` row, in either order, or alone.
/// The controls are a padded key with `ok`.
#[test]
fn a_depth_status_under_a_padded_key_gives_no_probable_call() {
    const DIFFERS: &str = r#""unreliable (the depth check gives more than one status)""#;
    for (name, check, status) in [
        ("padded-first", "status \tunreliable\nstatus\tok\n", DIFFERS),
        ("padded-last", "status\tok\nstatus \tunreliable\n", DIFFERS),
        ("upper-first", "STATUS\tunreliable\nstatus\tok\n", DIFFERS),
        ("padded-alone", "status \tunreliable\n", r#""unreliable""#),
    ] {
        let summary = collected_with_depth_rows(&format!("pgx-depth-key-{name}"), check);
        expect(&summary, "cyp2d6.probable", "null");
        expect(data(&summary, "pypgx"), "depth_check.status", status);
    }
    for (name, check) in [
        ("padded", "status \tok\n"),
        ("padded-twice", " Status\tok\nstatus\tok\n"),
    ] {
        let summary = collected_with_depth_rows(&format!("pgx-depth-key-ok-{name}"), check);
        expect(&summary, "cyp2d6.probable.diplotype", r#""*2/*41""#);
        expect(data(&summary, "pypgx"), "depth_check.status", r#""ok""#);
    }
}

/// One row of a pypgx table under [`PYPGX_ELEVEN`].
fn pypgx_row_of(gene: &str, source: &str, cnv: &str) -> String {
    format!(
        "{gene}\t*1/*1\tNormal Metabolizer\t{cnv}\t{source}\tcalled\tnone\tN/A\tN/A\tnone\tN/A\n"
    )
}

/// The pypgx data the summary collects from these rows.
fn pypgx_data_of(name: &str, rows: &[String]) -> Value {
    let d = Sample::new(name, "S");
    d.put(PYP, format!("{PYPGX_ELEVEN}{}", rows.concat()));
    data(&d.collect(), "pypgx").clone()
}

/// The total of genes is a count of genes, as the count of called genes
/// is: a gene listed twice is one gene, under its name in any case, and
/// a row with no gene name is no gene. The controls are one row, and two
/// genes.
#[test]
fn a_gene_listed_twice_is_one_gene_of_the_total() {
    let counts = |name: &str, rows: &[String], called: &str, total: &str| {
        let pgx = pypgx_data_of(&format!("pgx-total-{name}"), rows);
        assert_eq!(at(&pgx, "genes_called"), &loads(called).unwrap(), "{name}");
        assert_eq!(at(&pgx, "genes_total"), &loads(total).unwrap(), "{name}");
    };
    let dpyd = pypgx_row_of("DPYD", "VCF", "N/A");
    let tpmt = pypgx_row_of("TPMT", "VCF", "N/A");
    counts("one", std::slice::from_ref(&dpyd), "1", "1");
    counts("two-genes", &[dpyd.clone(), tpmt.clone()], "2", "2");
    counts("twice", &[dpyd.clone(), dpyd.clone()], "1", "1");
    counts(
        "lower-last",
        &[dpyd.clone(), pypgx_row_of("dpyd", "VCF", "N/A")],
        "1",
        "1",
    );
    counts(
        "lower-first",
        &[pypgx_row_of(" dpyd ", "VCF", "N/A"), dpyd.clone()],
        "1",
        "1",
    );
    counts(
        "no-name",
        &[pypgx_row_of("", "VCF", "N/A"), dpyd.clone()],
        "1",
        "1",
    );
    counts("three-rows", &[dpyd.clone(), tpmt, dpyd.clone()], "2", "2");
}

/// Two rows that are the same but for the case of the gene's name, or
/// the spaces around it, are one row of the gene: the name is why they
/// are rows of one gene, so it cannot make them differ. The copy number
/// of a BAM gene is filed under the gene's one name, also for one row in
/// lower case. The control is rows of the two spellings whose copy
/// numbers differ.
#[test]
fn rows_of_a_bam_gene_in_another_case_keep_one_copy_number_under_one_name() {
    let row = |gene: &str, cnv: &str| pypgx_row_of(gene, "BAM", cnv);
    for (name, rows) in [
        ("upper", vec![row("CYP2B6", "Normal")]),
        ("lower", vec![row("cyp2b6", "Normal")]),
        ("padded", vec![row(" Cyp2b6 ", "Normal")]),
        (
            "lower-first",
            vec![row(" cyp2b6 ", "Normal"), row("CYP2B6", "Normal")],
        ),
        (
            "lower-last",
            vec![row("CYP2B6", "Normal"), row("Cyp2b6", "Normal")],
        ),
    ] {
        let pgx = pypgx_data_of(&format!("pgx-cnv-case-{name}"), &rows);
        assert_eq!(
            at(&pgx, "cnv_call"),
            &loads(r#"{"CYP2B6":"Normal"}"#).unwrap(),
            "{name}"
        );
    }
    for (name, rows) in [
        (
            "differ",
            vec![row("cyp2b6", "Normal"), row("CYP2B6", "WholeDel1")],
        ),
        (
            "differ-reversed",
            vec![row("CYP2B6", "WholeDel1"), row("cyp2b6", "Normal")],
        ),
    ] {
        let pgx = pypgx_data_of(&format!("pgx-cnv-case-{name}"), &rows);
        let cnv = at(&pgx, "cnv_call");
        assert_ne!(cnv, &loads(r#"{"CYP2B6":"Normal"}"#).unwrap(), "{name}");
        assert_ne!(cnv, &loads(r#"{"CYP2B6":"WholeDel1"}"#).unwrap(), "{name}");
    }
}

/// A row of step 36 under a header that names a column twice is a
/// damaged row of every gene it names, under every column the header
/// calls `Gene`: the markers of both genes read uncertain, whichever of
/// the two columns holds which gene, and an empty first cell does not
/// drop the row.
#[test]
fn a_row_of_step36_under_two_gene_columns_leaves_every_gene_it_names_uncertain() {
    let t1k = "HLA-A\t2\tHLA-A*01:01:01\t10\t60\tHLA-A*02:01:01\t9\t60\n\
               HLA-B\t2\tHLA-B*07:02:01\t10\t60\tHLA-B*08:01:01\t9\t48\n";
    let head = "Gene\tGene\tResult\tOutside_call\tReason\tEvidence\n";
    let tail = "indeterminate\tno\tOptiType reported only one allele\tT1K, OptiType\n";
    let markers = |name: &str, rows: String| {
        let d = Sample::new(name, "S");
        d.put(HLA_GENOTYPES, t1k);
        d.put(CONSENSUS, format!("{head}{rows}"));
        let summary = d.collect();
        let derived = at(data(&summary, "hla"), "derived");
        let of = |allele: &str| {
            let r = row(derived, "alleles", "allele", allele);
            (
                string(r, "state").to_owned(),
                string(r, "reason").to_owned(),
            )
        };
        (of("B*57:01"), of("A*31:01"))
    };
    let damaged = (
        "uncertain".to_owned(),
        "step 36's table holds a damaged row of this gene; T1K's call alone does not rule this allele out".to_owned(),
    );
    for (name, genes) in [("a-b", "HLA-A\tHLA-B"), ("b-a", "HLA-B\tHLA-A")] {
        let (b57, a31) = markers(&format!("hla-two-genes-{name}"), format!("{genes}\t{tail}"));
        assert_eq!(b57, damaged, "{name}");
        assert_eq!(a31, damaged, "{name}");
    }
    for (name, genes) in [("empty-first", "\tHLA-B"), ("empty-last", "HLA-B\t")] {
        let (b57, _) = markers(&format!("hla-two-genes-{name}"), format!("{genes}\t{tail}"));
        assert_eq!(b57, damaged, "{name}");
    }
}

/// The summary of a sample with no usable CYP2D6 call of its own and
/// this table of step 36.
fn collected_with_step36(name: &str, table: &str) -> Value {
    let d = Sample::new(name, "S");
    put_cyp_unusable(&d);
    d.put(CONSENSUS, table);
    d.collect()
}

/// The reason and the evidence of a CYP2D6 row of step 36 that passes a
/// call on.
const STEP36_AGREED: &str =
    "pypgx and Cyrius agree; the depth check passed\tpypgx: *1/*2; Cyrius: *1/*2; depth check: ok";

/// A row of step 36 that passes a call on with no result is not a call
/// passed to PharmCAT: in a table with no `Result` column, and under a
/// `Result` column with an empty cell. The control is the whole row.
#[test]
fn a_cyp2d6_row_of_step36_that_passes_a_call_on_with_no_result_is_not_passed() {
    let whole = format!(
        "Gene\tResult\tOutside_call\tReason\tEvidence\nCYP2D6\t*1/*2\tyes\t{STEP36_AGREED}\n"
    );
    let summary = collected_with_step36("pgx-step36-result-whole", &whole);
    expect(&summary, "cyp2d6.consensus.passed_to_pharmcat", "true");
    expect(&summary, "cyp2d6.consensus.result", r#""*1/*2""#);
    for (name, table) in [
        (
            "no-result-column",
            format!("Gene\tOutside_call\tReason\tEvidence\nCYP2D6\tyes\t{STEP36_AGREED}\n"),
        ),
        (
            "empty-result",
            format!(
                "Gene\tResult\tOutside_call\tReason\tEvidence\nCYP2D6\t \tyes\t{STEP36_AGREED}\n"
            ),
        ),
    ] {
        let summary = collected_with_step36(&format!("pgx-step36-result-{name}"), &table);
        expect(&summary, "cyp2d6.consensus.passed_to_pharmcat", "false");
        expect(&summary, "cyp2d6.consensus.result", r#""unreadable""#);
    }
}

/// A CYP2D6 row of step 36 under a header that names `Gene` twice is a
/// damaged row of CYP2D6, whichever of the two columns holds the gene:
/// the table is unreadable for it, and nothing is passed to PharmCAT.
#[test]
fn a_cyp2d6_row_of_step36_under_two_gene_columns_is_unreadable_in_either_column() {
    let head = "Gene\tGene\tResult\tOutside_call\tReason\tEvidence\n";
    for (name, genes) in [("second", "HLA-A\tCYP2D6"), ("first", "CYP2D6\tHLA-A")] {
        let table = format!("{head}{genes}\t*1/*2\tyes\t{STEP36_AGREED}\n");
        let summary = collected_with_step36(&format!("pgx-step36-two-genes-{name}"), &table);
        let consensus = at(&summary, "cyp2d6.consensus");
        assert!(
            matches!(consensus, Value::Object(_)),
            "{name}: the row was not read as a row of CYP2D6: {consensus:?}"
        );
        assert_eq!(
            at(consensus, "passed_to_pharmcat"),
            &loads("false").unwrap(),
            "{name}: {consensus:?}"
        );
        assert_eq!(
            at(consensus, "result"),
            &loads(r#""unreadable""#).unwrap(),
            "{name}"
        );
    }
}

/// A CYP2D6 row of step 36 says `yes` only beside a call: two resolved
/// haplotypes of star alleles. A row that says `yes` beside a no-call
/// text, beside a pair with a no-call in the place of an allele, or
/// beside a text of three parts, passed no call on: the table is
/// unreadable for the gene and nothing is passed to PharmCAT. The
/// controls are a pair and a tandem.
#[test]
fn a_cyp2d6_row_of_step36_that_passes_a_no_call_on_is_not_passed() {
    let table = |result: &str| {
        format!(
            "Gene\tResult\tOutside_call\tReason\tEvidence\nCYP2D6\t{result}\tyes\t{STEP36_AGREED}\n"
        )
    };
    for (n, result) in ["*1/*2", "*1/*36x2+*10", "*68+*4/*5"].iter().enumerate() {
        let summary = collected_with_step36(&format!("pgx-step36-call-{n}"), &table(result));
        expect(&summary, "cyp2d6.consensus.passed_to_pharmcat", "true");
        assert_eq!(
            string(&summary, "cyp2d6.consensus.result"),
            *result,
            "{result}"
        );
    }
    // Every case runs, so a failure names all the results that passed.
    let mut passed = Vec::new();
    for (n, result) in [
        "indeterminate",
        "Indeterminate",
        ".",
        "N/A",
        "na",
        "?",
        "none",
        "no_call",
        "no call",
        "uncalled",
        "unknown",
        "missing",
        "*4/Indeterminate",
        "*4/N/A",
        "*4/?",
        "*4/missing",
        "*4/*36+?",
        "*4/*4/*4",
        "*4",
        "4/4",
        "*4/*?",
        "*4/*Unknown",
        "*4/*4+*.",
        "*4/*4|*5",
        "*4/* 4",
    ]
    .iter()
    .enumerate()
    {
        let summary = collected_with_step36(&format!("pgx-step36-nocall-{n}"), &table(result));
        let consensus = at(&summary, "cyp2d6.consensus");
        if at(consensus, "passed_to_pharmcat") != &loads("false").unwrap()
            || string(consensus, "result") != "unreadable"
        {
            passed.push(*result);
        }
    }
    assert!(passed.is_empty(), "passed to PharmCAT: {passed:?}");
}

/// An HLA row of step 36 says `yes` only beside two allele names. A row
/// that says `yes` beside a no-call text, or beside a pair with a no-call
/// in the place of an allele, is a damaged row of the gene: T1K's call
/// alone does not rule a drug allele out. The control is a pair of names.
#[test]
fn an_hla_row_of_step36_that_passes_a_no_call_on_rules_no_allele_out() {
    let t1k = "HLA-A\t2\tHLA-A*01:01:01\t10\t60\tHLA-A*02:01:01\t9\t60\n\
               HLA-B\t2\tHLA-B*07:02:01\t10\t60\tHLA-B*08:01:01\t9\t48\n";
    let b57 = |name: &str, result: &str| {
        let d = Sample::new(name, "S");
        d.put(HLA_GENOTYPES, t1k);
        d.put(
            CONSENSUS,
            format!(
                "Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-B\t{result}\tyes\tT1K (step 08)\tT1K\n"
            ),
        );
        let summary = d.collect();
        let r = row(
            at(data(&summary, "hla"), "derived"),
            "alleles",
            "allele",
            "B*57:01",
        );
        (
            string(r, "state").to_owned(),
            string(r, "reason").to_owned(),
        )
    };
    let (state, _) = b57("hla-step36-call", "*07:02/*08:01");
    assert_eq!(state, "absent");
    let mut ruled_out = Vec::new();
    for (n, result) in [
        "indeterminate",
        ".",
        "N/A",
        "na",
        "?",
        "none",
        "no_call",
        "uncalled",
        "unknown",
        "missing",
        "*07:02/Indeterminate",
        "*07:02/N/A",
        "*07:02/?",
        "*07:02/*08:01/*15:02",
        "*07:02",
        "07:02/08:01",
        "*07:02/*x",
        "*?/*08:01",
        "*07:02/*Unknown",
        "*07/*08:01",
        "*7:2/*08:01",
    ]
    .iter()
    .enumerate()
    {
        let got = b57(&format!("hla-step36-nocall-{n}"), result);
        if got
            != (
                "uncertain".to_owned(),
                "step 36's table holds a damaged row of this gene; T1K's call alone does not rule this allele out".to_owned(),
            )
        {
            ruled_out.push(format!("{result}: {got:?}"));
        }
    }
    assert!(ruled_out.is_empty(), "{ruled_out:#?}");
}

/// The pypgx data the summary collects from a called GSTM1 deletion and,
/// when given, this gene depth check beside it.
fn gstm1_with_gene_check(name: &str, status: &str, check: Option<&str>) -> Value {
    let d = Sample::new(name, "S");
    let cnv = if status == "called" {
        "WholeDel2"
    } else {
        "N/A (depth check)"
    };
    d.put(
        PYP,
        format!(
            "{PYPGX_ELEVEN}GSTM1\t*0/*0\tIndeterminate\t{cnv}\tBAM\t{status}\tnone\tN/A\tN/A\tnone\tN/A\n"
        ),
    );
    if let Some(check) = check {
        d.put("pypgx/S_pypgx_depth_check.tsv", check);
    }
    data(&d.collect(), "pypgx").clone()
}

/// A summary that is collected again beside a gene depth check that does
/// not say `ok` for a gene the summary calls keeps no call of it: the
/// gene is not counted as called and its copy number is not given. The
/// check and the row are not of one run, so nothing attests the row. The
/// controls are the row with no check beside it (a run from before the
/// check), beside an `ok`, and a row the summary already holds back.
#[test]
fn a_called_gene_beside_a_depth_check_that_does_not_confirm_it_keeps_no_call() {
    let head =
        "gene\tstatus\tmessage\tdepth_all\tdepth_mapq1\tcontrol_depth_all\tcontrol_depth_mapq1\n";
    let depths = "\t0.10\t0.10\t30.00\t29.90\n";
    let ok = format!("GSTM1\tok\tGSTM1 depth is fit for a copy-number call{depths}");
    let shallow = format!("GSTM1\tunreliable\tGSTM1 copy number unreliable (depth){depths}");
    let json = |text: &str| loads(text).unwrap();
    let kept = json(r#"{"GSTM1":"WholeDel2"}"#);
    for (name, check) in [
        ("none", None),
        ("ok", Some(format!("{head}{ok}"))),
        ("ok-twice", Some(format!("{head}{ok}{ok}"))),
    ] {
        let pgx = gstm1_with_gene_check(
            &format!("pgx-gene-check-kept-{name}"),
            "called",
            check.as_deref(),
        );
        assert_eq!(at(&pgx, "genes_called"), &json("1"), "{name}");
        assert_eq!(at(&pgx, "genes_total"), &json("1"), "{name}");
        assert_eq!(at(&pgx, "cnv_call"), &kept, "{name}");
    }
    let mut kept_call = Vec::new();
    for (name, check) in [
        ("unreliable", format!("{head}{shallow}")),
        ("unreliable-ok", format!("{head}{shallow}{ok}")),
        ("ok-unreliable", format!("{head}{ok}{shallow}")),
        ("no-header-unreliable-ok", format!("{shallow}{ok}")),
        ("no-header-ok-unreliable", format!("{ok}{shallow}")),
        ("cut-short", format!("{head}GSTM1\tok\n")),
        (
            "quoted-unreliable-ok",
            format!("{head}{}{ok}", shallow.replacen("GSTM1", "\"GSTM1\"", 1)),
        ),
        (
            "status-twice",
            format!(
                "{}GSTM1\tok\tunreliable\tshallow{depths}",
                head.replacen("status\t", "status\tSTATUS\t", 1)
            ),
        ),
        ("no-row", head.to_owned()),
        (
            "another-gene",
            format!("{head}{}", ok.replace("GSTM1", "CYP2B6")),
        ),
    ] {
        let pgx = gstm1_with_gene_check(&format!("pgx-gene-check-{name}"), "called", Some(&check));
        if at(&pgx, "genes_called") != &json("0")
            || at(&pgx, "cnv_call")
                != &json(r#"{"GSTM1":"not called: its depth check does not confirm the call"}"#)
        {
            kept_call.push(format!(
                "{name}: called {:?}, {:?}",
                at(&pgx, "genes_called"),
                at(&pgx, "cnv_call")
            ));
        }
        assert_eq!(at(&pgx, "genes_total"), &json("1"), "{name}");
    }
    assert!(kept_call.is_empty(), "{kept_call:#?}");
    // A row step 32 held back stays as it was, beside the check that
    // held it back.
    let pgx = gstm1_with_gene_check(
        "pgx-gene-check-held",
        "no call (depth check)",
        Some(&format!("{head}{shallow}")),
    );
    assert_eq!(
        at(&pgx, "cnv_call"),
        &json(r#"{"GSTM1":"not called: its depth check failed"}"#)
    );
}

/// A row of step 32 that says `failed` or `no call (depth check)` gives no
/// copy number, whatever its `CNV_call` cell holds: the status is read
/// before the cell. Read the other way round, a GSTM1 row that step 32
/// held back kept `WholeDel2` as the gene's copy number while the gene
/// was counted as not called. The control is the row with the status
/// `called`, which keeps its cell.
#[test]
fn a_failed_or_withheld_row_gives_no_copy_number_whatever_its_cnv_cell_holds() {
    let json = |text: &str| loads(text).unwrap();
    let collected = |name: &str, gene: &str, status: &str| {
        let d = Sample::new(name, "S");
        d.put(
            PYP,
            format!(
                "{PYPGX_ELEVEN}{gene}\t*0/*0\tIndeterminate\tWholeDel2\tBAM\t{status}\tnone\tN/A\tN/A\tnone\tN/A\n"
            ),
        );
        data(&d.collect(), "pypgx").clone()
    };
    let pgx = collected("pgx-status-first-called", "GSTM1", "called");
    assert_eq!(at(&pgx, "genes_called"), &json("1"));
    assert_eq!(at(&pgx, "cnv_call"), &json(r#"{"GSTM1":"WholeDel2"}"#));
    let mut kept = Vec::new();
    for (name, gene, status, want) in [
        ("failed", "GSTM1", "failed", "not called: pypgx failed"),
        ("failed-case", "GSTM1", "Failed", "not called: pypgx failed"),
        (
            "depth",
            "GSTM1",
            "no call (depth check)",
            "not called: its depth check failed",
        ),
        (
            "depth-case",
            "GSTM1",
            "No call (Depth check)",
            "not called: its depth check failed",
        ),
        (
            "depth-cyp2d6",
            "CYP2D6",
            "no call (depth check)",
            "not called: the CYP2D6 depth check failed",
        ),
    ] {
        let pgx = collected(&format!("pgx-status-first-{name}"), gene, status);
        let cnv = at(&pgx, "cnv_call");
        if at(&pgx, "genes_called") != &json("0")
            || cnv != &json(&format!(r#"{{"{gene}":"{want}"}}"#))
        {
            kept.push(format!("{name}: {cnv:?}"));
        }
    }
    assert!(kept.is_empty(), "{kept:#?}");
}

/// pypgx and Cyrius agree only on a call: a diplotype of star alleles, by
/// the rule step 36 passes a result on with. Two callers that give the
/// same other text (`*4/*?`, `4/4`) agree on nothing, so the summary shows
/// no agreement. The control is a pair of star alleles.
#[test]
fn two_callers_with_the_same_text_that_is_no_star_diplotype_do_not_agree() {
    let agree = |name: &str, diplotype: &str| {
        let d = Sample::new(name, "S");
        d.put(
            PYP,
            format!(
                "Gene\tDiplotype\tPhenotype\tCNV_call\tSource\nCYP2D6\t{diplotype}\tPoor Metabolizer\tNormal\tbam\n"
            ),
        );
        put_cyrius(&d, diplotype, "PASS");
        at(&d.collect(), "cyp2d6.agree").clone()
    };
    assert_eq!(agree("pgx-agree-star", "*4/*4"), loads("true").unwrap());
    let mut agreed = Vec::new();
    for (n, diplotype) in ["*4/*?", "*4/*Unknown", "4/4", "*4/*4|*5", "*4/*4+*."]
        .iter()
        .enumerate()
    {
        if agree(&format!("pgx-agree-text-{n}"), diplotype) != loads("null").unwrap() {
            agreed.push(*diplotype);
        }
    }
    assert!(agreed.is_empty(), "the callers agree on: {agreed:?}");
}

/// Step 36 withholds an HLA gene when a caller's allele is no allele name
/// (`HLA-B*?`, `HLA-B*57:xx`). T1K's pair then holds a text that stands
/// for a copy nobody typed, so the pair shows no marker of the gene to be
/// absent: each reads uncertain. The same holds for a reason this reader
/// does not know and for no reason at all, and for such a text in T1K's
/// table when step 36 left no table. An allele T1K did type stays present,
/// and a name of one field is read by the rule for fewer fields, as
/// before. The controls are a whole pair with no table, and with the
/// reasons that T1K's own table already shows.
#[test]
fn an_hla_gene_withheld_for_an_allele_that_is_no_name_rules_no_marker_out() {
    const NO_NAME: &str = og_steps::pgx_rules::NO_HLA_ALLELE_NAME;
    let marker = |name: &str, t1k: &str, reason: Option<(&str, &str)>, allele: &str| {
        let d = Sample::new(name, "S");
        d.put(HLA_GENOTYPES, t1k);
        if let Some((gene, reason)) = reason {
            d.put(
                CONSENSUS,
                format!(
                    "Gene\tResult\tOutside_call\tReason\tEvidence\n{gene}\tindeterminate\tno\t{reason}\tT1K\n"
                ),
            );
        }
        let summary = d.collect();
        let r = row(
            at(data(&summary, "hla"), "derived"),
            "alleles",
            "allele",
            allele,
        );
        string(r, "state").to_owned()
    };
    let table = |a: [&str; 2], b: [&str; 2]| {
        format!(
            "HLA-A\t2\t{}\t10\t60\t{}\t9\t60\nHLA-B\t2\t{}\t10\t60\t{}\t9\t48\n",
            a[0], a[1], b[0], b[1]
        )
    };
    let a = ["HLA-A*01:01:01", "HLA-A*02:01:01"];
    let b = ["HLA-B*07:02:01", "HLA-B*08:01:01"];
    let whole = table(a, b);
    let mut wrong = Vec::new();
    let mut n = 0;
    let mut check =
        |what: &str, t1k: &str, reason: Option<(&str, &str)>, allele: &str, want: &str| {
            n += 1;
            let got = marker(&format!("hla-no-name-{n}"), t1k, reason, allele);
            if got != want {
                wrong.push(format!("{what}: {allele} is {got}, not {want}"));
            }
        };
    // The controls.
    check("a whole pair, no table", &whole, None, "B*57:01", "absent");
    for reason in [
        "OptiType, the second caller, made no call",
        "OptiType reported only one allele",
    ] {
        check(reason, &whole, Some(("HLA-B", reason)), "B*57:01", "absent");
    }
    // A text that is no allele name, with step 36's row and without it.
    for (what, pair) in [
        ("B*?", ["HLA-B*?", "HLA-B*08:01"]),
        ("B*57:xx", ["HLA-B*57:xx", "HLA-B*08:01"]),
        ("B*Unknown", ["HLA-B*07:02:01", "HLA-B*Unknown"]),
    ] {
        let t1k = table(a, pair);
        check(what, &t1k, Some(("HLA-B", NO_NAME)), "B*57:01", "uncertain");
        check(what, &t1k, Some(("HLA-B", NO_NAME)), "B*15:02", "uncertain");
        check(
            &format!("{what}, no table"),
            &t1k,
            None,
            "B*57:01",
            "uncertain",
        );
        // The text is at HLA-B: HLA-A keeps T1K's answer.
        check(what, &t1k, Some(("HLA-B", NO_NAME)), "A*31:01", "absent");
    }
    let t1k = table(["HLA-A*?", "HLA-A*08:01"], b);
    check(
        "A*?",
        &t1k,
        Some(("HLA-A", NO_NAME)),
        "A*31:01",
        "uncertain",
    );
    check("A*?, no table", &t1k, None, "A*31:01", "uncertain");
    // A reason this reader does not know, and none, beside a whole pair.
    for reason in [NO_NAME, "a reason no step 36 wrote", "withheld", ""] {
        check(
            reason,
            &whole,
            Some(("HLA-B", reason)),
            "B*57:01",
            "uncertain",
        );
    }
    // An allele T1K typed stays present beside a text that is none.
    let t1k = table(a, ["HLA-B*57:01:01", "HLA-B*?"]);
    check(
        "typed",
        &t1k,
        Some(("HLA-B", NO_NAME)),
        "B*57:01",
        "present",
    );
    check("typed, no table", &t1k, None, "B*57:01", "present");
    // A name of one field may be the marker or another subtype.
    let t1k = table(a, ["HLA-B*57", "HLA-B*08:01:01"]);
    check("one field", &t1k, None, "B*57:01", "uncertain");
    check("one field", &t1k, None, "B*15:02", "absent");
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The count of called genes takes a CYP2D6 row only with a diplotype of
/// star alleles, by the rule step 36 passes a result on with. A row with
/// another text beside the status `called` is not a called gene. The
/// control is a pair of star alleles, and another gene is counted by its
/// own rule.
#[test]
fn a_cyp2d6_row_of_pypgx_that_is_no_star_diplotype_is_not_counted_as_called() {
    let counted = |name: &str, gene: &str, diplotype: &str| {
        let d = Sample::new(name, "S");
        d.put(
            PYP,
            format!(
                "{PYPGX_ELEVEN}{gene}\t{diplotype}\tPoor Metabolizer\tNormal\tBAM\tcalled\tnone\tN/A\tN/A\tnone\tN/A\n"
            ),
        );
        at(data(&d.collect(), "pypgx"), "genes_called").clone()
    };
    let (zero, one) = (loads("0").unwrap(), loads("1").unwrap());
    assert_eq!(counted("pgx-count-star", "CYP2D6", "*4/*4"), one);
    assert_eq!(counted("pgx-count-tandem", "CYP2D6", "*36+*10/*4x2"), one);
    assert_eq!(
        counted("pgx-count-other", "CYP2C9", "Reference/rs1057910"),
        one
    );
    let mut called = Vec::new();
    for (n, diplotype) in ["*4/*?", "*4/*Unknown", "*4/*4|*5", "4/4", "*4/*4x0"]
        .iter()
        .enumerate()
    {
        if counted(&format!("pgx-count-text-{n}"), "CYP2D6", diplotype) != zero {
            called.push(*diplotype);
        }
    }
    assert!(called.is_empty(), "counted as called: {called:?}");
}

/// The summary reads T1K's alleles by the one rule step 36 reads them
/// with, with step 36's table and without it. An allele of the marker's
/// group with an expression suffix other than `L` is not a copy that
/// rules the marker out, at two fields as at three (`HLA-B*57:01N`, and
/// `S`, `C`, `A`, `Q`). A text that is no allele name of the gene (a field
/// of one digit, a third field that is no number, an empty field, an
/// allele of another gene) says nothing of its copy: the marker reads
/// uncertain, never absent, and never present by the text alone. The
/// controls are a whole pair, and the low-expression suffix `L`, which
/// stays an expressed allele.
#[test]
fn an_hla_allele_is_read_whole_and_past_its_suffix_before_a_marker_is_ruled_out() {
    let marker = |name: &str, pair: [&str; 2], reason: Option<&str>| {
        let d = Sample::new(name, "S");
        d.put(
            HLA_GENOTYPES,
            format!(
                "HLA-A\t2\tHLA-A*01:01:01\t10\t60\tHLA-A*02:01:01\t9\t60\nHLA-B\t2\t{}\t10\t60\t{}\t9\t48\n",
                pair[0], pair[1]
            ),
        );
        if let Some(reason) = reason {
            d.put(
                CONSENSUS,
                format!(
                    "Gene\tResult\tOutside_call\tReason\tEvidence\nHLA-B\tindeterminate\tno\t{reason}\tT1K\n"
                ),
            );
        }
        let summary = d.collect();
        let r = row(
            at(data(&summary, "hla"), "derived"),
            "alleles",
            "allele",
            "B*57:01",
        );
        string(r, "state").to_owned()
    };
    let other = "HLA-B*08:01:01";
    assert_eq!(
        marker("hla-whole-control", ["HLA-B*07:02:01", other], None),
        "absent"
    );
    assert_eq!(
        marker("hla-whole-present", ["HLA-B*57:01:01", other], None),
        "present"
    );
    let mut wrong = Vec::new();
    let mut n = 0;
    let mut check = |what: &str, pair: [&str; 2], reason: Option<&str>, want: &str| {
        n += 1;
        let got = marker(&format!("hla-whole-{n}"), pair, reason);
        if got != want {
            wrong.push(format!("{what}: B*57:01 is {got}, not {want}"));
        }
    };
    for suffix in ["N", "S", "C", "A", "Q"] {
        let two = format!("HLA-B*57:01{suffix}");
        let three = format!("HLA-B*57:01:01{suffix}");
        let why = format!(
            "ambiguous: B*57:01 possible (T1K calls *57:01{suffix}, with an expression suffix)"
        );
        check(&two, [&two, other], Some(&why), "uncertain");
        check(
            &format!("{two}, no table"),
            [&two, other],
            None,
            "uncertain",
        );
        check(&format!("{two}, last"), [other, &two], None, "uncertain");
        check(&three, [&three, other], Some(&why), "uncertain");
    }
    check(
        "L, three fields",
        ["HLA-B*57:01:01L", other],
        None,
        "present",
    );
    check("L, two fields", ["HLA-B*57:01L", other], None, "present");
    for text in [
        "HLA-B*57:1",
        "HLA-B*57:01:xx",
        "HLA-B*57:01:",
        "HLA-B*57:01N:01",
        "HLA-C*07:01:01",
        "HLA-B*07:02:01,HLA-B*?",
        "HLA-B*?,HLA-B*07:02:01",
    ] {
        check(
            &format!("{text}, no table"),
            [text, other],
            None,
            "uncertain",
        );
        check(&format!("{text}, last"), [other, text], None, "uncertain");
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The construct sites are counted over the hits of the same list, also when
/// secondary findings are off: the reports name each hit they count.
#[test]
fn the_construct_site_count_is_of_the_listed_hits() {
    let sample = Sample::new("construct-closed", "S");
    put_closed_construct(&sample);
    let counts = || {
        let summary = sample.collect();
        let data = at(&summary, "sections.clinvar.data");
        let Value::Array(hits) = at(data, "hits") else {
            panic!("hits is a list")
        };
        let named = hits
            .iter()
            .filter(|hit| matches!(at(hit, "cdna.construct"), Value::Str(_)))
            .count() as i128;
        (at(data, "construct_sites").clone(), named, hits.len())
    };
    assert_eq!(counts(), (Value::Int(1), 1, 2));
    sample.put(og_summary::secondary_findings::PREFERENCE, "false\n");
    assert_eq!(counts(), (Value::Int(0), 0, 1));
}

/// Step 39's table with a one-partner FXN row whose other partner was not
/// fully assessed, and a plain one-partner GJB2 row: the summary lists the
/// first under `one_partner_not_assessed`, and `one_partner` keeps its
/// meaning of every one-partner row (2), as a saved summary of any version
/// has it; the reports take the listed row from it (og-render's
/// `a_saved_couple_summary_of_any_version_counts_one_partner_only_once`).
#[test]
fn a_one_partner_row_whose_partner_was_not_fully_assessed_is_not_counted_as_one_partner_only() {
    let d = Sample::new("couple-partial", "B");
    let gap =
        "FXN was not fully assessed for B: no FXN record in the ExpansionHunter VCF (step 09).";
    d.put(
        COUPLE,
        format!(
            "gene\tinheritance\tlists\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\tgenotype_model\n\
             FXN\tAR\tACMG\tFriedreich ataxia\tone_partner\tone partner with a finding; the other partner not fully assessed\tA\ta-expansion\tB\t.\tA has a finding for Friedreich ataxia. {gap}\t.\n\
             GJB2\tAR\tACMG\tGJB2 disease\tone_partner\tone partner with a finding\tA\ta-only\tB\t.\tA has a finding for GJB2 disease.\t.\n"
        ),
    );
    let summary = d.collect();
    let couple = data(&summary, "couple");
    expect(couple, "one_partner", "2");
    assert_eq!(array(couple, "one_partner_not_assessed").len(), 1);
    expect(couple, "one_partner_not_assessed.0.gene", r#""FXN""#);
}
