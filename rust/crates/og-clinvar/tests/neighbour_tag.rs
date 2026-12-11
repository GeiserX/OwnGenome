//! `og clinvar join-adjacent --mode tag --calls VCF`: a lone P/LP hit with
//! a called neighbour that is not a hit itself.
//!
//! ClinVar classifies the single record. When a second called variant sits
//! a few bases away on the same haplotype (in the same codon, or an indel
//! that restores the frame), the person's allele holds both changes, and
//! the record's classification may not describe it. The combined record
//! step 06 builds matches nothing in the P/LP subset in that case, so
//! without the calls the hit reads as a plain P/LP call. With the calls,
//! the tag pass writes `PGP_NEIGHBOUR` on the hit, and `og clinvar hits`
//! words it in the combined-allele column.
//!
//! Synthetic records at real GRCh38 chr22 bases (the same stretch as
//! `port_tests_sv_clinvar_str_join.rs`): the hit is chr22:30000210 C>T.

use std::io::Cursor;

use og_clinvar::CallFloor;
use og_clinvar::hits;
use og_clinvar::join::{self, WINDOW};

const HEAD: &str = "##fileformat=VCFv4.2\n##contig=<ID=chr22,length=50818468>\n\
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";

const CV: &str =
    "GENEINFO=SYNTH2:2;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter";

/// One record: GT alone, or GT:PS.
fn rec(pos: u64, r: &str, a: &str, info: &str, gt: &str, ps: Option<u32>) -> String {
    match ps {
        Some(ps) => format!("chr22\t{pos}\t.\t{r}\t{a}\t50\tPASS\t{info}\tGT:PS\t{gt}:{ps}"),
        None => format!("chr22\t{pos}\t.\t{r}\t{a}\t50\tPASS\t{info}\tGT\t{gt}"),
    }
}

fn vcf(records: &[String]) -> String {
    HEAD.to_owned() + &records.join("\n") + "\n"
}

/// The tag pass with `calls`: the whole output.
fn tag(hits: &[String], calls: &[String]) -> String {
    tag_genes(hits, calls, None)
}

/// The tag pass with `calls` and, when given, a GENCODE gene GTF.
fn tag_genes(hits: &[String], calls: &[String], gtf: Option<&str>) -> String {
    let genes = gtf.map(|g| join::Genes::read(Cursor::new(g)).expect("genes"));
    let mut out = Vec::new();
    join::tag_near(
        Cursor::new(vcf(hits)),
        WINDOW,
        Some(Cursor::new(vcf(calls))),
        genes.as_ref(),
        &mut out,
    )
    .expect("tag");
    String::from_utf8(out).unwrap()
}

/// A GENCODE gene line for `name` over `start..=end` on chr22.
fn gene_line(name: &str, start: u64, end: u64) -> String {
    format!(
        "chr22\tHAVANA\tgene\t{start}\t{end}\t.\t+\t.\tgene_id \"ENSG0\"; gene_type \"protein_coding\"; gene_name \"{name}\"; level 2;\n"
    )
}

/// The hit's `PGP_NEIGHBOUR` with the gene GTF `gtf`, one het neighbour.
fn neighbour_in(gtf: &str, n: (u64, &str, &str)) -> String {
    let hit = rec(30000210, "C", "T", CV, "0/1", None);
    let calls = [
        rec(30000210, "C", "T", ".", "0/1", None),
        rec(n.0, n.1, n.2, ".", "0/1", None),
    ];
    let mut calls = calls.to_vec();
    calls.sort_by_key(|l| l.split('\t').nth(1).unwrap().parse::<u64>().unwrap());
    let info = info_at(&tag_genes(&[hit], &calls, Some(gtf)), 30000210);
    info.split(';')
        .find_map(|kv| kv.strip_prefix("PGP_NEIGHBOUR="))
        .unwrap_or("")
        .to_owned()
}

/// The INFO of the record at `pos`.
fn info_at(out: &str, pos: u64) -> String {
    out.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|f| f[1] == pos.to_string())
        .map(|f| f[7].to_owned())
        .unwrap_or_default()
}

/// A stop-gained-like hit at 30000210 and one neighbour, both with the GTs
/// given: the hit's `PGP_NEIGHBOUR` value, or "" when it has none.
fn neighbour(hit_gt: &str, hit_ps: Option<u32>, n: (u64, &str, &str, &str, Option<u32>)) -> String {
    let hit = rec(30000210, "C", "T", CV, hit_gt, hit_ps);
    let calls = [
        rec(30000210, "C", "T", ".", hit_gt, hit_ps),
        rec(n.0, n.1, n.2, ".", n.3, n.4),
    ];
    let mut calls = calls.to_vec();
    calls.sort_by_key(|l| l.split('\t').nth(1).unwrap().parse::<u64>().unwrap());
    let info = info_at(&tag(&[hit], &calls), 30000210);
    info.split(';')
        .find_map(|kv| kv.strip_prefix("PGP_NEIGHBOUR="))
        .unwrap_or("")
        .to_owned()
}

#[test]
fn a_neighbour_in_the_same_codon_is_named_with_its_phase() {
    // One phase set, both ALTs on the second haplotype: cis.
    assert_eq!(
        neighbour("0|1", Some(100), (30000211, "C", "G", "0|1", Some(100))),
        "chr22:30000211:C:G:1:cis:gene_unchecked"
    );
    // Two unphased hets: the genotypes cannot tell.
    assert_eq!(
        neighbour("0/1", None, (30000211, "C", "G", "0/1", None)),
        "chr22:30000211:C:G:1:unknown:gene_unchecked"
    );
    // A hom neighbour sits on both haplotypes, so on the hit's too.
    assert_eq!(
        neighbour("0/1", None, (30000211, "C", "G", "1/1", None)),
        "chr22:30000211:C:G:1:cis:gene_unchecked"
    );
    // Phased in another phase set: unknown.
    assert_eq!(
        neighbour("0|1", Some(100), (30000211, "C", "G", "0|1", Some(200))),
        "chr22:30000211:C:G:1:unknown:gene_unchecked"
    );
    // A deletion that ends two bases before the hit (TAAT at 30000205-208).
    assert_eq!(
        neighbour("0/1", None, (30000205, "TAAT", "T", "0/1", None)),
        "chr22:30000205:TAAT:T:2:unknown:gene_unchecked"
    );
}

#[test]
fn a_missing_allele_keeps_cis_possible() {
    // 1|. and .|1 in one phase set: the hit's second copy and the
    // neighbour's first are unknown, so both ALTs may share a haplotype.
    assert_eq!(
        neighbour("1|.", Some(100), (30000211, "C", "G", ".|1", Some(100))),
        "chr22:30000211:C:G:1:unknown:gene_unchecked"
    );
    // 1|. against 0|1: the hit's unknown second copy may be the ALT too.
    assert_eq!(
        neighbour("1|.", Some(100), (30000211, "C", "G", "0|1", Some(100))),
        "chr22:30000211:C:G:1:unknown:gene_unchecked"
    );
    // 1|0 against .|1: the neighbour's uncalled first copy may be the ALT
    // on the hit's haplotype.
    assert_eq!(
        neighbour("1|0", Some(100), (30000211, "C", "G", ".|1", Some(100))),
        "chr22:30000211:C:G:1:unknown:gene_unchecked"
    );
    // 1|0 against 0|1, every allele called: trans, left out.
    assert_eq!(
        neighbour("1|0", Some(100), (30000211, "C", "G", "0|1", Some(100))),
        ""
    );
}

#[test]
fn with_the_gene_annotation_only_a_neighbour_in_the_hits_gene_is_named() {
    // SYNTH2 ends at 30000212; another gene starts at 30000214.
    let gtf = format!(
        "##description: synthetic\n{}{}",
        gene_line("SYNTH2", 30000100, 30000212),
        gene_line("OTHER", 30000214, 30000400)
    );
    // The same codon, inside SYNTH2.
    assert_eq!(
        neighbour_in(&gtf, (30000211, "C", "G")),
        "chr22:30000211:C:G:1:unknown:same_gene"
    );
    // Four bases away, in the window, but past SYNTH2's end: it cannot
    // change SYNTH2's codon or frame, so it is left out.
    assert_eq!(neighbour_in(&gtf, (30000214, "A", "G")), "");
    // A deletion that reaches into SYNTH2 from outside it still counts.
    let gtf_late = gene_line("SYNTH2", 30000207, 30000300);
    assert_eq!(
        neighbour_in(&gtf_late, (30000205, "TAAT", "T")),
        "chr22:30000205:TAAT:T:2:unknown:same_gene"
    );
    // An annotation without the hit's gene checks nothing.
    assert_eq!(
        neighbour_in(
            &gene_line("OTHER", 30000214, 30000400),
            (30000214, "A", "G")
        ),
        "chr22:30000214:A:G:4:unknown:gene_unchecked"
    );
}

#[test]
fn no_neighbour_when_the_phase_set_shows_trans_or_it_is_too_far_or_not_called() {
    // One phase set, the ALTs on different haplotypes: not one allele.
    assert_eq!(
        neighbour("0|1", Some(100), (30000211, "C", "G", "1|0", Some(100))),
        ""
    );
    // 30 bases away: outside the window.
    assert_eq!(
        neighbour("0/1", None, (30000240, "A", "G", "0/1", None)),
        ""
    );
    // A record with no ALT in its genotype is no called variant.
    assert_eq!(
        neighbour("0/1", None, (30000211, "C", "G", "0/0", None)),
        ""
    );
}

#[test]
fn the_tag_adds_its_header_line_and_leaves_the_rest_as_before() {
    let hits = [
        rec(30000210, "C", "T", CV, "0/1", None),
        rec(30000300, "A", "G", CV, "0/1", None),
    ];
    let calls = [
        rec(30000210, "C", "T", ".", "0/1", None),
        rec(30000211, "C", "G", ".", "0/1", None),
        rec(30000300, "A", "G", ".", "0/1", None),
    ];
    let out = tag(&hits, &calls);
    let line = out
        .lines()
        .position(|l| l.starts_with("##INFO=<ID=PGP_NEIGHBOUR,"))
        .expect("the PGP_NEIGHBOUR header line");
    let chrom = out.lines().position(|l| l.starts_with("#CHROM")).unwrap();
    assert_eq!(
        line + 1,
        chrom,
        "the header line goes just before #CHROM: {out}"
    );
    assert!(
        out.contains(&hits[1]),
        "a hit with no neighbour is unchanged: {out}"
    );
    // Without the calls the tag pass writes what it wrote before.
    let mut plain = Vec::new();
    join::tag(Cursor::new(vcf(&hits)), WINDOW, &mut plain).unwrap();
    assert_eq!(String::from_utf8(plain).unwrap(), vcf(&hits));
}

#[test]
fn hits_already_joined_or_named_get_no_second_note() {
    let hits = [
        rec(30000300, "A", "G", CV, "0/1", None),
        rec(30000305, "C", "T", CV, "0/1", None),
        rec(30000401, "C", "T", CV, "0/1", None),
        rec(
            30000401,
            "CAG",
            "TAC",
            &format!("PGP_JOINED_FROM=chr22:30000401:C:T|chr22:30000403:G:C;{CV}"),
            "0/1",
            None,
        ),
    ];
    let calls = [
        rec(30000300, "A", "G", ".", "0/1", None),
        rec(30000305, "C", "T", ".", "0/1", None),
        rec(30000401, "C", "T", ".", "0/1", None),
        rec(30000403, "G", "C", ".", "0/1", None),
    ];
    let out = tag(&hits, &calls);
    // Two hits in one gene: PGP_ONE_ALLELE names the other; the same call
    // is not named again as a neighbour.
    assert_eq!(
        info_at(&out, 30000300),
        format!("{CV};PGP_ONE_ALLELE=chr22:30000305:C:T")
    );
    // A part of a matched combined allele, and the combined record: no
    // neighbour note (the combined record is the allele).
    for l in out.lines().filter(|l| l.contains("\t30000401\t")) {
        assert!(!l.contains("PGP_NEIGHBOUR"), "{l}");
    }
}

#[test]
fn og_clinvar_hits_words_the_neighbour_in_the_combined_allele_column() {
    let hit = rec(30000210, "C", "T", CV, "0|1", Some(100));
    let calls = [
        rec(30000210, "C", "T", ".", "0|1", Some(100)),
        rec(30000211, "C", "G", ".", "0|1", Some(100)),
    ];
    let out = tag(&[hit], &calls);
    let line = out.lines().find(|l| !l.starts_with('#')).unwrap();
    let row = String::from_utf8(hits::row(line.as_bytes(), &CallFloor::default())).unwrap();
    let combined = row.split('\t').nth(9).unwrap();
    assert_eq!(
        combined,
        "a called variant chr22:30000211 C>G sits 1 bp away (same haplotype; whether it lies \
         in the hit's gene was not checked); no ClinVar record of the combined change matched, and it may alter the same codon or \
         reading frame, so this single-record classification may not apply"
    );
}

#[test]
fn the_command_line_reads_the_calls_and_refuses_them_elsewhere() {
    let dir = std::env::temp_dir().join(format!("og-neighbour-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let hits_path = dir.join("hits.vcf");
    let calls_path = dir.join("calls.vcf");
    std::fs::write(&hits_path, vcf(&[rec(30000210, "C", "T", CV, "0/1", None)])).unwrap();
    std::fs::write(
        &calls_path,
        vcf(&[
            rec(30000210, "C", "T", ".", "0/1", None),
            rec(30000211, "C", "G", ".", "0/1", None),
        ]),
    )
    .unwrap();
    let s = |p: &std::path::Path| p.to_string_lossy().into_owned();
    let args = |extra: &[&str]| {
        let mut a: Vec<String> = ["join-adjacent"].iter().map(|x| (*x).to_owned()).collect();
        a.extend(extra.iter().map(|x| (*x).to_owned()));
        a
    };
    assert_eq!(
        og_clinvar::cli::main(&args(&[
            "--mode",
            "tag",
            "--calls",
            &s(&calls_path),
            &s(&hits_path)
        ])),
        0
    );
    assert_eq!(
        og_clinvar::cli::main(&args(&[
            "--mode",
            "prepare",
            "--calls",
            &s(&calls_path),
            &s(&hits_path)
        ])),
        2,
        "--calls goes with --mode tag only"
    );
    assert_eq!(
        og_clinvar::cli::main(&args(&[
            "--mode",
            "tag",
            "--calls",
            &s(&dir.join("absent.vcf")),
            &s(&hits_path)
        ])),
        1,
        "an unreadable calls file is a read error"
    );
    let genes_path = dir.join("genes.gtf");
    std::fs::write(&genes_path, gene_line("SYNTH2", 30000100, 30000300)).unwrap();
    assert_eq!(
        og_clinvar::cli::main(&args(&[
            "--mode",
            "tag",
            "--calls",
            &s(&calls_path),
            "--genes",
            &s(&genes_path),
            &s(&hits_path)
        ])),
        0
    );
    assert_eq!(
        og_clinvar::cli::main(&args(&[
            "--mode",
            "tag",
            "--genes",
            &s(&genes_path),
            &s(&hits_path)
        ])),
        2,
        "--genes goes with --calls only"
    );
    assert_eq!(
        og_clinvar::cli::main(&args(&[
            "--mode",
            "tag",
            "--calls",
            &s(&calls_path),
            "--genes",
            &s(&dir.join("absent.gtf")),
            &s(&hits_path)
        ])),
        1,
        "an unreadable gene file is a read error"
    );
    std::fs::remove_dir_all(&dir).ok();
}
