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

/// The INFO of the record at `pos`; panics if the record was dropped.
fn info_at(out: &str, pos: u64) -> String {
    out.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|f| f[1] == pos.to_string())
        .map(|f| f[7].to_owned())
        .unwrap_or_else(|| panic!("no record at pos {pos} in:\n{out}"))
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
    // Positive control: same phase set, same haplotype, within window -> tagged.
    assert_eq!(
        neighbour("0|1", Some(100), (30000211, "C", "G", "0|1", Some(100))),
        "chr22:30000211:C:G:1:cis:gene_unchecked"
    );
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
        info_at(&out, 30000210)
            .contains("PGP_NEIGHBOUR=chr22:30000211:C:G:1:unknown:gene_unchecked"),
        "hit with a neighbour must carry PGP_NEIGHBOUR: {out}"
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
    let matched: Vec<_> = out.lines().filter(|l| l.contains("\t30000401\t")).collect();
    assert!(
        matched.iter().any(|l| l.contains("\t30000401\t.\tC\tT\t")),
        "expected part record 30000401 C>T in:\n{out}"
    );
    assert!(
        matched
            .iter()
            .any(|l| l.contains("\t30000401\t.\tCAG\tTAC\t")),
        "expected combined record 30000401 CAG>TAC in:\n{out}"
    );
    for l in matched {
        assert!(!l.contains("PGP_NEIGHBOUR"), "{l}");
    }
}

#[test]
fn og_clinvar_hits_table_puts_the_neighbour_in_its_own_column() {
    let hit = rec(30000210, "C", "T", CV, "0|1", Some(100));
    let calls = [
        rec(30000210, "C", "T", ".", "0|1", Some(100)),
        rec(30000211, "C", "G", ".", "0|1", Some(100)),
    ];
    let out = tag(&[hit], &calls);
    let line = out.lines().find(|l| !l.starts_with('#')).unwrap();
    // combined_allele stays clean on a plain hit so combined-allele parsers stay pure.
    let row = String::from_utf8(hits::row(line.as_bytes(), &CallFloor::default())).unwrap();
    assert_eq!(row.split('\t').nth(9).unwrap(), ".");
    // The hits table writes the neighbour note in column 18 (`neighbour`).
    let mut tsv = Vec::new();
    hits::write_table(out.as_bytes(), &mut tsv).unwrap();
    let tsv = String::from_utf8(tsv).unwrap();
    let mut lines = tsv.lines();
    assert_eq!(lines.next().unwrap().split('\t').nth(17), Some("neighbour"));
    let cols: Vec<_> = lines.next().unwrap().split('\t').collect();
    assert_eq!(cols[10], ".");
    assert_eq!(
        cols[17],
        "a called variant chr22:30000211 C>G sits 1 bp away (same haplotype; whether it lies \
         in the hit's gene was not checked); the screen matched the individual change, and this nearby change on the same copy may \
         affect how it is interpreted"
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
    let mut cli_out = Vec::new();
    assert_eq!(
        og_clinvar::cli::run_to(
            &args(&["--mode", "tag", "--calls", &s(&calls_path), &s(&hits_path)]),
            &mut cli_out
        ),
        0
    );
    assert!(
        String::from_utf8(cli_out)
            .unwrap()
            .contains("PGP_NEIGHBOUR=chr22:30000211:C:G:1:unknown:gene_unchecked"),
        "CLI --calls must write PGP_NEIGHBOUR to stdout"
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
    let mut cli_genes_out = Vec::new();
    assert_eq!(
        og_clinvar::cli::run_to(
            &args(&[
                "--mode",
                "tag",
                "--calls",
                &s(&calls_path),
                "--genes",
                &s(&genes_path),
                &s(&hits_path)
            ]),
            &mut cli_genes_out
        ),
        0
    );
    assert!(
        String::from_utf8(cli_genes_out)
            .unwrap()
            .contains("PGP_NEIGHBOUR=chr22:30000211:C:G:1:unknown:same_gene"),
        "CLI --calls --genes must write same_gene PGP_NEIGHBOUR to stdout"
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

#[test]
fn psl_per_allele_phase_sets_count_as_unknown_not_trans() {
    // 0|1 with PSL .,7 and 1|0 with PSL 8,. cannot be assumed trans.
    let hits = concat!(
        "##fileformat=VCFv4.2\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
        "chr1\t100\t1\tC\tT\t60\tPASS\tGENEINFO=G1:1;CLNSIG=Pathogenic\tGT:PS:PSL\t0|1:10:.,7\n",
    );
    let calls = concat!(
        "##fileformat=VCFv4.2\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
        "chr1\t100\t.\tC\tT\t60\tPASS\t.\tGT:PS:PSL\t0|1:10:.,7\n",
        "chr1\t101\t.\tA\tG\t60\tPASS\t.\tGT:PS:PSL\t1|0:10:8,.\n",
    );
    let mut out = Vec::new();
    og_clinvar::join::tag_near(hits.as_bytes(), 10, Some(calls.as_bytes()), None, &mut out)
        .unwrap();
    let text = String::from_utf8(out).unwrap();
    assert!(
        text.contains("PGP_NEIGHBOUR=chr1:101:A:G:1:unknown:gene_unchecked"),
        "FORMAT/PSL must read as unknown phase, not trans: {text}"
    );
    // PSL on only the hit endpoint or only the neighbour endpoint must also stay unknown.
    for (hit_sample, call_sample) in [("0|1:10:.,7", "1|0:10:."), ("0|1:10:.", "1|0:10:8,.")] {
        let h = format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchr1\t100\t1\tC\tT\t60\tPASS\tGENEINFO=G1:1;CLNSIG=Pathogenic\tGT:PS:PSL\t{hit_sample}\n"
        );
        let c = format!(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchr1\t100\t.\tC\tT\t60\tPASS\t.\tGT:PS:PSL\t{hit_sample}\nchr1\t101\t.\tA\tG\t60\tPASS\t.\tGT:PS:PSL\t{call_sample}\n"
        );
        let mut out = Vec::new();
        og_clinvar::join::tag_near(h.as_bytes(), 10, Some(c.as_bytes()), None, &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert!(
            text.contains("PGP_NEIGHBOUR=chr1:101:A:G:1:unknown:gene_unchecked"),
            "PSL on one endpoint ({hit_sample} vs {call_sample}) must stay unknown: {text}"
        );
    }
}

#[test]
fn split_multiallelic_alleles_from_one_record_are_not_neighbours() {
    // Real bcftools --old-rec-tag PGP_SPLIT_FROM format: CHR|POS|REF|ALT|USED_ALT_IDX.
    // Two alleles split from one 1|2 record carry different trailing indexes (1 vs 2)
    // and sit on opposite copies, so neither may tag the other.
    let hits = concat!(
        "##fileformat=VCFv4.2\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
        "chr1\t100\t1\tC\tT\t60\tPASS\tPGP_SPLIT_FROM=chr1|100|CA|TA,CG|1;GENEINFO=G1:1;CLNSIG=Pathogenic\tGT:PS\t1|.:10\n",
    );
    let calls = concat!(
        "##fileformat=VCFv4.2\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
        "chr1\t100\t.\tC\tT\t60\tPASS\tPGP_SPLIT_FROM=chr1|100|CA|TA,CG|1\tGT:PS\t1|.:10\n",
        "chr1\t101\t.\tA\tG\t60\tPASS\tPGP_SPLIT_FROM=chr1|100|CA|TA,CG|2\tGT:PS\t.|1:10\n",
    );
    let mut out = Vec::new();
    og_clinvar::join::tag_near(hits.as_bytes(), 10, Some(calls.as_bytes()), None, &mut out)
        .unwrap();
    let text = String::from_utf8(out).unwrap();
    let info = info_at(&text, 100);
    assert!(
        !info.contains("PGP_NEIGHBOUR="),
        "same split origin record must not be tagged as a neighbour: {info}"
    );
}

#[test]
fn haploid_beside_diploid_het_is_unknown_and_beside_hom_is_cis() {
    assert_eq!(
        neighbour("1", None, (30000211, "C", "G", "0/1", None)),
        "chr22:30000211:C:G:1:unknown:gene_unchecked"
    );
    assert_eq!(
        neighbour("0/1", None, (30000211, "C", "G", "1", None)),
        "chr22:30000211:C:G:1:unknown:gene_unchecked"
    );
    assert_eq!(
        neighbour("1", None, (30000211, "C", "G", "1/1", None)),
        "chr22:30000211:C:G:1:cis:gene_unchecked"
    );
    assert_eq!(
        neighbour("1/1", None, (30000211, "C", "G", "1", None)),
        "chr22:30000211:C:G:1:cis:gene_unchecked"
    );
    assert_eq!(
        neighbour("1", None, (30000211, "C", "G", "1", None)),
        "chr22:30000211:C:G:1:cis:gene_unchecked"
    );
}

#[test]
fn leading_phase_sign_in_gt_is_parsed() {
    assert_eq!(
        neighbour("/0/1", None, (30000211, "C", "G", "/0/1", None)),
        "chr22:30000211:C:G:1:unknown:gene_unchecked"
    );
    assert_eq!(
        neighbour("|1", None, (30000211, "C", "G", "|1", None)),
        "chr22:30000211:C:G:1:cis:gene_unchecked"
    );
}

#[test]
fn omitted_trailing_ps_matches_absent_ps_for_trans_pair() {
    let hits = concat!(
        "##fileformat=VCFv4.2\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
        "chr1\t100\t1\tC\tT\t60\tPASS\tGENEINFO=G1:1;CLNSIG=Pathogenic\tGT:PS\t0|1\n",
    );
    let calls = concat!(
        "##fileformat=VCFv4.2\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n",
        "chr1\t100\t.\tC\tT\t60\tPASS\t.\tGT:PS\t0|1\n",
        "chr1\t101\t.\tA\tG\t60\tPASS\t.\tGT\t1|0\n",
    );
    let mut out = Vec::new();
    og_clinvar::join::tag_near(hits.as_bytes(), 10, Some(calls.as_bytes()), None, &mut out)
        .unwrap();
    let text = String::from_utf8(out).unwrap();
    let info = info_at(&text, 100);
    assert!(
        !info.contains("PGP_NEIGHBOUR="),
        "trans pair with omitted PS leaked: {info}"
    );
}

#[test]
fn deletion_overlapping_gene_only_at_unchanged_anchor_is_excluded() {
    let gtf = "chr22\tfixture\tgene\t30000200\t30000212\t.\t+\t.\tgene_name \"SYNTH2\";\n";
    let hit = rec(30000210, "C", "T", CV, "0/1", None);
    // Deletion 30000212 AC>A removes base 30000213 (outside 30000200..=30000212).
    let calls = [
        rec(30000210, "C", "T", ".", "0/1", None),
        rec(30000212, "AC", "A", ".", "0/1", None),
    ];
    let out = tag_genes(&[hit], &calls, Some(gtf));
    let info = info_at(&out, 30000210);
    assert!(
        !info.contains("PGP_NEIGHBOUR="),
        "anchor-only overlap must be excluded: {info}"
    );
}

#[test]
fn duplicate_neighbour_rows_resolve_cis_regardless_of_order() {
    let hit = rec(30000210, "C", "T", CV, "0|1", Some(10));
    let row_unk = rec(30000211, "C", "G", ".", "0/1", None);
    let row_cis = rec(30000211, "C", "G", ".", "0|1", Some(10));
    let out1 = tag(
        std::slice::from_ref(&hit),
        &[
            rec(30000210, "C", "T", ".", "0|1", Some(10)),
            row_unk.clone(),
            row_cis.clone(),
        ],
    );
    let out2 = tag(
        &[hit],
        &[
            rec(30000210, "C", "T", ".", "0|1", Some(10)),
            row_cis,
            row_unk,
        ],
    );
    let info1 = info_at(&out1, 30000210);
    let info2 = info_at(&out2, 30000210);
    assert!(
        info1.contains("PGP_NEIGHBOUR=chr22:30000211:C:G:1:cis:gene_unchecked"),
        "{info1}"
    );
    assert_eq!(info1, info2);
}

#[test]
fn long_alt_allele_is_abbreviated_in_neighbour_note() {
    let long_alt = "A".repeat(2100);
    let tag_val = format!("chr22:30000211:C:{long_alt}:1:cis:same_gene");
    let note = String::from_utf8(og_clinvar::neighbour_note(tag_val.as_bytes())).unwrap();
    assert!(
        note.len() < 300,
        "note too long ({} chars): {note}",
        note.len()
    );
    assert!(note.contains("AAAAAAAAAAAA...(2100bp)"), "{note}");
    assert!(note.contains("same haplotype, in the hit's gene"), "{note}");
    assert!(
        note.contains(
            "this nearby change on the same copy of the gene may affect how it is interpreted"
        ),
        "{note}"
    );
}

#[test]
fn conflicting_duplicate_neighbour_rows_resolve_unknown_in_both_orders() {
    let hit = rec(30000210, "C", "T", CV, "0|1", Some(10));
    let row_cis = rec(30000211, "C", "G", ".", "0|1", Some(10));
    let row_trans = rec(30000211, "C", "G", ".", "1|0", Some(10));
    let hit_call = rec(30000210, "C", "T", ".", "0|1", Some(10));
    for calls in [
        vec![hit_call.clone(), row_cis.clone(), row_trans.clone()],
        vec![hit_call.clone(), row_trans.clone(), row_cis.clone()],
    ] {
        let out = tag(std::slice::from_ref(&hit), &calls);
        let info = info_at(&out, 30000210);
        assert!(
            info.contains("PGP_NEIGHBOUR=chr22:30000211:C:G:1:unknown:gene_unchecked"),
            "cis + trans duplicates must resolve unknown: {info}"
        );
    }
    // Only opposite-copy rows still leave no tag.
    let only_trans = tag(&[hit], &[hit_call, row_trans.clone(), row_trans]);
    assert!(
        !info_at(&only_trans, 30000210).contains("PGP_NEIGHBOUR="),
        "trans-only duplicates must leave no tag"
    );
}

#[test]
fn duplicate_neighbour_with_mismatched_unphased_gt_resolves_unknown_in_both_orders() {
    let hit = rec(30000210, "C", "T", CV, "0|1", Some(10));
    let hit_call = rec(30000210, "C", "T", ".", "0|1", Some(10));
    // 1/1 (hom -> cis) vs 0/1 (het -> unknown): different unphased genotypes disagree -> unknown.
    let row_hom = rec(30000211, "C", "G", ".", "1/1", None);
    let row_het = rec(30000211, "C", "G", ".", "0/1", None);
    // 0|1:10 (het -> cis) vs 1/1 (hom -> cis, different genotype) also stays cis since both are cis;
    // 1/1 (cis) + 0/1 (unknown) has mismatched unphased genotypes -> must be unknown in both orders.
    for calls in [
        vec![hit_call.clone(), row_hom.clone(), row_het.clone()],
        vec![hit_call, row_het, row_hom],
    ] {
        let out = tag(std::slice::from_ref(&hit), &calls);
        let info = info_at(&out, 30000210);
        assert!(
            info.contains("PGP_NEIGHBOUR=chr22:30000211:C:G:1:unknown:gene_unchecked"),
            "1/1 + 0/1 duplicates must resolve unknown: {info}"
        );
    }
}

#[test]
fn multi_gene_hit_tracks_matched_and_unchecked_genes_separately() {
    let multi_cv =
        "GENEINFO=A:1|B:2;CLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter";
    let hit = rec(100, "C", "T", multi_cv, "0/1", None);
    let call_104 = [
        rec(100, "C", "T", ".", "0/1", None),
        rec(104, "A", "G", ".", "0/1", None),
    ];
    // Both A (90..=102) and B (90..=120) in GTF, call at 104 only inside B.
    let gtf_ab = format!("{}{}", gene_line("A", 90, 102), gene_line("B", 90, 120));
    let info_ab = info_at(
        &tag_genes(std::slice::from_ref(&hit), &call_104, Some(&gtf_ab)),
        100,
    );
    let val_ab = info_ab
        .split(';')
        .find_map(|kv| kv.strip_prefix("PGP_NEIGHBOUR="))
        .unwrap();
    assert_eq!(val_ab, "chr22:104:A:G:4:unknown:in+B");
    assert_eq!(
        og_clinvar::neighbour_note_for_gene(val_ab.as_bytes(), Some("A")),
        None
    );
    let b_note = og_clinvar::neighbour_note_for_gene(val_ab.as_bytes(), Some("B")).unwrap();
    assert!(b_note.contains("in B"), "{b_note}");
    assert!(
        b_note.contains(
            "it is not known whether the nearby change sits on the same copy of the gene"
        ),
        "{b_note}"
    );

    // Only A (90..=102) in GTF, B missing: call at 104 is outside A, unchecked for B.
    let gtf_a = gene_line("A", 90, 102);
    let info_a_only = info_at(
        &tag_genes(std::slice::from_ref(&hit), &call_104, Some(&gtf_a)),
        100,
    );
    let val_a_only = info_a_only
        .split(';')
        .find_map(|kv| kv.strip_prefix("PGP_NEIGHBOUR="))
        .unwrap();
    assert_eq!(val_a_only, "chr22:104:A:G:4:unknown:unchecked+B");
    assert_eq!(
        og_clinvar::neighbour_note_for_gene(val_a_only.as_bytes(), Some("A")),
        None
    );
    let b_unk = og_clinvar::neighbour_note_for_gene(val_a_only.as_bytes(), Some("B")).unwrap();
    assert!(
        b_unk.contains("whether it lies in B was not checked"),
        "{b_unk}"
    );
    assert!(!b_unk.contains("of the gene"), "{b_unk}");

    // Only A (90..=102) in GTF, call at 101 is inside A and unchecked for B.
    let call_101 = [
        rec(100, "C", "T", ".", "0/1", None),
        rec(101, "A", "G", ".", "0/1", None),
    ];
    let info_both = info_at(&tag_genes(&[hit], &call_101, Some(&gtf_a)), 100);
    let val_both = info_both
        .split(';')
        .find_map(|kv| kv.strip_prefix("PGP_NEIGHBOUR="))
        .unwrap();
    assert_eq!(val_both, "chr22:101:A:G:1:unknown:in+A/unchecked+B");
    let a_in = og_clinvar::neighbour_note_for_gene(val_both.as_bytes(), Some("A")).unwrap();
    assert!(
        a_in.contains("in A") && a_in.contains("of the gene"),
        "{a_in}"
    );
    let b_unk2 = og_clinvar::neighbour_note_for_gene(val_both.as_bytes(), Some("B")).unwrap();
    assert!(
        b_unk2.contains("whether it lies in B was not checked") && !b_unk2.contains("of the gene"),
        "{b_unk2}"
    );

    // Legacy 6-field, same_gene, and gene_unchecked tags still read cleanly.
    for (raw, want_gene) in [
        ("chr22:101:A:G:1:cis:same_gene", "in the hit's gene"),
        (
            "chr22:101:A:G:1:unknown:gene_unchecked",
            "whether it lies in the hit's gene was not checked",
        ),
        (
            "chr22:101:A:G:1:unknown",
            "whether it lies in the hit's gene was not checked",
        ),
    ] {
        let note = og_clinvar::neighbour_note_for_gene(raw.as_bytes(), Some("A")).unwrap();
        assert!(note.contains(want_gene), "{raw} -> {note}");
    }
}

#[test]
fn trimmed_anchor_snv_and_insertion_on_same_anchor_and_exclusions() {
    // Hit SNV chr22:100 A>T + insertion chr22:100 A>AC: anchor is shared, inserted C follows pos 100.
    let hit_cis = rec(100, "A", "T", CV, "0|1", Some(10));
    let ins_cis = rec(100, "A", "AC", ".", "0|1", Some(10));
    let out_cis = tag(
        std::slice::from_ref(&hit_cis),
        &[rec(100, "A", "T", ".", "0|1", Some(10)), ins_cis],
    );
    assert!(
        info_at(&out_cis, 100).contains("PGP_NEIGHBOUR=chr22:100:A:AC:1:cis:gene_unchecked"),
        "SNV + insertion on same anchor in cis must be tagged: {out_cis}"
    );
    // Same pair in trans (0|1 vs 1|0) -> no tag.
    let out_trans = tag(
        std::slice::from_ref(&hit_cis),
        &[
            rec(100, "A", "T", ".", "0|1", Some(10)),
            rec(100, "A", "AC", ".", "1|0", Some(10)),
        ],
    );
    assert!(
        !info_at(&out_trans, 100).contains("PGP_NEIGHBOUR="),
        "SNV + insertion in trans must not be tagged: {out_trans}"
    );
    // Split from one 1/2 multiallelic record -> no tag.
    let split_hit = rec(
        100,
        "A",
        "T",
        &format!("PGP_SPLIT_FROM=chr22|100|A|T,AC|1;{CV}"),
        "1/.",
        None,
    );
    let split_ins = rec(
        100,
        "A",
        "AC",
        "PGP_SPLIT_FROM=chr22|100|A|T,AC|2",
        "./1",
        None,
    );
    let out_split = tag(
        &[split_hit],
        &[
            rec(
                100,
                "A",
                "T",
                "PGP_SPLIT_FROM=chr22|100|A|T,AC|1",
                "1/.",
                None,
            ),
            split_ins,
        ],
    );
    assert!(
        !info_at(&out_split, 100).contains("PGP_NEIGHBOUR="),
        "SNV + insertion split from one 1/2 record must not be tagged: {out_split}"
    );
    // Two insertions at the same point count as overlapping -> no tag.
    let hit_ins = rec(100, "A", "AC", CV, "0/1", None);
    let out_two_ins = tag(
        &[hit_ins],
        &[
            rec(100, "A", "AC", ".", "0/1", None),
            rec(100, "A", "AG", ".", "0/1", None),
        ],
    );
    assert!(
        !info_at(&out_two_ins, 100).contains("PGP_NEIGHBOUR="),
        "two insertions at the same point must not be tagged: {out_two_ins}"
    );
    // Same change padded differently (AC>TC vs A>T) -> never tag with itself.
    let padded_hit = rec(100, "AC", "TC", CV, "0/1", None);
    let out_padded = tag(&[padded_hit], &[rec(100, "A", "T", ".", "0/1", None)]);
    assert!(
        !info_at(&out_padded, 100).contains("PGP_NEIGHBOUR="),
        "same trimmed change with different padding must not be tagged: {out_padded}"
    );
}

#[test]
fn joined_and_part_hits_still_tag_a_third_nearby_call() {
    let part = rec(30000401, "C", "T", CV, "0/1", None);
    let joined = rec(
        30000401,
        "CAG",
        "TAC",
        &format!("PGP_JOINED_FROM=chr22:30000401:C:T|chr22:30000403:G:C;{CV}"),
        "0/1",
        None,
    );
    let calls = [
        rec(30000401, "C", "T", ".", "0/1", None),
        rec(30000403, "G", "C", ".", "0/1", None),
        rec(30000405, "A", "G", ".", "0/1", None),
    ];
    let out = tag(&[part, joined], &calls);
    let rows: Vec<_> = out.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(rows.len(), 2, "{out}");
    let part_row = rows
        .iter()
        .find(|l| l.contains("\t30000401\t.\tC\tT\t"))
        .unwrap();
    let joined_row = rows
        .iter()
        .find(|l| l.contains("\t30000401\t.\tCAG\tTAC\t"))
        .unwrap();
    assert!(
        part_row.contains("PGP_PART_OF=chr22:30000401:CAG:TAC"),
        "{part_row}"
    );
    assert!(
        part_row.contains("PGP_NEIGHBOUR=chr22:30000405:A:G:4:unknown:gene_unchecked"),
        "part hit must tag third nearby call: {part_row}"
    );
    assert!(
        !part_row.contains("chr22:30000403:G:C"),
        "part hit must not tag sibling part: {part_row}"
    );
    assert!(
        joined_row.contains("PGP_NEIGHBOUR=chr22:30000405:A:G:2:unknown:gene_unchecked"),
        "joined hit must tag third nearby call: {joined_row}"
    );
    assert!(
        !joined_row.contains("PGP_NEIGHBOUR=chr22:30000401:C:T"),
        "{joined_row}"
    );
    // In _clinvar_hits.tsv, combined_allele stays pure (unphased_combined still true) and neighbour is col 18.
    let mut tsv = Vec::new();
    hits::write_table(out.as_bytes(), &mut tsv).unwrap();
    let tsv = String::from_utf8(tsv).unwrap();
    let joined_cols: Vec<_> = tsv
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|c| c[2] == "CAG" && c[3] == "TAC")
        .unwrap();
    assert!(
        og_clinvar::unphased_combined(joined_cols[10]),
        "combined_allele must stay parseable: {}",
        joined_cols[10]
    );
    assert!(
        joined_cols[17].contains("chr22:30000405 A>G"),
        "col 18 must hold 3rd neighbour: {}",
        joined_cols[17]
    );
}

#[test]
fn retag_clears_or_replaces_stale_pgp_neighbour() {
    let stale = rec(
        30000210,
        "C",
        "T",
        &format!("{CV};PGP_NEIGHBOUR=chr22:30000212:A:G:2:cis:same_gene"),
        "0/1",
        None,
    );
    let cleared = tag(
        std::slice::from_ref(&stale),
        &[rec(30000210, "C", "T", ".", "0/1", None)],
    );
    assert!(
        !info_at(&cleared, 30000210).contains("PGP_NEIGHBOUR="),
        "{cleared}"
    );
    let replaced = tag(
        &[stale],
        &[
            rec(30000210, "C", "T", ".", "0/1", None),
            rec(30000211, "C", "G", ".", "0/1", None),
        ],
    );
    let info = info_at(&replaced, 30000210);
    assert!(
        info.contains("PGP_NEIGHBOUR=chr22:30000211:C:G:1:unknown:gene_unchecked"),
        "{info}"
    );
    assert!(!info.contains("30000212"), "{info}");
}

#[test]
fn repeated_neighbour_rows_give_one_answer_in_any_order() {
    let hit = rec(30000210, "C", "T", CV, "0|1", Some(10));
    let hit_call = rec(30000210, "C", "T", ".", "0|1", Some(10));
    let row = |gt: &str, ps: Option<u32>| rec(30000211, "C", "G", ".", gt, ps);
    let cis = row("0|1", Some(10));
    let trans = row("1|0", Some(10));
    let open = row("0/1", None);
    let other_set = row("0|1", Some(20));
    for (rows, want) in [
        // A third record does not undo a conflict.
        ([&cis, &trans, &trans], "unknown"),
        ([&cis, &trans, &cis], "unknown"),
        // An unphased record does not show the other haplotype.
        ([&trans, &trans, &open], "unknown"),
        // Another phase set cannot be compared with the hit's.
        ([&cis, &cis, &other_set], "unknown"),
        ([&cis, &open, &open], "cis"),
        ([&trans, &trans, &trans], ""),
    ] {
        for order in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            let mut calls = vec![hit_call.clone()];
            calls.extend(order.map(|i| rows[i].clone()));
            let info = info_at(&tag(std::slice::from_ref(&hit), &calls), 30000210);
            let got = info
                .split(';')
                .find_map(|kv| kv.strip_prefix("PGP_NEIGHBOUR="))
                .map_or("", |v| v.split(':').nth(5).unwrap());
            assert_eq!(got, want, "{order:?} {rows:?}: {info}");
        }
    }
}

#[test]
fn a_gene_name_in_another_case_still_finds_its_span_and_its_note() {
    let cv = "GENEINFO=geneA:1|GENEB:2;CLNSIG=Pathogenic";
    let hit = rec(100, "C", "T", cv, "0/1", None);
    let calls = [
        rec(100, "C", "T", ".", "0/1", None),
        rec(101, "A", "G", ".", "0/1", None),
    ];
    let gtf = format!(
        "{}{}",
        gene_line("GeneA", 90, 120),
        gene_line("GENEB", 90, 100)
    );
    let info = info_at(&tag_genes(&[hit], &calls, Some(&gtf)), 100);
    let tag = info
        .split(';')
        .find_map(|kv| kv.strip_prefix("PGP_NEIGHBOUR="))
        .unwrap();
    assert_eq!(tag, "chr22:101:A:G:1:unknown:in+geneA");
    assert!(og_clinvar::neighbour_note_for_gene(tag.as_bytes(), Some("GENEA")).is_some());
    assert!(og_clinvar::neighbour_note_for_gene(tag.as_bytes(), Some("GENEB")).is_none());
}

/// A row that the one-allele and part-of tags name is not named again as a
/// neighbour, except when its records disagree: those tags do not say that.
#[test]
fn a_named_partner_whose_records_disagree_is_still_a_neighbour() {
    let hits = [
        rec(30000300, "A", "G", CV, "0/1", None),
        rec(30000305, "C", "T", CV, "1/1", None),
    ];
    let first = rec(30000300, "A", "G", ".", "0/1", None);
    let hom = rec(30000305, "C", "T", ".", "1/1", None);
    let het = rec(30000305, "C", "T", ".", "0/1", None);
    let agreed = info_at(
        &tag(&hits, &[first.clone(), hom.clone(), hom.clone()]),
        30000300,
    );
    assert!(
        agreed.contains("PGP_ONE_ALLELE=chr22:30000305:C:T"),
        "{agreed}"
    );
    assert!(agreed.contains("PGP_SHARED_COPY"), "{agreed}");
    assert!(!agreed.contains("PGP_NEIGHBOUR="), "{agreed}");
    for calls in [[first.clone(), hom.clone(), het.clone()], [first, het, hom]] {
        let info = info_at(&tag(&hits, &calls), 30000300);
        assert!(info.contains("PGP_ONE_ALLELE=chr22:30000305:C:T"), "{info}");
        assert!(
            info.contains("PGP_NEIGHBOUR=chr22:30000305:C:T:5:unknown:gene_unchecked"),
            "{info}"
        );
        assert!(!info.contains("PGP_SHARED_COPY"), "{info}");
    }

    // The same for the other part of a matched combined allele.
    let hits = [
        rec(30000401, "C", "T", CV, "0/1", None),
        rec(
            30000401,
            "CAG",
            "TAC",
            &format!("PGP_JOINED_FROM=chr22:30000401:C:T|chr22:30000403:G:C;PGP_SHARED_COPY;{CV}"),
            "0/1",
            None,
        ),
    ];
    let part = rec(30000401, "C", "T", ".", "0/1", None);
    let hom = rec(30000403, "G", "C", ".", "1/1", None);
    let het = rec(30000403, "G", "C", ".", "0/1", None);
    for (calls, disputed) in [
        ([part.clone(), hom.clone(), hom.clone()], false),
        ([part.clone(), hom.clone(), het.clone()], true),
        ([part, het, hom], true),
    ] {
        let out = tag(&hits, &calls);
        let row = out.lines().find(|l| l.contains("PGP_PART_OF=")).unwrap();
        assert_eq!(
            row.contains("PGP_NEIGHBOUR=chr22:30000403:G:C:2:unknown"),
            disputed,
            "{row}"
        );
        assert_eq!(row.contains("PGP_SHARED_COPY"), !disputed, "{row}");
    }
}

/// The neighbour tag of a hit with its own FORMAT and sample column, and one
/// called neighbour a base away with those of `call`.
fn phase_of(format: &str, hit: &str, call: &str) -> String {
    let row = |pos: u64, r: &str, a: &str, info: &str, sample: &str| {
        format!("chr22\t{pos}\t.\t{r}\t{a}\t50\tPASS\t{info}\t{format}\t{sample}")
    };
    let info = info_at(
        &tag(
            &[row(30000210, "C", "T", CV, hit)],
            &[
                row(30000210, "C", "T", ".", hit),
                row(30000211, "C", "G", ".", call),
            ],
        ),
        30000210,
    );
    info.split(';')
        .find_map(|kv| kv.strip_prefix("PGP_NEIGHBOUR=chr22:30000211:C:G:1:"))
        .map_or_else(
            || "none".to_owned(),
            |v| v.split(':').next().unwrap().to_owned(),
        )
}

/// A set of FORMAT/PSL names one haplotype (VCF 4.4): the order of the alleles
/// in the two GTs says nothing.
#[test]
fn psl_phase_sets_give_cis_and_trans() {
    for (hit, call, want) in [
        // One set holds both ALTs, at the same place or at another.
        ("0|1:.,7", "0|1:.,7", "cis"),
        ("0|1:.,7", "1|0:7,.", "cis"),
        ("0|1:6,7", "1|0:7,6", "cis"),
        // The set of one ALT holds the other call's REF: the other haplotype.
        ("0|1:6,7", "0|1:7,6", "none"),
        ("0|1:.,7", "1|0:8,7", "none"),
        ("0|1:6,7", "1|0:6,7", "none"),
        // No set in common, or an allele that is not phased.
        ("0|1:.,7", "1|0:8,.", "unknown"),
        ("0|1:.,7", "0|1:.,8", "unknown"),
        ("0|1:.,7", "0/1:.,7", "unknown"),
        // A list that does not fit the GT says nothing.
        ("0|1:7", "0|1:7", "unknown"),
        ("0|1:.,7", "0|1:.", "unknown"),
        // One set on both alleles is a set of the call, as in PS.
        ("0|1:7,7", "0|1:7,7", "cis"),
        ("0|1:7,7", "1|0:7,7", "unknown"),
        // A missing allele may be the other ALT.
        (".|1:6,7", "1|0:6,7", "unknown"),
    ] {
        assert_eq!(phase_of("GT:PSL", hit, call), want, "{hit} beside {call}");
    }
}

/// GATK leaves GT unphased and gives the phase in PGT, its set in PID.
#[test]
fn gatk_physical_phasing_gives_cis_and_trans() {
    for (hit, call, want) in [
        ("0/1:0|1:210_C_T", "0/1:0|1:210_C_T", "cis"),
        ("0/1:0|1:210_C_T", "0/1:1|0:210_C_T", "none"),
        ("0/1:0|1:210_C_T", "0/1:0|1:180_A_G", "unknown"),
        ("0/1:0|1:210_C_T", "0/1:.:.", "unknown"),
        ("0/1:0|1:.", "0/1:0|1:.", "unknown"),
        // A PGT that is not the GT's call is not read.
        ("0/1:0|1:210_C_T", "0/1:0|0:210_C_T", "unknown"),
        // A phased GT stands before it.
        ("0|1:0|1:210_C_T", "0|1:1|0:210_C_T", "cis"),
    ] {
        assert_eq!(
            phase_of("GT:PGT:PID", hit, call),
            want,
            "{hit} beside {call}"
        );
    }
}

fn with_format(pos: u64, r: &str, a: &str, info: &str, format: &str, sample: &str) -> String {
    format!("chr22\t{pos}\t.\t{r}\t{a}\t50\tPASS\t{info}\t{format}\t{sample}")
}

/// Two records of one call can name two PSL sets. Only one is the hit's, so
/// the phase is not known, whichever record comes first.
#[test]
fn a_repeated_call_in_another_psl_set_is_not_cis() {
    let row = |pos, r, a, info, sample| with_format(pos, r, a, info, "GT:PSL", sample);
    for (one, other, want) in [
        ("0|1:.,7", "0|1:.,8", "unknown"),
        ("0|1:6,7", "0|1:9,8", "unknown"),
        ("0|1:.,7", "1|0:7,.", "cis"),
        // A record without a phase does not contradict the other.
        ("0|1:.,7", "0/1:.,7", "cis"),
    ] {
        for (first, second) in [(one, other), (other, one)] {
            let info = info_at(
                &tag(
                    &[row(30000210, "C", "T", CV, "0|1:.,7")],
                    &[
                        row(30000210, "C", "T", ".", "0|1:.,7"),
                        row(30000211, "C", "G", ".", first),
                        row(30000211, "C", "G", ".", second),
                    ],
                ),
                30000210,
            );
            assert!(
                info.contains(&format!("PGP_NEIGHBOUR=chr22:30000211:C:G:1:{want}:")),
                "{first} then {second}: {info}"
            );
        }
    }
}

/// Two hits of one gene that one phase set puts on two haplotypes get no tag at
/// all; the same two on one haplotype, or in two sets, may be one allele.
#[test]
fn two_hits_on_two_haplotypes_are_not_named_as_one_allele() {
    for (format, a, b, linked) in [
        ("GT:PGT:PID", "0/1:0|1:210_C_T", "0/1:1|0:210_C_T", false),
        ("GT:PGT:PID", "0/1:0|1:210_C_T", "0/1:0|1:210_C_T", true),
        ("GT:PGT:PID", "0/1:0|1:210_C_T", "0/1:1|0:211_C_G", true),
        ("GT:PSL", "0|1:6,7", "1|0:6,7", false),
        ("GT:PSL", "0|1:6,7", "1|0:7,6", true),
    ] {
        for (first, second) in [(a, b), (b, a)] {
            let rows = |info: &str| {
                [
                    with_format(30000210, "C", "T", info, format, first),
                    with_format(30000211, "C", "G", info, format, second),
                ]
            };
            let out = tag(&rows(CV), &rows("."));
            for (pos, other) in [
                (30000210, "chr22:30000211:C:G"),
                (30000211, "chr22:30000210:C:T"),
            ] {
                let info = info_at(&out, pos);
                let want = if linked {
                    format!("{CV};PGP_ONE_ALLELE={other}")
                } else {
                    CV.to_owned()
                };
                assert_eq!(info, want, "{first} beside {second}");
            }
        }
    }
}

/// A combined record is only as sure as its parts: when the sample's records
/// of a part disagree, in any order, the combined row says so too.
#[test]
fn a_combined_row_with_a_disputed_part_is_not_on_a_shared_copy() {
    let joined = |gt: &str, ps: Option<u32>, flag: &str| {
        rec(
            30000401,
            "CAG",
            "TAC",
            &format!("PGP_JOINED_FROM=chr22:30000401:C:T|chr22:30000403:G:C;{flag}{CV}"),
            gt,
            ps,
        )
    };
    let first = |gt: &str, ps| rec(30000401, "C", "T", ".", gt, ps);
    let second = |gt: &str, ps| rec(30000403, "G", "C", ".", gt, ps);
    let note = |out: &str| {
        let mut rows = Vec::new();
        hits::hits(out.as_bytes(), &mut rows).unwrap();
        let rows = String::from_utf8(rows).unwrap();
        rows.split('\t').nth(9).unwrap().to_owned()
    };
    let sure = "combined allele of chr22:30000401 C>T + chr22:30000403 G>C";
    let unsure = format!("{sure}; unphased, so the parts may sit on different haplotypes");
    let (hom, het) = (second("1/1", None), second("0/1", None));
    let (cis, trans) = (second("0|1", Some(4)), second("1|0", Some(4)));
    for (row, part, rows, settled) in [
        (
            joined("0/1", None, "PGP_SHARED_COPY;"),
            first("0/1", None),
            [&hom, &hom],
            true,
        ),
        (
            joined("0/1", None, "PGP_SHARED_COPY;"),
            first("0/1", None),
            [&hom, &het],
            false,
        ),
        // The phase of the joined row came from the other part alone.
        (
            joined("0|1", Some(4), "PGP_SHARED_COPY;"),
            first("0|1", Some(4)),
            [&hom, &het],
            false,
        ),
        (
            joined("0|1", Some(4), ""),
            first("0|1", Some(4)),
            [&cis, &cis],
            true,
        ),
        (
            joined("0|1", Some(4), ""),
            first("0|1", Some(4)),
            [&cis, &trans],
            false,
        ),
    ] {
        for order in [[0, 1], [1, 0]] {
            let calls = [part.clone(), rows[order[0]].clone(), rows[order[1]].clone()];
            let out = tag(std::slice::from_ref(&row), &calls);
            let info = info_at(&out, 30000401);
            assert_eq!(
                info.contains("PGP_SHARED_COPY"),
                settled && row.contains("PGP_SHARED_COPY"),
                "{calls:?}: {info}"
            );
            let want = if settled { sure } else { &unsure };
            assert_eq!(note(&out), want, "{calls:?}");
        }
    }
}
