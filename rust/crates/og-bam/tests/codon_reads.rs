//! Tests for `og comphet codons` BAM fragment counting, all-pairs read
//! tuples, contradictory homozygous reads, and writer-to-parser round trips.

use std::fs;
use std::path::PathBuf;

use og_vcf::codon::{NOT_READ_MITO, NOT_READ_SAME_BASE, NOT_READ_TGA, Status, Table, parse_table};
use rust_htslib::bam::{self, header::HeaderRecord, record::Cigar, record::CigarString};

struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Scratch {
    fn new(name: &str) -> Scratch {
        let dir = std::env::temp_dir().join(format!("og-codons-v6-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        Scratch(dir)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).to_str().unwrap().to_owned()
    }
}

fn write_vcf(s: &Scratch, name: &str, records: &str) -> String {
    let path = s.path(name);
    let fields = "Allele|Consequence|SYMBOL|Gene|Feature|MANE_SELECT|CANONICAL|Protein_position|Codons|MAX_AF";
    fs::write(
        &path,
        format!(
            "##fileformat=VCFv4.2\n\
             ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: {fields}\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
             ##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
             {records}"
        ),
    )
    .unwrap();
    path
}

fn run_cli(s: &Scratch, vcf: &str, extra: &[&str]) -> (u8, String, String, Option<String>) {
    let out = s.path("codons.tsv");
    let mut argv = vec![
        "--vcf".to_owned(),
        vcf.to_owned(),
        "--out".to_owned(),
        out.clone(),
        "--evidence-sample".to_owned(),
        "S1".to_owned(),
    ];
    argv.extend(extra.iter().map(|x| (*x).to_owned()));
    let (mut o, mut e) = (Vec::new(), Vec::new());
    let code = og_bam::codon::cli(&argv, &mut o, &mut e);
    (
        code,
        String::from_utf8(o).unwrap(),
        String::from_utf8(e).unwrap(),
        fs::read_to_string(out).ok(),
    )
}

fn parse_written(text: &str) -> Table {
    let lines: Vec<String> = text.lines().map(str::to_owned).collect();
    parse_table(&lines).expect("writer output must parse cleanly with shared schema")
}

struct ReadSpec<'a> {
    qname: &'a str,
    pos0: i64,
    seq: Vec<u8>,
    qual: Vec<u8>,
    mapq: u8,
    flags: u16,
}

fn build_bam(s: &Scratch, name: &str, contigs: &[&str], specs: &[ReadSpec<'_>]) -> String {
    let path = s.path(name);
    let mut header = bam::Header::new();
    header.push_record(HeaderRecord::new(b"HD").push_tag(b"SO", "coordinate"));
    for &c in contigs {
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", c)
                .push_tag(b"LN", 2000),
        );
    }
    {
        let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
        for sp in specs {
            let mut rec = bam::Record::new();
            rec.set(
                sp.qname.as_bytes(),
                Some(&CigarString(vec![Cigar::Match(sp.seq.len() as u32)])),
                &sp.seq,
                &sp.qual,
            );
            rec.set_tid(0);
            rec.set_pos(sp.pos0);
            rec.set_mapq(sp.mapq);
            rec.set_flags(sp.flags);
            w.write(&rec).unwrap();
        }
    }
    bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
    path
}

fn read_seq(b101: u8, b102: u8, b103: u8) -> Vec<u8> {
    let mut seq = b"ACGTAC".repeat(10);
    seq[30] = b101;
    seq[31] = b102;
    seq[32] = b103;
    seq
}

#[test]
fn fragment_counts_mates_filters_other_alts_zero_and_no_bam() {
    let s = Scratch::new("filters");
    // CGT at 101..=103: C>T at 101, T>A at 103
    let vcf = write_vcf(
        &s,
        "vep.vcf",
        "chr1\t101\t.\tC\tT\t50\tPASS\tCSQ=T|missense_variant|G1|ENSG1|ENST1|NM_1|YES|141|Cgt/Tgt|0.001\tGT\t0/1\n\
         chr1\t103\t.\tT\tA\t50\tPASS\tCSQ=A|synonymous_variant|G1|ENSG1|ENST1|NM_1|YES|141|cgT/cgA|0.001\tGT\t0/1\n",
    );

    // Build a BAM exercising every fragment rule:
    // 1. Overlapping proper pair (flags 0x1 | 0x2 | 0x40 and 0x1 | 0x2 | 0x80) agreeing on both -> 1 "both" fragment
    // 2. Overlapping proper pair whose mates disagree at pos 101 (T vs C) -> excluded (0)
    // 3. Partial coverage (only covers 101, stops at 102) -> excluded (0)
    // 4. Duplicate flag (0x400) with both alts -> excluded (0)
    // 5. Low MAPQ (10 < 20) with both alts -> excluded (0)
    // 6. Low baseQ (10 < 20) at pos 103 -> excluded (0)
    // 7. Other alternate allele (G at pos 101, neither C nor T) -> excluded from ALL four buckets (0)
    // 7b. Overlapping proper pair with TGA (alt/alt) on mate 1 and GGA (high-Q third allele G at 101)
    //     on mate 2 -> mates disagree at pos 101, so excluded (must NOT count as "both")!
    // 8. Clean first_only (T, T) x 2 -> first_only = 2
    // 9. Clean second_only (C, A) x 3 -> second_only = 3
    // 10. Clean neither (C, T) x 4 -> neither = 4
    // 6. Low baseQ at 103
    let mut low_bq = vec![35; 60];
    low_bq[32] = 10;
    let mut specs = vec![
        // 1. Agreeing proper pair
        ReadSpec {
            qname: "pair_ok",
            pos0: 70,
            seq: read_seq(b'T', b'G', b'A'),
            qual: vec![35; 60],
            mapq: 60,
            flags: 0x1 | 0x2 | 0x40,
        },
        ReadSpec {
            qname: "pair_ok",
            pos0: 70,
            seq: read_seq(b'T', b'G', b'A'),
            qual: vec![35; 60],
            mapq: 60,
            flags: 0x1 | 0x2 | 0x80,
        },
        // 2. Disagreeing mates at pos 101
        ReadSpec {
            qname: "pair_conflict",
            pos0: 70,
            seq: read_seq(b'T', b'G', b'A'),
            qual: vec![35; 60],
            mapq: 60,
            flags: 0x1 | 0x2 | 0x40,
        },
        ReadSpec {
            qname: "pair_conflict",
            pos0: 70,
            seq: read_seq(b'C', b'G', b'A'),
            qual: vec![35; 60],
            mapq: 60,
            flags: 0x1 | 0x2 | 0x80,
        },
        // 3. Partial coverage (covers pos 101 at index 30, length 31 ends at 101 1-based, misses 103)
        ReadSpec {
            qname: "partial",
            pos0: 70,
            seq: read_seq(b'T', b'G', b'A')[..31].to_vec(),
            qual: vec![35; 31],
            mapq: 60,
            flags: 0,
        },
        // 4. Duplicate
        ReadSpec {
            qname: "dup",
            pos0: 70,
            seq: read_seq(b'T', b'G', b'A'),
            qual: vec![35; 60],
            mapq: 60,
            flags: 0x400,
        },
        // 5. Low MAPQ
        ReadSpec {
            qname: "low_mapq",
            pos0: 70,
            seq: read_seq(b'T', b'G', b'A'),
            qual: vec![35; 60],
            mapq: 10,
            flags: 0,
        },
        // 6. Low baseQ at 103
        ReadSpec {
            qname: "low_bq",
            pos0: 70,
            seq: read_seq(b'T', b'G', b'A'),
            qual: low_bq,
            mapq: 60,
            flags: 0,
        },
        // 7. Third/other alternate allele (G at 101, neither ref C nor alt T)
        ReadSpec {
            qname: "other_alt",
            pos0: 70,
            seq: read_seq(b'G', b'G', b'T'),
            qual: vec![35; 60],
            mapq: 60,
            flags: 0,
        },
        // 7b. Overlapping proper pair: mate 1 shows TGA (alt/alt), mate 2 shows GGA
        //     (high-Q third allele G at 101). Must be excluded, NOT counted as "both".
        ReadSpec {
            qname: "pair_mixed_third_alt",
            pos0: 70,
            seq: read_seq(b'T', b'G', b'A'),
            qual: vec![35; 60],
            mapq: 60,
            flags: 0x1 | 0x2 | 0x40,
        },
        ReadSpec {
            qname: "pair_mixed_third_alt",
            pos0: 70,
            seq: read_seq(b'G', b'G', b'A'),
            qual: vec![35; 60],
            mapq: 60,
            flags: 0x1 | 0x2 | 0x80,
        },
    ];
    // 8. first_only x 2
    for q in ["fo1", "fo2"] {
        specs.push(ReadSpec {
            qname: q,
            pos0: 70,
            seq: read_seq(b'T', b'G', b'T'),
            qual: vec![35; 60],
            mapq: 60,
            flags: 0,
        });
    }
    // 9. second_only x 3
    for q in ["so1", "so2", "so3"] {
        specs.push(ReadSpec {
            qname: q,
            pos0: 70,
            seq: read_seq(b'C', b'G', b'A'),
            qual: vec![35; 60],
            mapq: 60,
            flags: 0,
        });
    }
    // 10. neither (ref/ref) x 4
    for q in ["n1", "n2", "n3", "n4"] {
        specs.push(ReadSpec {
            qname: q,
            pos0: 70,
            seq: read_seq(b'C', b'G', b'T'),
            qual: vec![35; 60],
            mapq: 60,
            flags: 0,
        });
    }

    let bam = build_bam(&s, "reads.bam", &["chr1"], &specs);
    let (code, _out, err, text) = run_cli(&s, &vcf, &["--bam", &bam]);
    assert_eq!(code, 0, "stderr: {err}");
    let Table::Rows(rows) = parse_written(&text.unwrap()) else {
        panic!("expected rows");
    };
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].read_counts, "1/2/3/4");
    assert_eq!(rows[0].reads_note, ".");
    assert_eq!(rows[0].read_display(), "1/2/3/4");

    // Zero qualifying fragments (empty BAM on chr1): writes 0/0/0/0 with READS_NOTE=.
    let empty_bam = build_bam(&s, "empty.bam", &["chr1"], &[]);
    let (code0, _out0, err0, text0) = run_cli(&s, &vcf, &["--bam", &empty_bam]);
    assert_eq!(code0, 0, "stderr: {err0}");
    let Table::Rows(rows0) = parse_written(&text0.unwrap()) else {
        panic!("expected rows");
    };
    assert_eq!(rows0[0].read_counts, "0/0/0/0");
    assert_eq!(rows0[0].reads_note, ".");
    assert_eq!(rows0[0].read_display(), "0/0/0/0 (0 qualifying fragments)");

    // Absent BAM (--skip): writes . with READS_NOTE and distinct display.
    let (code_skip, _out_s, err_s, text_s) = run_cli(&s, &vcf, &["--skip", "no BAM"]);
    assert_eq!(code_skip, 0, "stderr: {err_s}");
    let Table::Rows(rows_s) = parse_written(&text_s.unwrap()) else {
        panic!("expected rows");
    };
    assert_eq!(rows_s[0].read_counts, ".");
    assert_eq!(rows_s[0].reads_note, "no BAM");
    assert_eq!(rows_s[0].read_display(), "not checked (no BAM)");

    // Arbitrary --skip text never leaks into read_display().
    let (code_arb, _out_a, err_a, text_a) = run_cli(&s, &vcf, &["--skip", "custom note BRCA1"]);
    assert_eq!(code_arb, 0, "stderr: {err_a}");
    let Table::Rows(rows_a) = parse_written(&text_a.unwrap()) else {
        panic!("expected rows");
    };
    assert_eq!(rows_a[0].read_display(), "not checked (reads skipped)");

    // Control characters in --skip or --evidence-sample are refused before writing TSV.
    let bad_out = s.path("bad_skip.tsv");
    let bad_skip_argv = vec![
        "--vcf".to_owned(),
        vcf.clone(),
        "--out".to_owned(),
        bad_out.clone(),
        "--evidence-sample".to_owned(),
        "S1".to_owned(),
        "--skip".to_owned(),
        "no\tBAM".to_owned(),
    ];
    let (mut bo, mut be) = (Vec::new(), Vec::new());
    assert_eq!(og_bam::codon::cli(&bad_skip_argv, &mut bo, &mut be), 2);
    assert!(!std::path::Path::new(&bad_out).exists());

    let bad_sample_argv = vec![
        "--vcf".to_owned(),
        vcf.clone(),
        "--out".to_owned(),
        bad_out.clone(),
        "--evidence-sample".to_owned(),
        "S1\nBAD".to_owned(),
        "--skip".to_owned(),
        "no BAM".to_owned(),
    ];
    let (mut so, mut se) = (Vec::new(), Vec::new());
    assert_eq!(og_bam::codon::cli(&bad_sample_argv, &mut so, &mut se), 2);
    assert!(!std::path::Path::new(&bad_out).exists());
}

#[test]
fn codon_genotype_phase_wording_and_contradictory_reads() {
    let s = Scratch::new("hom_contra");
    // CGT with C>T 1/1 and T>A 1/1, yet BAM has 6 TGT (first_only) and 6 CGA (second_only), 0 TGA.
    // Also includes mito, unsupported TGA, and same-base codons to confirm every row kind round-trips.
    let vcf = write_vcf(
        &s,
        "vep.vcf",
        "chr1\t101\t.\tC\tT\t50\tPASS\tCSQ=T|missense_variant|GHOM|ENSG1|ENST1|NM_1|YES|141|Cgt/Tgt|0.001\tGT\t1/1\n\
         chr1\t103\t.\tT\tA\t50\tPASS\tCSQ=A|synonymous_variant|GHOM|ENSG1|ENST1|NM_1|YES|141|cgT/cgA|0.001\tGT\t1/1\n\
         chrM\t101\t.\tC\tT\t50\tPASS\tCSQ=T|missense_variant|MT-ND1|ENSG_M|ENST_M||YES|5|Cgt/Tgt|0.001\tGT\t1/1\n\
         chrM\t103\t.\tT\tA\t50\tPASS\tCSQ=A|synonymous_variant|MT-ND1|ENSG_M|ENST_M||YES|5|cgT/cgA|0.001\tGT\t1/1\n\
         chr1\t201\t.\tG\tC\t50\tPASS\tCSQ=C|missense_variant|SELENOP|ENSG_S|ENST_S|NM_S|YES|50|tGa/tCa|0.001\tGT:PS\t1|0:100\n\
         chr1\t202\t.\tA\tC\t50\tPASS\tCSQ=C|missense_variant|SELENOP|ENSG_S|ENST_S|NM_S|YES|50|tgA/tgC|0.001\tGT:PS\t0|1:100\n\
         chr1\t301\t.\tC\tT\t50\tPASS\tCSQ=T|missense_variant|GSAME|ENSG_B|ENST_B|NM_B|YES|12|Cgt/Tgt|0.001\tGT\t0/1\n\
         chr1\t301\t.\tC\tA\t50\tPASS\tCSQ=A|missense_variant|GSAME|ENSG_B|ENST_B|NM_B|YES|12|Cgt/Agt|0.001\tGT\t0/1\n",
    );

    #[allow(clippy::vec_init_then_push)]
    let mut specs = Vec::new();
    for i in 0..6 {
        specs.push(ReadSpec {
            qname: Box::leak(format!("fo_{i}").into_boxed_str()),
            pos0: 70,
            seq: read_seq(b'T', b'G', b'T'),
            qual: vec![35; 60],
            mapq: 60,
            flags: 0,
        });
        specs.push(ReadSpec {
            qname: Box::leak(format!("so_{i}").into_boxed_str()),
            pos0: 70,
            seq: read_seq(b'C', b'G', b'A'),
            qual: vec![35; 60],
            mapq: 60,
            flags: 0,
        });
    }
    let bam = build_bam(&s, "contra.bam", &["chr1"], &specs);
    let (code, _out, err, text) = run_cli(&s, &vcf, &["--bam", &bam]);
    assert_eq!(code, 0, "stderr: {err}");
    let Table::Rows(rows) = parse_written(&text.unwrap()) else {
        panic!("expected rows");
    };
    assert_eq!(rows.len(), 4);

    // 1. Homozygous pair STILL gets fragment counts (0/6/6/0) beside both_on_both!
    assert_eq!(rows[0].gene, "GHOM");
    assert_eq!(rows[0].status, Status::Conditional);
    assert_eq!(rows[0].caller_phase, "both_on_both");
    assert_eq!(rows[0].read_counts, "0/6/6/0");
    assert_eq!(rows[0].reads_note, ".");
    assert_eq!(
        rows[0].caller_phase_sentences(),
        "Both changes are called on both copies."
    );

    // 2. Mito not_read with empty REF_AA
    assert_eq!(rows[1].gene, "MT-ND1");
    assert_eq!(rows[1].status, Status::NotRead);
    assert_eq!(rows[1].ref_aa, ".");
    assert_eq!(rows[1].reading, NOT_READ_MITO);

    // 3. Unsupported TGA not_read with empty REF_AA
    assert_eq!(rows[2].gene, "SELENOP");
    assert_eq!(rows[2].status, Status::NotRead);
    assert_eq!(rows[2].ref_aa, ".");
    assert_eq!(rows[2].reading, NOT_READ_TGA);

    // 4. Same base not_read with empty REF_AA
    assert_eq!(rows[3].gene, "GSAME");
    assert_eq!(rows[3].status, Status::NotRead);
    assert_eq!(rows[3].ref_aa, ".");
    assert_eq!(rows[3].reading, NOT_READ_SAME_BASE);

    // Unavailable VCF (no CSQ Codons) writes #unavailable and parses cleanly.
    let no_codons = s.path("nocodons.vcf");
    fs::write(
        &no_codons,
        "##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|SYMBOL|Feature\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
    )
    .unwrap();
    let (u_code, u_out, u_err, u_text) = run_cli(&s, &no_codons, &["--skip", "no BAM"]);
    assert_eq!(u_code, 0, "stderr: {u_err}");
    assert!(u_out.contains("NOTE:"));
    assert_eq!(
        parse_written(&u_text.unwrap()),
        Table::Unavailable("no Codons, Protein_position in the CSQ".to_owned())
    );
}

#[test]
fn skip_reason_rejects_dot_and_blank_but_accepts_descriptive_reason() {
    let s = Scratch::new("skip-validation");
    let vcf = write_vcf(
        &s,
        "in.vcf",
        concat!(
            "chr1\t101\t.\tC\tT\t50\tPASS\tCSQ=T|missense_variant|G1|ENSG1|ENST1|NM_1|YES|10|Cgt/Tgt|0.001\tGT:PS\t0|1:100\n",
            "chr1\t103\t.\tT\tA\t50\tPASS\tCSQ=A|synonymous_variant|G1|ENSG1|ENST1|NM_1|YES|10|cgT/cgA|0.001\tGT:PS\t0|1:100\n",
        ),
    );

    for bad in [".", " . ", "", "   ", "no\tBAM", "no\nBAM"] {
        let (code, _out, err, text) = run_cli(&s, &vcf, &["--skip", bad]);
        assert_eq!(code, 2, "expected --skip {bad:?} to be refused; err={err}");
        assert!(
            err.contains("--skip"),
            "expected clear --skip message for {bad:?}; err={err}"
        );
        assert!(
            text.is_none(),
            "refused --skip {bad:?} must not write an output file"
        );
    }

    let reason = "no BAM for this sample in the samplesheet";
    let (code, _out, err, text) = run_cli(&s, &vcf, &["--skip", reason]);
    assert_eq!(code, 0, "stderr: {err}");
    let Table::Rows(rows) = parse_written(&text.expect("codon table written")) else {
        panic!("expected rows");
    };
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].read_counts, ".");
    assert_eq!(rows[0].reads_note, reason);
}
