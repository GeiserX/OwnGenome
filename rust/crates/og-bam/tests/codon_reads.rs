//! `og comphet codons` from a VEP VCF and a BAM: the reads say which SNVs of a
//! codon share a copy, and only those are read as one codon.

use rust_htslib::bam::{self, header::HeaderRecord, record::Cigar, record::CigarString};
use std::fs;
use std::path::PathBuf;

struct Scratch(PathBuf);

impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Scratch {
    fn new(name: &str) -> Scratch {
        let dir = std::env::temp_dir().join(format!("og-codons-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        Scratch(dir)
    }

    fn path(&self, name: &str) -> String {
        self.0.join(name).to_str().unwrap().to_owned()
    }
}

/// CGT (Arg) at positions 101 to 103: T at 101 gives Cys, A at 103 is
/// synonymous, both together TGA, a stop.
const RECORDS: &str = "chr1\t101\t.\tC\tT\t50\tPASS\tCSQ=T|missense_variant|G|ENSG1|ENST1|NM_1.1|YES|141|Cgt/Tgt|0.2\tGT\tGT1\n\
                       chr1\t103\t.\tT\tA\t50\tPASS\tCSQ=A|synonymous_variant|G|ENSG1|ENST1|NM_1.1|YES|141|cgT/cgA|0.0001\tGT\tGT2\n";

fn vcf(s: &Scratch, gts: [&str; 2]) -> String {
    let path = s.path("vep.vcf");
    let fields = "Allele|Consequence|SYMBOL|Gene|Feature|MANE_SELECT|CANONICAL|Protein_position|Codons|MAX_AF";
    let records = RECORDS.replace("GT1", gts[0]).replace("GT2", gts[1]);
    fs::write(&path, format!(
        "##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: {fields}\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n{records}"
    )).unwrap();
    path
}

/// A BAM of 60-base reads from position 71: `n` of each (base at 101, base at
/// 103, base quality).
fn reads(s: &Scratch, kinds: &[(u8, u8, u8, usize)]) -> String {
    let path = s.path("reads.bam");
    let mut header = bam::Header::new();
    header.push_record(HeaderRecord::new(b"HD").push_tag(b"SO", "coordinate"));
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "chr1")
            .push_tag(b"LN", 1000),
    );
    {
        let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
        for (k, &(first, second, quality, n)) in kinds.iter().enumerate() {
            for i in 0..n {
                let mut seq = b"ACGTAC".repeat(10);
                (seq[30], seq[31], seq[32]) = (first, b'G', second);
                let mut rec = bam::Record::new();
                rec.set(
                    format!("r{k}_{i}").as_bytes(),
                    Some(&CigarString(vec![Cigar::Match(60)])),
                    &seq,
                    &[quality; 60],
                );
                rec.set_tid(0);
                rec.set_pos(70);
                rec.set_mapq(60);
                rec.set_flags(0);
                w.write(&rec).unwrap();
            }
        }
    }
    bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
    path
}

/// (exit code, standard output, the table when there is one)
fn run(s: &Scratch, vcf: &str, more: [&str; 2]) -> (u8, String, Option<String>) {
    let out = s.path("codons.tsv");
    let argv: Vec<String> = [
        "--vcf",
        vcf,
        "--out",
        &out,
        "--evidence-sample",
        "S1",
        more[0],
        more[1],
    ]
    .map(str::to_owned)
    .to_vec();
    let (mut o, mut e) = (Vec::new(), Vec::new());
    let code = og_bam::codon::cli(&argv, &mut o, &mut e);
    assert!(e.is_empty(), "{}", String::from_utf8_lossy(&e));
    (
        code,
        String::from_utf8(o).unwrap(),
        fs::read_to_string(out).ok(),
    )
}

/// The named cells of the one row.
fn row<const N: usize>(table: &str, columns: [&str; N]) -> [String; N] {
    let mut lines = table.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let cells: Vec<&str> = lines.next().expect("a row").split('\t').collect();
    assert_eq!((head.len(), lines.next()), (cells.len(), None));
    columns.map(|c| cells[head.iter().position(|h| *h == c).unwrap()].to_owned())
}

const SEEN: [&str; 6] = [
    "PROTEIN_TOGETHER",
    "EFFECT",
    "COPIES",
    "PHASE",
    "CIS_READS",
    "TRANS_READS",
];

#[test]
fn the_reads_decide_whether_the_codon_is_a_stop() {
    let cases: [(&str, &[(u8, u8, u8, usize)], [&str; 6]); 4] = [
        // Twelve reads with both changes and twelve with neither, which say cis too.
        (
            "cis",
            &[(b'T', b'A', 40, 12), (b'C', b'T', 40, 12)],
            ["p.Arg141Ter", "stop_gained", "one", "cis", "24", "0"],
        ),
        // The control: the same calls, each change on its own copy.
        (
            "trans",
            &[(b'T', b'T', 40, 12), (b'C', b'A', 40, 12)],
            [".", "as_alone", ".", "trans", "0", "24"],
        ),
        // One read is not enough.
        (
            "few",
            &[(b'T', b'A', 40, 1)],
            ["p.Arg141Ter", "stop_gained", ".", "unknown", "1", "0"],
        ),
        // Bases below quality 20 are no evidence.
        (
            "lowq",
            &[(b'T', b'A', 10, 12)],
            ["p.Arg141Ter", "stop_gained", ".", "unknown", "0", "0"],
        ),
    ];
    for (name, kinds, want) in cases {
        let s = Scratch::new(name);
        let (code, _, table) = run(&s, &vcf(&s, ["0/1", "0/1"]), ["--bam", &reads(&s, kinds)]);
        assert_eq!(code, 0);
        assert_eq!(row(&table.unwrap(), SEEN), want, "{name}");
    }
}

#[test]
fn a_homozygous_change_needs_no_reads_and_the_rarest_one_sets_the_frequency() {
    let s = Scratch::new("hom");
    let (code, said, table) = run(&s, &vcf(&s, ["1/1", "0/1"]), ["--skip", "no BAM"]);
    let table = table.unwrap();
    assert_eq!(code, 0);
    assert_eq!(
        row(&table, SEEN),
        ["p.Arg141Ter", "stop_gained", "one", "cis", ".", "."]
    );
    assert_eq!(
        row(
            &table,
            [
                "VARIANTS",
                "GENOTYPES",
                "PROTEIN_ALONE",
                "LOWEST_AF",
                "FREQ_TIER",
                "PGP_READ_PHASE_V2"
            ]
        ),
        [
            "chr1:101 C>T + chr1:103 T>A",
            "1/1 + 0/1",
            "p.Arg141Cys + p.Arg141=",
            "0.0001",
            "rare",
            "S1"
        ]
    );
    assert!(
        said.contains("1 codons; 1 read differently together, 0 would"),
        "{said}"
    );
}

#[test]
fn without_a_bam_two_hets_are_unknown_with_the_reason() {
    let s = Scratch::new("nobam");
    let (_, _, table) = run(&s, &vcf(&s, ["0/1", "0/1"]), ["--skip", "no BAM"]);
    assert_eq!(
        row(&table.unwrap(), ["EFFECT", "PHASE", "PHASE_NOTE"]),
        ["stop_gained", "unknown", "no BAM"]
    );
}

#[test]
fn a_csq_without_codons_gives_a_note_and_no_table() {
    let s = Scratch::new("nocodons");
    let path = vcf(&s, ["0/1", "0/1"]);
    let old = fs::read_to_string(&path)
        .unwrap()
        .replace("|Codons|", "|Other|");
    fs::write(&path, old).unwrap();
    let (code, said, table) = run(&s, &path, ["--skip", "no BAM"]);
    assert_eq!((code, table), (0, None));
    assert!(
        said.starts_with("NOTE: ") && said.contains("no Codons in the CSQ"),
        "{said}"
    );
}
