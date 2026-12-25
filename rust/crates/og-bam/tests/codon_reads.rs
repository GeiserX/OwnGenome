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

/// (base at 101, base at 103, base quality, how many reads)
type Kind = (u8, u8, u8, usize);

/// A BAM of 60-base reads from position 71, `n` of each kind.
fn reads(s: &Scratch, kinds: &[Kind]) -> String {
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

/// The name of a case, its reads and the cells of [`SEEN`].
type Case<'a> = (&'a str, &'a [Kind], [&'a str; 6]);

#[test]
fn the_reads_decide_whether_the_codon_is_a_stop() {
    let cases: [Case; 4] = [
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
        said.contains("1 codons; 1 read differently together, 0 may"),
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

/// The VCF's own CSQ, without its Codons field.
fn drop_codons(path: &str) {
    let old = fs::read_to_string(path).unwrap();
    assert!(old.contains("|Codons|"));
    fs::write(path, old.replace("|Codons|", "|Other|")).unwrap();
}

#[test]
fn a_csq_without_codons_replaces_the_table_of_an_earlier_run() {
    let s = Scratch::new("nocodons");
    let path = vcf(&s, ["1/1", "1/1"]);
    let (_, _, first) = run(&s, &path, ["--skip", "no BAM"]);
    let first = first.unwrap();
    assert!(first.contains("stop_gained"), "{first}");
    drop_codons(&path);
    let (code, said, table) = run(&s, &path, ["--skip", "no BAM"]);
    assert_eq!(code, 0);
    assert!(
        said.starts_with("NOTE: ") && said.contains("no Codons in the CSQ"),
        "{said}"
    );
    // The reason, then the header of a table, and no row of the earlier run.
    let header = first.lines().next().unwrap();
    let want = format!("#unavailable: no Codons in the CSQ\n{header}\n");
    assert_eq!(table.unwrap(), want);
    assert!(want.starts_with(og_bam::codon::UNAVAILABLE));
    assert_eq!(header, og_bam::codon::header());
}

/// One transcript and position on two contigs is two codons.
#[test]
fn a_codon_is_counted_on_each_contig() {
    let s = Scratch::new("contigs");
    let path = vcf(&s, ["1/1", "1/1"]);
    let text = fs::read_to_string(&path).unwrap();
    let second: String = text
        .lines()
        .filter(|l| l.starts_with("chr1\t"))
        .map(|l| l.replace("chr1\t", "chr2\t") + "\n")
        .collect();
    fs::write(&path, text + &second).unwrap();
    let (_, said, table) = run(&s, &path, ["--skip", "no BAM"]);
    assert_eq!(table.unwrap().lines().count(), 1 + 2);
    assert!(
        said.contains(": 2 codons; 2 read differently together, 0 may"),
        "{said}"
    );
}

/// A VCF with the fields and no codon to list is a result: only the header.
#[test]
fn no_shared_codon_is_a_table_without_rows() {
    let s = Scratch::new("none");
    let (code, said, table) = run(&s, &vcf(&s, ["0/1", "0/0"]), ["--skip", "no BAM"]);
    let table = table.unwrap();
    assert_eq!((code, table.lines().count()), (0, 1));
    assert!(
        table.starts_with("GENE\t") && said.contains(": 0 codons;"),
        "{said}"
    );
}

/// Three SNVs of one codon: rows are the ways to read it, codons are places.
#[test]
fn a_codon_with_several_readings_is_counted_once() {
    let s = Scratch::new("three");
    let third = "chr1\t102\t.\tG\tA\t50\tPASS\tCSQ=A|missense_variant|G|ENSG1|ENST1|NM_1.1|YES|141|cGt/cAt|0.0001\tGT\tGT3\n";
    let add = |gts: [&str; 3]| {
        let path = vcf(&s, [gts[0], gts[1]]);
        let text = fs::read_to_string(&path).unwrap() + &third.replace("GT3", gts[2]);
        fs::write(&path, text).unwrap();
        run(&s, &path, ["--skip", "no BAM"])
    };
    let (_, said, table) = add(["0/1"; 3]);
    assert_eq!(table.unwrap().lines().count(), 1 + 4);
    assert!(
        said.contains(": 1 codons; 0 read differently together, 1 may"),
        "{said}"
    );
    // Two on every copy and one on one: both copies are certain.
    let (_, said, table) = add(["1/1", "0/1", "1/1"]);
    let table = table.unwrap();
    let notes: Vec<&str> = table
        .lines()
        .skip(1)
        .map(|l| l.split('\t').nth(15).unwrap())
        .collect();
    assert_eq!(
        notes,
        [
            "one of them is homozygous, so it is on every copy",
            "homozygous: on every copy; the other SNV of this codon is not on this one"
        ]
    );
    assert!(
        said.contains(": 1 codons; 1 read differently together, 0 may"),
        "{said}"
    );
}

/// The first and the last SNV each in trans with the middle one: they share
/// the other copy, though no read covers both. The row says how it is known.
#[test]
fn two_snvs_apart_from_a_third_are_on_one_copy() {
    let s = Scratch::new("apart");
    let path = vcf(&s, ["0/1", "0/1"]);
    let third = "chr1\t102\t.\tG\tA\t50\tPASS\tCSQ=A|missense_variant|G|ENSG1|ENST1|NM_1.1|YES|141|cGt/cAt|0.0001\tGT\t0/1\n";
    let text = fs::read_to_string(&path).unwrap() + third;
    let scan = og_vcf::codon::scan(text.as_bytes()).unwrap().unwrap();
    let verdicts = og_bam::codon::pairs(&scan)
        .into_iter()
        .map(|(gene, v1, v2)| {
            let apart = v1.1 == 102 || v2.1 == 102;
            og_bam::comphet::Row {
                gene,
                v1,
                v2,
                phase: if apart { "trans" } else { "unknown" },
                counts: Some(if apart { (0, 9) } else { (0, 0) }),
                note: "from the reads".to_owned(),
            }
        });
    let rows = og_bam::codon::rows(&scan, verdicts.collect());
    assert_eq!(rows.len(), 2, "{rows:?}");
    let cell = |row: usize, name: &str| {
        let at = og_bam::codon::COLUMNS.iter().position(|c| *c == name);
        rows[row][at.unwrap()].as_str()
    };
    let first = [
        "CODON_TOGETHER",
        "EFFECT",
        "PHASE",
        "CIS_READS",
        "PHASE_NOTE",
    ];
    assert_eq!(
        first.map(|c| cell(0, c)),
        [
            "TGA",
            "stop_gained",
            "cis",
            ".",
            "each is on another copy than a third SNV of this codon, so they share one"
        ]
    );
    let second = ["EFFECT", "PHASE", "TRANS_READS"];
    assert_eq!(second.map(|c| cell(1, c)), ["as_alone", "trans", "9"]);
}
