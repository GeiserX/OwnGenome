//! Step 31's same-codon table in the summary: the codons that read
//! differently on one copy, the ones a report must not miss first, and the
//! common ones only counted.

#[path = "port_tests_summary_support/port_tests_summary_fixtures.rs"]
#[allow(dead_code)]
mod fixtures;

use fixtures::{Sample, put_comphet};
use pycompat::json::{Value, dumps};

const TABLE: &str = "slivar/S_same_codon.tsv";

/// GENE, EFFECT, COPIES, PHASE, FREQ_TIER
type Row<'a> = [&'a str; 5];

const ROWS: [Row; 7] = [
    ["GA", "other_amino_acid", "one", "cis", "rare"],
    ["GB", "stop_gained", ".", "unknown", "unknown"],
    ["GC", "stop_gained", "one", "cis", "rare"],
    ["GD", "stop_removed", "every", "cis", "common"],
    ["GE", "as_alone", "one", "cis", "rare"],
    // In trans VEP's annotation stands.
    ["GF", "as_alone", ".", "trans", "rare"],
    ["BRCA2", "stop_removed", "one", "cis", "rare"],
];

const HEADER: &str = "GENE\tTRANSCRIPT\tTRANSCRIPT_SET\tPROTEIN_POSITION\tVARIANTS\tGENOTYPES\tCODON_REF\tPROTEIN_ALONE\tCODON_TOGETHER\tPROTEIN_TOGETHER\tEFFECT\tCOPIES\tPHASE\tCIS_READS\tTRANS_READS\tPHASE_NOTE\tLOWEST_AF\tFREQ_TIER\tPGP_READ_PHASE_V2\n";

/// The first base of a codon in no gene of the ACMG list.
const PLACE: &str = "chr1:5";

/// The reference codon, its two SNVs (base of the codon, ALT, the amino acid it
/// gives alone), and the codon and amino acid they give together. The strand is
/// the forward one.
type Codon = (
    &'static str,
    [(usize, char, &'static str); 2],
    &'static str,
    &'static str,
);

fn codon(effect: &str) -> Codon {
    match effect {
        "stop_gained" => ("CGT", [(0, 'T', "Cys"), (2, 'A', "=")], "TGA", "Ter"),
        "stop_lost" => ("TAA", [(1, 'G', "="), (2, 'G', "=")], "TGG", "Trp"),
        "stop_removed" => ("CGA", [(0, 'T', "Ter"), (2, 'G', "=")], "TGG", "Trp"),
        "other_amino_acid" => ("GCT", [(0, 'A', "Thr"), (1, 'A', "Asp")], "AAT", "Asn"),
        "as_alone" => ("GCT", [(0, 'A', "Thr"), (2, 'C', "=")], "ACC", "Thr"),
        other => panic!("{other}"),
    }
}

fn three(codon: &str) -> &'static str {
    match codon {
        "CGT" | "CGA" => "Arg",
        "TAA" => "Ter",
        "GCT" => "Ala",
        other => panic!("{other}"),
    }
}

/// A row for `sample` on the codon `at` of a transcript, its first base at
/// `place`.
fn line(sample: &str, at: usize, place: &str, row: &Row) -> String {
    let [gene, effect, copies, phase, tier] = row;
    let (contig, start) = place.split_once(':').unwrap();
    let start: usize = start.parse().unwrap();
    let (was, snvs, together, protein) = codon(effect);
    let from = three(was);
    let each = |f: &dyn Fn(&(usize, char, &str)) -> String| snvs.each_ref().map(f).join(" + ");
    let variants = each(&|(i, alt, _)| format!("{contig}:{} {}>{alt}", start + i, &was[*i..=*i]));
    let alone = each(&|(.., to)| format!("p.{from}{at}{to}"));
    let (together, protein) = match *phase {
        "trans" => (".", ".".to_owned()),
        _ => (together, format!("p.{from}{at}{protein}")),
    };
    let gt = if *copies == "every" { "1/1" } else { "0/1" };
    let reads = match (*phase, *copies) {
        ("cis", "every") => ".\t.\thomozygous: on every copy",
        ("cis", _) => "9\t1\t9 of 10 reads or read pairs show the two variants on the same copy",
        ("trans", _) => {
            "0\t4\t4 of 4 reads or read pairs show the two variants on different copies"
        }
        _ => ".\t.\tno BAM",
    };
    let af = match *tier {
        "rare" => "0.001",
        "common" => "0.2",
        _ => ".",
    };
    format!(
        "{gene}\tENST1\tMANE\t{at}\t{variants}\t{gt} + {gt}\t{was}\t{alone}\t{together}\t{protein}\t{effect}\t{copies}\t{phase}\t{reads}\t{af}\t{tier}\t{sample}\n"
    )
}

/// The table of `sample`, each row another codon.
fn table(sample: &str, rows: &[Row]) -> String {
    let rows = rows.iter().enumerate();
    let rows = rows.map(|(i, r)| line(sample, i + 1, PLACE, r));
    HEADER.to_owned() + &rows.collect::<String>()
}

/// One SNV as VEP annotates it: gene, contig, position, REF, ALT, genotype,
/// place in the protein and `Codons`.
type Called<'a> = [&'a str; 8];

/// The table `og comphet codons` writes for these SNVs, without a BAM.
fn written(d: &Sample, snvs: &[Called]) -> String {
    let fields = "SYMBOL|Consequence|Feature|MANE_SELECT|Protein_position|Codons|MAX_AF";
    let mut vcf = format!(
        "##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"VEP. Format: {fields}\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
    );
    for [gene, contig, pos, r, a, gt, at, codons] in snvs {
        vcf += &format!(
            "{contig}\t{pos}\t.\t{r}\t{a}\t50\tPASS\tCSQ={gene}|missense_variant&stop_lost|ENST1|NM_1.1|{at}|{codons}|0.0001\tGT\t{gt}\n"
        );
    }
    d.put("in.vcf", vcf);
    let path = |name: &str| d.path(name).display().to_string();
    let args = [
        "--vcf",
        &path("in.vcf"),
        "--out",
        &path("out.tsv"),
        "--evidence-sample",
        "S",
        "--skip",
        "no BAM",
    ]
    .map(str::to_owned);
    let mut err = Vec::new();
    assert_eq!(og_bam::codon::cli(&args, &mut Vec::new(), &mut err), 0);
    assert!(err.is_empty(), "{}", String::from_utf8_lossy(&err));
    std::fs::read_to_string(d.path("out.tsv")).unwrap()
}

/// The slivar data with `text` as the same-codon table.
fn with(name: &str, text: &str) -> Value {
    let d = Sample::new(name, "S");
    put_comphet(&d, false);
    d.put(TABLE, text);
    slivar(&d)
}

fn slivar(d: &Sample) -> Value {
    get(&get(&get(&d.collect(), "sections"), "slivar"), "data")
}

fn get(v: &Value, key: &str) -> Value {
    match v {
        Value::Object(m) => m.get(key).unwrap_or_else(|| panic!("no {key}")).clone(),
        _ => panic!("no object at {key}"),
    }
}

fn json(v: &Value) -> String {
    dumps(v, &Default::default()).unwrap()
}

/// The genes shown, each with its phase, in order.
fn shown(v: &Value) -> Vec<(String, String)> {
    let Value::Array(rows) = get(v, "same_codon_shown") else {
        panic!("no list")
    };
    let text = |r: &Value, k| match get(r, k) {
        Value::Str(s) => s,
        other => panic!("{other:?}"),
    };
    rows.iter()
        .map(|r| (text(r, "gene"), text(r, "phase")))
        .collect()
}

#[test]
fn both_report_layouts_read_the_table() {
    for nextflow in [false, true] {
        let d = Sample::new(if nextflow { "codon-nf" } else { "codon-bash" }, "S");
        put_comphet(&d, nextflow);
        d.put(TABLE, table("S", &ROWS));
        let got = slivar(&d);
        assert_eq!(
            json(&get(&got, "same_codon")),
            r#"{"codons": 7, "changed": 4, "changed_if_cis": 1}"#
        );
        assert_eq!(json(&get(&got, "same_codon_common")), "1");
        assert_eq!(json(&get(&got, "same_codon_more")), "0");
        // The proven ones before the unknown one, and stops first in each.
        let want = [
            ("GC", "cis"),
            ("BRCA2", "cis"),
            ("GA", "cis"),
            ("GB", "unknown"),
        ];
        assert_eq!(shown(&got), want.map(|(g, p)| (g.to_owned(), p.to_owned())));
        // Only a gene of the ACMG list is marked.
        assert_eq!(json(&got).matches("\"acmg_sf\": true").count(), 1);
    }
}

#[test]
fn a_run_without_the_table_has_none_of_the_keys() {
    let d = Sample::new("codon-old", "S");
    put_comphet(&d, false);
    assert!(!json(&slivar(&d)).contains("same_codon"));
}

/// Why the table says nothing; it then adds no other key.
fn unavailable(v: &Value) -> String {
    let text = json(v);
    assert_eq!(text.matches("same_codon").count(), 1, "{text}");
    match get(&get(v, "same_codon"), "unavailable") {
        Value::Str(why) => why,
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_rows_of_another_sample_are_never_this_ones() {
    let got = with("codon-other", &table("OTHER", &ROWS[2..3]));
    assert_eq!(unavailable(&got), "the table is of another sample");
    let text = json(&got);
    assert!(
        !text.contains("GC") && !text.contains("p.Arg1Ter"),
        "{text}"
    );
    // Beside rows of its own, they are left out.
    let both = table("S", &ROWS[..1]) + &line("OTHER", 9, PLACE, &ROWS[2]);
    let got = with("codon-both", &both);
    assert_eq!(shown(&got), [("GA".to_owned(), "cis".to_owned())]);
    assert_eq!(
        json(&get(&got, "same_codon")),
        r#"{"codons": 1, "changed": 1, "changed_if_cis": 0}"#
    );
}

/// A table that does not name its sample as og does can be of anybody, so not
/// even its unphased changes are shown.
#[test]
fn a_table_that_does_not_name_its_sample_is_damaged() {
    for (i, column) in ["PGP_READ_PHASX_V2", "PGP_READ_PHASE_V1", "SAMPLE", ""]
        .iter()
        .enumerate()
    {
        for sample in ["OTHER", "S"] {
            let text = table(sample, &ROWS[2..3]).replace("PGP_READ_PHASE_V2", column);
            let got = with(&format!("codon-column{i}{sample}"), &text);
            assert_eq!(
                unavailable(&got),
                "damaged table: not the columns og writes"
            );
            let all = json(&got);
            assert!(
                !all.contains("p.Arg1Ter") && !all.contains("chr1:5 C>T"),
                "{column} {sample}"
            );
        }
    }
    let none = table("S", &ROWS[2..3])
        .replace("\tPGP_READ_PHASE_V2\n", "\n")
        .replace("\tS\n", "\n");
    assert!(unavailable(&with("codon-nosample", &none)).starts_with("damaged table: "));
}

/// No table to make is not the same as no codon to list.
#[test]
fn an_unavailable_table_is_not_an_empty_one() {
    let why = "no Codons in the CSQ";
    let marker = og_bam::codon::UNAVAILABLE;
    let got = with("codon-none", &format!("{marker}{why}\n{HEADER}"));
    assert_eq!(unavailable(&got), why);
    let got = with("codon-empty", HEADER);
    assert_eq!(
        json(&get(&got, "same_codon")),
        r#"{"codons": 0, "changed": 0, "changed_if_cis": 0}"#
    );
}

/// The reason is og's own, word for word, over a header and no row: a damaged
/// file must not put its text, or a withheld gene, in the report.
#[test]
fn only_a_reason_og_gives_is_repeated() {
    let marker = og_bam::codon::UNAVAILABLE;
    for (i, why) in [
        "no CSQ annotation",
        "no Codons, Protein_position in the CSQ",
        "no Codons, Protein_position, Feature, Consequence in the CSQ",
    ]
    .iter()
    .enumerate()
    {
        let got = with(
            &format!("codon-why{i}"),
            &format!("{marker}{why}\n{HEADER}"),
        );
        assert_eq!(unavailable(&got), *why);
    }
    let rows = table("S", &ROWS[2..3]);
    let secret = "ATP7B chr13:51950000 C>T";
    let known = "no Codons in the CSQ";
    for (i, text) in [
        format!("{marker}{secret}\n{HEADER}"),
        format!("{marker}{secret}\n{rows}"),
        format!("{marker}no {secret} in the CSQ\n{HEADER}"),
        format!("{marker}{known} {secret}\n{HEADER}"),
        format!("{marker}no Codons, Codons in the CSQ\n{HEADER}"),
        format!("{marker}no  in the CSQ\n{HEADER}"),
        format!("{marker}\n{HEADER}"),
        // A known reason, but not the file og writes with it.
        format!("{marker}{known}\n{rows}"),
        format!("{marker}{known}\n{secret}\n"),
        format!("{marker}{known}\n"),
        format!("{marker}{known}\n{marker}{known}\n{HEADER}"),
    ]
    .iter()
    .enumerate()
    {
        for hide in [false, true] {
            let d = Sample::new(&format!("codon-reason{i}{hide}"), "S");
            put_comphet(&d, false);
            d.put(TABLE, text);
            if hide {
                d.put(og_summary::secondary_findings::PREFERENCE, "false\n");
            }
            let got = slivar(&d);
            let why = unavailable(&got);
            assert!(why.starts_with("damaged table: "), "case {i}: {why}");
            let all = json(&d.collect());
            assert!(
                !all.contains("51950000") && !all.contains("p.Arg1Ter"),
                "case {i}"
            );
        }
    }
}

/// The table with another `cell` in a column of its rows.
fn changed(table: &str, column: &str, cell: &str) -> String {
    let i = HEADER.trim_end().split('\t').position(|c| c == column);
    let row = |l: &str| {
        let mut cells: Vec<&str> = l.split('\t').collect();
        cells[i.unwrap()] = cell;
        cells.join("\t") + "\n"
    };
    HEADER.to_owned() + &table.lines().skip(1).map(row).collect::<String>()
}

/// A cell og does not write in the row of GC: a proven stop gained by
/// `chr1:5 C>T + chr1:7 T>A` in `CGT`, with 9 of 10 reads.
const CELLS: [(&str, &str); 79] = [
    // A name with a second name or a position in it.
    ("GENE", ""),
    ("GENE", "."),
    ("GENE", "-"),
    ("GENE", "GENEX/ATP7B/chr13:51950000"),
    ("GENE", "GC chr13:51950000 C>T"),
    ("GENE", "GC|ATP7B"),
    ("GENE", "G\u{e9}"),
    ("TRANSCRIPT", ""),
    ("TRANSCRIPT", "."),
    ("TRANSCRIPT", "-"),
    ("TRANSCRIPT", "ENST1|ATP7B|chr13:51950000"),
    ("TRANSCRIPT", "ENST1 chr13:51950000"),
    ("TRANSCRIPT_SET", "."),
    ("TRANSCRIPT_SET", "mane"),
    ("TRANSCRIPT_SET", "ATP7B"),
    // Another place than the protein changes say.
    ("PROTEIN_POSITION", "2"),
    ("PROTEIN_POSITION", "01"),
    // Not one genotype with the ALT for each SNV.
    ("GENOTYPES", "not-a-GT"),
    ("GENOTYPES", "."),
    ("GENOTYPES", "0/1"),
    ("GENOTYPES", "0/1 + 0/1 + 0/1"),
    ("GENOTYPES", "0/1 + 0/0"),
    ("GENOTYPES", "0/1 + ./."),
    ("GENOTYPES", "0/1 + 0/01"),
    // An allele that a record with one ALT does not have.
    ("GENOTYPES", "0/1 + 1/99"),
    ("GENOTYPES", "1/99 + 0/1"),
    ("GENOTYPES", "0/1 + 1/2"),
    ("GENOTYPES", "0/1 + /1"),
    ("GENOTYPES", "0/1+0/1"),
    // The reads phase two heterozygous SNVs only.
    ("GENOTYPES", "0/1 + 1/1"),
    // Not the codon of the SNVs and the protein changes.
    ("CODON_REF", "nonsense"),
    ("CODON_REF", "."),
    ("CODON_REF", "cgt"),
    ("CODON_REF", "CG"),
    ("CODON_REF", "CGN"),
    ("CODON_REF", "CAT"),
    ("CODON_REF", "GGT"),
    ("CODON_TOGETHER", "nonsense"),
    ("CODON_TOGETHER", "."),
    ("CODON_TOGETHER", "tga"),
    ("CODON_TOGETHER", "TAA"),
    // Not the protein changes of these codons.
    ("PROTEIN_ALONE", "p.Arg1Cys"),
    ("PROTEIN_ALONE", "p.Arg1= + p.Arg1Cys"),
    ("PROTEIN_ALONE", "p.Arg1Cys + p.Arg1Arg"),
    ("PROTEIN_ALONE", "p.Arg1Cys + p.Zzz1="),
    ("PROTEIN_ALONE", "chr13:51950000 + p.Arg1="),
    ("PROTEIN_TOGETHER", "."),
    ("PROTEIN_TOGETHER", "p.Zzz1Qqq"),
    ("PROTEIN_TOGETHER", "p.Arg1Trp"),
    ("PROTEIN_TOGETHER", "p.Arg2Ter"),
    ("PROTEIN_TOGETHER", "p.Arg1*"),
    ("PROTEIN_TOGETHER", "chr13:51950000"),
    ("EFFECT", "stop"),
    ("EFFECT", "stop_lost"),
    ("EFFECT", "other_amino_acid"),
    ("COPIES", "."),
    ("COPIES", "every"),
    ("COPIES", "two"),
    ("PHASE", "CIS"),
    ("PHASE", "trans"),
    ("PHASE", "unknown"),
    // Not counts that give this phase and this note.
    ("CIS_READS", "none"),
    ("CIS_READS", "."),
    ("CIS_READS", "09"),
    ("CIS_READS", "+9"),
    ("CIS_READS", "9.0"),
    ("CIS_READS", "8"),
    ("TRANS_READS", "none"),
    ("TRANS_READS", "."),
    ("TRANS_READS", "9"),
    ("PHASE_NOTE", ""),
    ("PHASE_NOTE", "ATP7B chr13:51950000"),
    // Not a share in the tier.
    ("LOWEST_AF", "."),
    ("LOWEST_AF", "nan"),
    ("LOWEST_AF", "-0"),
    ("LOWEST_AF", "0.0010"),
    ("LOWEST_AF", "0.01"),
    ("FREQ_TIER", "common"),
    ("PGP_READ_PHASE_V2", ""),
];

#[test]
fn a_damaged_table_gives_no_finding() {
    let good = table("S", &ROWS[2..3]);
    assert_eq!(shown(&with("codon-good", &good)).len(), 1);
    let cut = |n: usize| -> String {
        let cells = |l: &str| l.split('\t').take(n).collect::<Vec<_>>().join("\t") + "\n";
        good.lines().map(cells).collect()
    };
    for (i, text) in [
        String::new(),
        "broken\nmalformed\n".to_owned(),
        cut(4),
        good.replace("GENE\t", "SYMBOL\t"),
        good.replace("GENE\t", "GENE\tGENE\t"),
        // A row that is cut, or has a cell too many.
        good.trim_end().rsplit_once('\t').unwrap().0.to_owned(),
        good.replace("\tS\n", "\tS\tS\n"),
        good.replace("\tcis\t", "\tCIS\t"),
        good.replace("\tcis\t", "\ttrans\t"),
        good.replace("\tone\t", "\t.\t"),
        good.replace("stop_gained", "stop"),
        good.replace("\t1\tchr1", "\t0\tchr1"),
        good.replace("\t1\tchr1", "\t+1\tchr1"),
        good.replace("\tFREQ_TIER", "\tPGP_READ_PHASE_V2"),
        good.replace("\tFREQ_TIER", "\tFREQ_TIER\tNEW"),
        // Not one contig, colon and number, or not one contig for all.
        good.replace("chr1:5 C>T", "chr1:5"),
        good.replace("chr1:5 C>T + ", ""),
        good.replace("chr1:", "chr1::"),
        good.replace("chr1:", ":"),
        good.replace("chr1:5", "chr1:+5"),
        good.replace("chr1:5", "chr1:05"),
        good.replace("chr1:5", "chr1:0"),
        good.replace("chr1:5", "chr1 :5"),
        good.replace("chr1:5", "chr1:5:5"),
        good.replace("chr1:5", "chr1:99999999999999999999"),
        good.replace("chr1:7", "chr2:7"),
        // Not two SNVs of two bases, in the order of a strand.
        good.replace("chr1:7 T>A", "chr1:5 C>T"),
        good.replace("chr1:7 T>A", "chr1:5 C>A"),
        good.replace("chr1:7 T>A", "chr1:7 T>T"),
        good.replace("chr1:7 T>A", "chr1:7 T>AA"),
        good.replace("chr1:7 T>A", "chr1:7 T>A + chr1:8 A>C"),
        good.replace("chr1:7 T>A", "chr1:4 T>A"),
    ]
    .into_iter()
    .chain(
        CELLS
            .iter()
            .map(|(column, cell)| changed(&good, column, cell)),
    )
    .enumerate()
    {
        assert_ne!(text, good, "case {i}");
        let got = with(&format!("codon-bad{i}"), &text);
        let why = unavailable(&got);
        assert!(
            why.starts_with("damaged table: "),
            "case {i}: {why}\n{text}"
        );
        let all = json(&got);
        assert!(
            !all.contains("p.Arg1Ter") && !all.contains("51950000"),
            "case {i}"
        );
    }
}

/// The rows og writes for SNVs that are in no codon together: two changes of
/// one base, and genotypes no two copies can hold.
#[test]
fn a_row_without_a_shared_codon_can_name_one_base_twice() {
    let d = Sample::new("codon-one-base", "S");
    put_comphet(&d, false);
    let c = |pos, alt, gt, at, codons| ["GA", "chr1", pos, "C", alt, gt, at, codons];
    let text = written(
        &d,
        &[
            c("5", "T", "0/1", "1", "Cgt/Tgt"),
            c("5", "A", "0/1", "1", "Cgt/Agt"),
            c("8", "T", "0/1", "2", "Ccc/Tcc"),
            c("8", "A", "0/1", "2", "Ccc/Acc"),
            c("8", "G", "0/1", "2", "Ccc/Gcc"),
            c("9", "A", "0/1", "2", "cCc/cAc"),
        ],
    );
    assert_eq!(text.lines().count(), 3, "{text}");
    d.put(TABLE, &text);
    assert_eq!(
        json(&get(&slivar(&d), "same_codon")),
        r#"{"codons": 2, "changed": 0, "changed_if_cis": 0}"#
    );
    // Not the same change twice, nor two bases at one position; not in cis,
    // and not two changes of one base and nothing known of their phase.
    let first = text.lines().take(2).map(|l| l.to_owned() + "\n");
    let first: String = first.collect();
    for (from, to) in [
        ("chr1:5 C>A", "chr1:5 C>T"),
        ("chr1:5 C>A", "chr1:5 G>A"),
        ("\t.\ttrans\t", "\tone\tcis\t"),
        ("\ttrans\t", "\tunknown\t"),
        ("0/1 + 0/1", "0/1 + 1/1"),
        ("as_alone", "stop_gained"),
        ("\t.\t.\tas_alone", "\tAGT\tp.Arg1Ser\tas_alone"),
    ] {
        let bad = first.replace(from, to);
        assert_ne!(bad, first, "{from}");
        d.put(TABLE, &bad);
        let why = unavailable(&slivar(&d));
        assert!(why.starts_with("damaged table: "), "{to}: {why}");
    }
}

/// `as_alone` hides a change, so only a start codon can have it whatever its
/// codon reads.
#[test]
fn an_effect_the_codon_does_not_give_is_damage() {
    let hidden = |at| line("S", at, PLACE, &ROWS[2]).replace("stop_gained", "as_alone");
    let got = with("codon-start", &(HEADER.to_owned() + &hidden(1)));
    assert_eq!(shown(&got), []);
    let got = with("codon-as-alone", &(HEADER.to_owned() + &hidden(2)));
    assert!(unavailable(&got).starts_with("damaged table: "));
}

/// Every row og writes is read: each codon with each two or three of its SNVs,
/// on both strands, in genotypes of one, two and three copies.
#[test]
fn every_row_og_writes_is_read() {
    let d = Sample::new("codon-all", "S");
    put_comphet(&d, false);
    let gts = ["0/1", "1/1", "0|1", "1|0", "1", "1/.", "0/0/1"];
    let mut calls: Vec<[String; 8]> = Vec::new();
    let mut n = 0;
    for codon in 0..64 {
        let was: Vec<usize> = (0..3).map(|i| codon >> (2 * i) & 3).collect();
        for set in [0b011, 0b101, 0b110, 0b111] {
            for forward in [true, false] {
                n += 1;
                let mut bases: Vec<usize> = (0..3).filter(|i| set >> i & 1 == 1).collect();
                if !forward {
                    bases.reverse();
                }
                for (k, &i) in bases.iter().enumerate() {
                    let new = (was[i] + 1 + (n + k) % 3) % 4;
                    let letters = |at: usize, base: usize| -> String {
                        let base = |j: usize| if j == at { base } else { was[j] };
                        let text = (0..3).map(|j| {
                            let b = b"ACGT"[base(j)] as char;
                            if j == at { b } else { b.to_ascii_lowercase() }
                        });
                        text.collect()
                    };
                    // The complement of A, C, G, T is the same list reversed.
                    let on =
                        |b: usize| (b"ACGT"[if forward { b } else { 3 - b }] as char).to_string();
                    calls.push([
                        format!("G{n}"),
                        "chr2".to_owned(),
                        (10 * n + k).to_string(),
                        on(was[i]),
                        on(new),
                        gts[(n * 5 + k * n) % gts.len()].to_owned(),
                        n.to_string(),
                        format!("{}/{}", letters(i, was[i]), letters(i, new)),
                    ]);
                }
            }
        }
    }
    let calls: Vec<Called> = calls
        .iter()
        .map(|c| c.each_ref().map(String::as_str))
        .collect();
    let text = written(&d, &calls);
    let rows = text.lines().skip(1);
    let codons: std::collections::BTreeSet<&str> =
        rows.filter_map(|l| l.split('\t').next()).collect();
    assert_eq!(codons.len(), n);
    d.put(TABLE, &text);
    let got = get(&slivar(&d), "same_codon");
    assert_eq!(json(&get(&got, "codons")), n.to_string());
    // And with counts of reads for each pair, which can contradict each other.
    let counts = [(0, 0), (1, 0), (9, 1), (0, 4), (3, 3), (12, 0), (1, 9)];
    let input = std::fs::File::open(d.path("in.vcf")).unwrap();
    let scan = og_vcf::codon::scan(std::io::BufReader::new(input));
    let scan = scan.unwrap().unwrap();
    for shift in 0..counts.len() {
        let verdicts = og_bam::codon::pairs(&scan).into_iter().enumerate();
        let verdicts = verdicts.map(|(i, (gene, v1, v2))| {
            let (cis, trans) = counts[(i + i / 7 + shift) % counts.len()];
            let (phase, note) = og_bam::comphet::verdict(cis, trans);
            og_bam::comphet::Row {
                gene,
                v1,
                v2,
                phase,
                counts: Some((cis, trans)),
                note,
            }
        });
        let rows = og_bam::codon::rows(&scan, verdicts.collect());
        let rows = rows.iter().map(|r| r.join("\t") + "\tS\n");
        d.put(TABLE, HEADER.to_owned() + &rows.collect::<String>());
        let got = get(&slivar(&d), "same_codon");
        assert_eq!(json(&get(&got, "codons")), n.to_string());
    }
}

/// One transcript and position on two contigs is two codons, as listed.
#[test]
fn a_codon_is_counted_on_each_contig() {
    let other = PLACE.replace("chr1:", "chr2:");
    let text = table("S", &ROWS[2..3]) + &line("S", 1, &other, &ROWS[2]);
    let got = with("codon-contigs", &text);
    assert_eq!(
        json(&get(&got, "same_codon")),
        r#"{"codons": 2, "changed": 2, "changed_if_cis": 0}"#
    );
    assert_eq!(shown(&got).len(), 2);
}

/// A row that reads two of the three SNVs of a codon says that there is one
/// more, so the report can word its condition.
#[test]
fn a_row_of_some_of_the_changes_says_how_many_are_left_out() {
    let d = Sample::new("codon-some", "S");
    put_comphet(&d, false);
    let c = |pos, r, a, at, codons| ["GA", "chr1", pos, r, a, "0/1", at, codons];
    let text = written(
        &d,
        &[
            c("5", "C", "T", "7", "Cca/Tca"),
            c("6", "C", "A", "7", "cCa/cAa"),
            c("7", "A", "C", "7", "ccA/ccC"),
            c("8", "C", "T", "8", "Cgt/Tgt"),
            c("10", "T", "A", "8", "cgT/cgA"),
        ],
    );
    d.put(TABLE, text);
    let Value::Array(rows) = get(&slivar(&d), "same_codon_shown") else {
        panic!("no list")
    };
    let more = |r: &Value| json(r).contains(r#""other_changes": 1"#);
    let got = rows.iter().map(|r| (json(&get(r, "protein")), more(r)));
    let mut got: Vec<_> = got.collect();
    got.sort();
    let want = [
        ("p.Arg8Ter", false),
        ("p.Pro7His", true),
        ("p.Pro7Ter", true),
        ("p.Pro7Tyr", false),
    ];
    assert_eq!(got, want.map(|(p, more)| (format!("\"{p}\""), more)));
    assert_eq!(
        json(&Value::Array(rows)).matches("other_changes").count(),
        2
    );
}

/// Each change being common alone does not make the codon with both common.
#[test]
fn a_stop_gained_or_lost_is_listed_whatever_its_frequency() {
    let row = |effect| ["GX", effect, "one", "cis", "common"];
    for (effect, listed) in [
        ("stop_gained", 1),
        ("stop_lost", 1),
        ("stop_removed", 0),
        ("other_amino_acid", 0),
    ] {
        let got = with(&format!("codon-{effect}"), &table("S", &[row(effect)]));
        assert_eq!(shown(&got).len(), listed, "{effect}");
        let left = (1 - listed).to_string();
        assert_eq!(json(&get(&got, "same_codon_common")), left, "{effect}");
    }
    // Nor does the limit cut one: 22 proven changes come before it.
    let mut rows = vec![ROWS[0]; 22];
    rows.push(ROWS[1]);
    let got = with("codon-late-stop", &table("S", &rows));
    let last = shown(&got).pop().unwrap();
    assert_eq!(last, ("GB".to_owned(), "unknown".to_owned()));
    assert_eq!(json(&get(&got, "same_codon_more")), "2");
}

/// A codon is counted once, however many ways there are to read it.
#[test]
fn a_codon_with_several_readings_is_one_codon() {
    let open = ["GA", "stop_gained", ".", "unknown", "rare"];
    let rows = |at: [usize; 4]| {
        let rows = at.map(|n| line("S", n, PLACE, &open));
        HEADER.to_owned() + &rows.concat()
    };
    let got = with("codon-ways", &rows([7, 7, 7, 8]));
    assert_eq!(
        json(&get(&got, "same_codon")),
        r#"{"codons": 2, "changed": 0, "changed_if_cis": 2}"#
    );
    assert_eq!(shown(&got).len(), 4);
    // One that is certain on one copy is not counted as possible too.
    let mut certain = ROWS[2];
    certain[0] = "GA";
    let certain = line("S", 7, PLACE, &certain);
    let got = with("codon-certain", &(rows([7, 7, 7, 8]) + &certain));
    assert_eq!(
        json(&get(&got, "same_codon")),
        r#"{"codons": 2, "changed": 1, "changed_if_cis": 1}"#
    );
}

/// The first six cells of a row are the ones a short view keeps.
#[test]
fn the_phase_stands_right_after_the_effect() {
    let got = with("codon-order", &table("S", &ROWS[1..2]));
    assert!(
        json(&got).contains(r#""effect": "stop_gained", "phase": "unknown""#),
        "{}",
        json(&got)
    );
}

#[test]
fn rows_past_the_limit_are_counted() {
    let d = Sample::new("codon-many", "S");
    put_comphet(&d, false);
    d.put(TABLE, table("S", &[ROWS[0]; 23]));
    let got = slivar(&d);
    assert_eq!(
        (shown(&got).len(), json(&get(&got, "same_codon_more"))),
        (20, "3".to_owned())
    );
}

#[test]
fn opting_out_of_secondary_findings_hides_the_listed_genes() {
    let d = Sample::new("codon-optout", "S");
    put_comphet(&d, false);
    let mut rows = ROWS.to_vec();
    rows.push(["ATP7B", "stop_gained", "one", "cis", "rare"]);
    d.put(TABLE, table("S", &rows));
    let count = |changed: u8, codons: u8| {
        format!(r#"{{"codons": {codons}, "changed": {changed}, "changed_if_cis": 1}}"#)
    };
    let got = slivar(&d);
    assert!(json(&got).contains("ATP7B"));
    assert_eq!(json(&get(&got, "same_codon")), count(5, 8));
    d.put(og_summary::secondary_findings::PREFERENCE, "false\n");
    let got = slivar(&d);
    // BRCA2 is a primary cancer gene too, so its row stays, without the mark.
    assert!(!json(&got).contains("ATP7B") && !json(&got).contains("acmg_sf"));
    assert!(json(&got).contains("BRCA2"));
    assert_eq!(json(&get(&got, "same_codon")), count(4, 7));
}

/// A gene that overlaps a listed one holds the same variants, so its row would
/// show the withheld codon under another name.
#[test]
fn opting_out_hides_the_codon_of_an_overlapping_gene_too() {
    let d = Sample::new("codon-overlap", "S");
    put_comphet(&d, false);
    let stop = |gene| [gene, "stop_gained", "one", "cis", "rare"];
    // Inside ATP7B, and past its end.
    let inside = "chr13:51950000";
    let edge = "chr13:59999997";
    let text = HEADER.to_owned()
        + &line("S", 1, inside, &stop("ATP7B"))
        + &line("S", 2, inside, &stop("GENEX"))
        + &line("S", 3, &inside.replace("chr13", "13"), &stop("GENEY"))
        + &line("S", 4, edge, &stop("GENEZ"));
    d.put(TABLE, text);
    assert_eq!(shown(&slivar(&d)).len(), 4);
    d.put(og_summary::secondary_findings::PREFERENCE, "false\n");
    let got = slivar(&d);
    assert_eq!(shown(&got), [("GENEZ".to_owned(), "cis".to_owned())]);
    assert_eq!(
        json(&get(&got, "same_codon")),
        r#"{"codons": 1, "changed": 1, "changed_if_cis": 0}"#
    );
    assert!(!json(&got).contains("51950000"));
    // On another contig nobody can tell which genes hold the position.
    d.put(
        TABLE,
        HEADER.to_owned()
            + &line(
                "S",
                1,
                &inside.replace("chr13", "chr13_x_alt"),
                &stop("GENEX"),
            )
            + &line("S", 2, &edge.replace("chr13", "chrX"), &stop("GENEZ")),
    );
    assert_eq!(shown(&slivar(&d)), [("GENEZ".to_owned(), "cis".to_owned())]);
    // A place that is not one hides no codon by its position: damaged.
    for bad in ["chr13::", "chr13:+", "chr13:0", "chr13 :"] {
        let row = line("S", 2, inside, &stop("GENEX")).replace("chr13:", bad);
        d.put(TABLE, HEADER.to_owned() + &row);
        let got = slivar(&d);
        assert!(unavailable(&got).starts_with("damaged table: "), "{bad}");
        assert!(!json(&got).contains("51950000"), "{bad}");
    }
    // A damaged table cannot be filtered, so it shows nothing.
    d.put(
        TABLE,
        table("S", &[stop("ATP7B")]).replace("GENE\t", "NAME\t"),
    );
    assert!(!json(&slivar(&d)).contains("ATP7B"));
}

/// A codon can lie on both sides of the end of a listed gene. A row of the
/// changes outside, or the count of the others, would tell of the one inside.
#[test]
fn opting_out_hides_every_row_of_a_codon_that_reaches_into_a_listed_gene() {
    // ATP7B starts at chr13:51930436, the third base of codon 141.
    for (case, gts) in [["0/1", "0/1", "0/1"], ["1/1", "1/1", "0/1"]]
        .iter()
        .enumerate()
    {
        let d = Sample::new(&format!("codon-edge{case}"), "S");
        put_comphet(&d, false);
        let c = |pos, r, a, gt, at, codons| ["GENEX", "chr13", pos, r, a, gt, at, codons];
        let text = written(
            &d,
            &[
                c("51930431", "C", "T", "0/1", "140", "Cgt/Tgt"),
                c("51930433", "T", "A", "0/1", "140", "cgT/cgA"),
                c("51930434", "C", "T", gts[0], "141", "Cca/Tca"),
                c("51930435", "C", "A", gts[1], "141", "cCa/cAa"),
                c("51930436", "A", "C", gts[2], "141", "ccA/ccC"),
            ],
        );
        // One row names only changes outside of the gene.
        let outside = |l: &&str| l.contains("p.Pro141Ter") && !l.contains("51930436");
        assert_eq!(text.lines().filter(outside).count(), 1, "{text}");
        d.put(TABLE, &text);
        let all = json(&slivar(&d));
        assert!(all.contains("p.Pro141Ter") && all.contains("other_changes"));
        d.put(og_summary::secondary_findings::PREFERENCE, "false\n");
        let got = slivar(&d);
        // The codon beside it stays.
        assert_eq!(shown(&got), [("GENEX".to_owned(), "unknown".to_owned())]);
        assert_eq!(
            json(&get(&got, "same_codon")),
            r#"{"codons": 1, "changed": 0, "changed_if_cis": 1}"#
        );
        let all = json(&d.collect());
        assert!(all.contains("p.Arg140Ter"), "{all}");
        for hint in ["141", "51930434", "51930435", "51930436", "other_changes"] {
            assert!(!all.contains(hint), "{hint}: {all}");
        }
    }
}

/// Two rows of one codon can write its contig in two ways. They are still of
/// one codon, so both are withheld.
#[test]
fn opting_out_hides_a_codon_whatever_its_contig_is_called() {
    let d = Sample::new("codon-contig-names", "S");
    put_comphet(&d, false);
    let c = |pos, r, a, codons| ["GENEX", "chr13", pos, r, a, "0/1", "141", codons];
    let text = written(
        &d,
        &[
            c("51930434", "C", "T", "Cca/Tca"),
            c("51930435", "C", "A", "cCa/cAa"),
            c("51930436", "A", "C", "ccA/ccC"),
        ],
    );
    d.put(og_summary::secondary_findings::PREFERENCE, "false\n");
    for contig in ["chr13:", "13:", "CHR13:", "chR13:", "Chr13:"] {
        // Only the row that names no change inside of the gene.
        let row = |l: &str| match l.contains("51930436") {
            true => l.to_owned() + "\n",
            false => l.replace("chr13:", contig) + "\n",
        };
        d.put(TABLE, text.lines().map(row).collect::<String>());
        let got = slivar(&d);
        assert_eq!(
            json(&get(&got, "same_codon")),
            r#"{"codons": 0, "changed": 0, "changed_if_cis": 0}"#,
            "{contig}"
        );
        assert!(!json(&got).contains("5193043"), "{contig}");
    }
}

/// The mitochondrial code reads TGA as an amino acid, so og writes no codon of
/// that genome, and none is read, with secondary findings on or off.
#[test]
fn a_mitochondrial_codon_is_damage() {
    for (i, contig) in ["chrM", "MT", "M", "chrMT", "ChrM", "mt"]
        .iter()
        .enumerate()
    {
        let d = Sample::new(&format!("codon-mito{i}"), "S");
        put_comphet(&d, false);
        let row = line("S", 7, &format!("{contig}:5"), &ROWS[2]);
        d.put(TABLE, HEADER.to_owned() + &row);
        for hide in [false, true] {
            if hide {
                d.put(og_summary::secondary_findings::PREFERENCE, "false\n");
            }
            let got = slivar(&d);
            let why = unavailable(&got);
            assert!(why.starts_with("damaged table: "), "{contig}: {why}");
            assert!(!json(&got).contains("p.Arg7Ter"), "{contig}");
        }
    }
}
