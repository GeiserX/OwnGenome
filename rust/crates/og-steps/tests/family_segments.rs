//! `og family segments` (step 38's chromosome map) and the map in `og
//! family report`, on a synthetic three-generation family: two
//! grandparents, their son (the father), the mother and a grandchild.
//! Genotypes are drawn from known haplotypes, so the truth is known.
//! It replaces `tests/test_family_segments.py`.
//!
//! 1. trio (father and mother sequenced, the father's parents too): on
//!    chr1 the grandchild got the grandfather's copy up to a crossover
//!    planted at 20 Mb and the grandmother's after it. The map has those two
//!    paternal segments, each boundary within 50 kb of the crossover; three
//!    planted genotype errors inside the first segment stay inside it
//!    (discordant 3), not new segments; chr2 has no crossover, and its 10 Mb
//!    gap with no sites splits it into two segments from the grandmother;
//!    the mother's side, with no grandparents sequenced, is one stretch per
//!    block; a son's chrX comes from his mother only, outside the PARs;
//! 2. duo (the mother named, not sequenced): the paternal crossover is
//!    still found, and the maternal side is the copy that did not come from
//!    the father, over the same stretches;
//! 3. the DNA Painter CSV has DNA Painter's own header, a row per segment,
//!    chromosome names without `chr`, and the grandparent as Ancestor;
//! 4. the SVG is well-formed XML with a bar per segment;
//! 5. without `--par-bed` chrX is left out and the autosomes are mapped;
//! 6. `og family report` writes the files and a "Chromosome map" section in
//!    family_report.md that counts the crossover and says the DNA Painter CSV
//!    is GRCh38 while DNA Painter maps on build 37; a second run writes the
//!    same bytes.

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

const CROSSOVER: i64 = 20_000_000;
const STEP: i64 = 2_000;
const ERRORS: [i64; 3] = [5_000_000, 9_000_000, 13_000_000];

fn par_bed() -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../../assets/par_grch38.bed")
        .display()
        .to_string()
}

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("og-family-seg-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn family(args: &[&str]) -> u8 {
    let args: Vec<String> = args.iter().map(|s| (*s).to_owned()).collect();
    og_steps::family::cli(&args)
}

/// A small deterministic generator (xorshift64*), so the family is the
/// same on every run.
struct Rng(u64);

impl Rng {
    fn bit(&mut self) -> u8 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        u8::from(self.0.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 63 == 1)
    }
}

fn gt(a: u8, b: u8) -> String {
    format!("{}/{}", a.min(b), a.max(b))
}

fn members_tsv(path: &Path, mum_sequenced: bool) -> String {
    let rows = [
        ("kid", "male", "dad", "mum", ""),
        ("dad", "male", "gpa", "gma", "mum"),
        ("mum", "female", "", "", "dad"),
        ("gpa", "male", "", "", "gma"),
        ("gma", "female", "", "", "gpa"),
    ];
    let mut t = String::from("sample\tsex\tfather\tmother\tpartner\tin_pedigree\tsequenced\n");
    for (s, sex, fa, mo, pa) in rows {
        let seq = if s == "mum" && !mum_sequenced {
            "no"
        } else {
            "yes"
        };
        t += &format!("{s}\t{sex}\t{fa}\t{mo}\t{pa}\tyes\t{seq}\n");
    }
    fs::write(path, t).unwrap();
    path.display().to_string()
}

/// Sites on chr1 (a crossover in the father's meiosis at CROSSOVER, and
/// the three planted errors), chr2 (no crossover, a 10 Mb gap with no
/// sites) and chrX (a son's single X from his mother).
fn family_vcf(path: &Path) -> String {
    let samples = ["gpa", "gma", "dad", "mum", "kid"];
    let mut rng = Rng(38);
    let blocks: [(&str, &[(i64, i64)]); 3] = [
        ("chr1", &[(1_000_000, 41_000_000)]),
        ("chr2", &[(1_000_000, 11_000_000), (21_000_000, 31_000_000)]),
        ("chrX", &[(5_000_000, 15_000_000)]),
    ];
    let mut out = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chr2,length=242193529>\n##contig=<ID=chrX,length=156040895>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n\
         ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for s in samples {
        out += &format!("\t{s}");
    }
    out.push('\n');
    for (chrom, spans) in blocks {
        for &(lo, hi) in spans {
            let mut pos = lo;
            while pos < hi {
                let mut h = [0u8; 6];
                for x in &mut h {
                    *x = rng.bit();
                }
                let [mut gpa1, mut gpa2, mut gma1, mut gma2, mut mum1, mut mum2] = h;
                let planted = chrom == "chr1" && ERRORS.contains(&pos);
                if planted {
                    // a site that tells everything: the father 0/1 from gpa
                    // 0/0 and gma 1/1, the mother 0/0
                    (gpa1, gpa2, gma1, gma2, mum1, mum2) = (0, 0, 1, 1, 0, 0);
                }
                // the father carries gpa1 (from the grandfather) and gma1
                let g: [String; 5] = if chrom == "chrX" {
                    [
                        gpa1.to_string(),
                        gt(gma1, gma2),
                        gma1.to_string(),
                        gt(mum1, mum2),
                        mum1.to_string(),
                    ]
                } else {
                    let from_dad = if planted {
                        gma1 // a genotype error that looks like the other copy
                    } else if chrom == "chr1" && pos < CROSSOVER {
                        gpa1
                    } else {
                        gma1
                    };
                    [
                        gt(gpa1, gpa2),
                        gt(gma1, gma2),
                        gt(gpa1, gma1),
                        gt(mum1, mum2),
                        gt(from_dad, mum1),
                    ]
                };
                let cells: Vec<String> = g.iter().map(|g| format!("{g}:50:30")).collect();
                out += &format!(
                    "{chrom}\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t{}\n",
                    cells.join("\t")
                );
                pos += STEP;
            }
        }
    }
    fs::write(path, out).unwrap();
    path.display().to_string()
}

type Row = std::collections::HashMap<String, String>;

fn read_tsv(path: &Path) -> Vec<Row> {
    let text = fs::read_to_string(path).unwrap_or_default();
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap_or_default().split('\t').collect();
    lines
        .map(|l| {
            head.iter()
                .zip(l.split('\t'))
                .map(|(k, v)| ((*k).to_owned(), v.to_owned()))
                .collect()
        })
        .collect()
}

fn n(r: &Row, k: &str) -> i64 {
    r[k].parse().unwrap()
}

fn near(x: i64, target: i64) -> bool {
    (x - target).abs() <= 50_000
}

fn pick<'a>(rows: &'a [Row], side: &str, chrom: &str) -> Vec<&'a Row> {
    rows.iter()
        .filter(|r| r["side"] == side && r["chrom"] == chrom)
        .collect()
}

/// The tags of `xml` balance (each open tag has its close, in order) and
/// it has one root element; returns the `<rect class="seg"` bars.
fn svg_bars(xml: &str) -> Result<usize, String> {
    let mut stack: Vec<&str> = Vec::new();
    let mut roots = 0;
    let mut bars = 0;
    let mut rest = xml;
    while let Some(i) = rest.find('<') {
        let j = rest[i..].find('>').ok_or("a tag is not closed")? + i;
        let tag = &rest[i + 1..j];
        rest = &rest[j + 1..];
        if tag.starts_with('?') || tag.starts_with('!') {
            continue;
        }
        if let Some(name) = tag.strip_prefix('/') {
            let open = stack.pop().ok_or(format!("</{name}> closes nothing"))?;
            if open != name.trim() {
                return Err(format!("<{open}> closed by </{name}>"));
            }
            continue;
        }
        let name = tag.split([' ', '\n', '\t', '/']).next().unwrap_or_default();
        if stack.is_empty() {
            roots += 1;
        }
        if name == "rect" && tag.contains("class=\"seg\"") {
            bars += 1;
        }
        if !tag.ends_with('/') {
            stack.push(name);
        }
    }
    if !stack.is_empty() || roots != 1 {
        return Err(format!("unclosed {stack:?}, {roots} root elements"));
    }
    Ok(bars)
}

#[test]
fn the_svg_check_can_fail() {
    assert_eq!(svg_bars("<svg><rect class=\"seg\"/></svg>"), Ok(1));
    assert!(svg_bars("<svg><g></svg>").is_err());
    assert!(svg_bars("<svg/><svg/>").is_err());
}

/// A child whose pedigree sex is unknown has no non-PAR chrX mapped, as
/// `og family report` skips it: one X or two decides which parent passed
/// what on. The same son's X, written as a diploid 1/1 the way DeepVariant
/// writes a son's chrX, maps from his mother once he is declared male.
#[test]
fn a_child_of_unknown_sex_has_no_chr_x_mapped() {
    let d = scratch("unknown-sex");
    let vcf = family_vcf(&d.join("haploid.vcf"));
    // the son's chrX as DeepVariant writes it: 0/0 or 1/1
    let text: String = fs::read_to_string(&vcf)
        .unwrap()
        .lines()
        .map(|l| {
            let mut f: Vec<String> = l.split('\t').map(str::to_owned).collect();
            if f[0] == "chrX" {
                // GT is the cell's first field; any FORMAT fields after it stay.
                let kid = f.last_mut().unwrap();
                let (g, rest) = kid.split_once(':').unwrap_or((kid.as_str(), ""));
                let rest = if rest.is_empty() {
                    String::new()
                } else {
                    format!(":{rest}")
                };
                *kid = format!("{g}/{g}{rest}");
            }
            f.join("\t") + "\n"
        })
        .collect();
    let vcf = d.join("family.vcf");
    fs::write(&vcf, text).unwrap();
    let par = par_bed();
    for (sex, mapped) in [("unknown", false), ("male", true)] {
        let members = d.join(format!("members-{sex}.tsv"));
        let t = fs::read_to_string(members_tsv(&members, true))
            .unwrap()
            .replace("kid\tmale\t", &format!("kid\t{sex}\t"));
        fs::write(&members, t).unwrap();
        let out = d.join(format!("out-{sex}"));
        let rc = family(&[
            "segments",
            "--members",
            members.to_str().unwrap(),
            "--vcf",
            vcf.to_str().unwrap(),
            "--par-bed",
            &par,
            "--out-dir",
            out.to_str().unwrap(),
        ]);
        assert_eq!(rc, 0, "{sex}: og family segments exits 0");
        let rows = read_tsv(&out.join("kid_segments.tsv"));
        assert!(
            !pick(&rows, "paternal", "chr1").is_empty(),
            "{sex}: the autosomes are mapped"
        );
        let x: Vec<&Row> = rows.iter().filter(|r| r["chrom"] == "chrX").collect();
        assert_eq!(!x.is_empty(), mapped, "{sex}: chrX rows {x:?}");
    }
}

#[test]
fn trio_duo_no_par_and_report() {
    let d = scratch("all");
    let vcf = family_vcf(&d.join("family.vcf"));
    let members = members_tsv(&d.join("members.tsv"), true);
    let par = par_bed();

    // 1. trio
    let out = d.join("trio");
    let rc = family(&[
        "segments",
        "--members",
        &members,
        "--vcf",
        &vcf,
        "--par-bed",
        &par,
        "--out-dir",
        out.to_str().unwrap(),
    ]);
    assert_eq!(rc, 0, "og family segments exits 0");
    let rows = read_tsv(&out.join("kid_segments.tsv"));
    assert!(!rows.is_empty(), "kid_segments.tsv written");
    let pat1 = pick(&rows, "paternal", "chr1");
    assert_eq!(pat1.len(), 2, "chr1, paternal: two segments: {pat1:?}");
    let (a, b) = (pat1[0], pat1[1]);
    assert_eq!(
        (a["ancestor"].as_str(), b["ancestor"].as_str()),
        ("gpa", "gma"),
        "chr1: first from the grandfather, then from the grandmother"
    );
    assert!(
        near(n(a, "end"), CROSSOVER) && n(a, "end") < CROSSOVER,
        "chr1: the first segment ends within 50 kb before the crossover: {a:?}"
    );
    assert!(
        near(n(b, "start"), CROSSOVER) && n(b, "start") >= CROSSOVER,
        "chr1: the second starts within 50 kb after it: {b:?}"
    );
    assert!(
        near(n(a, "start"), 1_000_000) && near(n(b, "end"), 41_000_000),
        "chr1: the segments span the chromosome's sites"
    );
    assert_eq!(
        (a["discordant"].as_str(), b["discordant"].as_str()),
        ("3", "0"),
        "chr1: the three planted errors are discordant sites of the first segment"
    );
    assert_eq!(a["basis"], "parent and grandparents");
    let pat2 = pick(&rows, "paternal", "chr2");
    assert_eq!(
        pat2.len(),
        2,
        "chr2, paternal: exactly two segments: {pat2:?}"
    );
    for (r, (s, e)) in pat2
        .iter()
        .zip([(1_000_000, 11_000_000), (21_000_000, 31_000_000)])
    {
        assert!(
            r["ancestor"] == "gma" && near(n(r, "start"), s) && near(n(r, "end"), e),
            "chr2: split by the gap, both from the grandmother: {r:?}"
        );
    }
    assert!(
        pick(&rows, "paternal", "chrX").is_empty(),
        "chrX: nothing from the father of a son"
    );
    let matx = pick(&rows, "maternal", "chrX");
    assert!(
        matx.len() == 1 && matx[0]["parent"] == "mum",
        "chrX: one maternal segment, from the mother: {matx:?}"
    );
    let mat: Vec<&Row> = rows
        .iter()
        .filter(|r| r["side"] == "maternal" && (r["chrom"] == "chr1" || r["chrom"] == "chr2"))
        .collect();
    assert!(
        mat.len() == 3
            && mat
                .iter()
                .all(|r| r["basis"] == "parent" && r["ancestor"] == "."),
        "maternal side, no grandparents sequenced: one stretch per block: {mat:?}"
    );
    assert!(
        out.join("dad_segments.tsv").exists(),
        "dad has a map of his own"
    );
    assert!(
        !out.join("mum_segments.tsv").exists(),
        "no map for a member without a sequenced parent"
    );

    // 3. the DNA Painter CSV
    let csv = fs::read_to_string(out.join("kid_dnapainter.csv")).unwrap();
    let lines = csv.split_inclusive('\n').map(Ok::<_, std::io::Error>);
    let r: Vec<Vec<String>> =
        pycompat::csv::Reader::new(lines, ',', pycompat::csv::Quoting::Minimal)
            .map(Result::unwrap)
            .collect();
    assert_eq!(
        r[0],
        [
            "Chr",
            "Start",
            "End",
            "cM",
            "SNPs",
            "Match",
            "Confidence",
            "Group",
            "Side",
            "Notes",
            "Colour",
            "Ancestor"
        ],
        "DNA Painter CSV: DNA Painter's own header"
    );
    let body = &r[1..];
    assert_eq!(body.len(), rows.len(), "DNA Painter CSV: a row per segment");
    assert!(
        body.iter().all(|x| ["1", "2", "X"].contains(&x[0].as_str())
            && ["maternal", "paternal"].contains(&x[8].as_str())),
        "DNA Painter CSV: chromosomes without 'chr', sides maternal or paternal"
    );
    let first1 = body.iter().find(|x| x[0] == "1").unwrap();
    assert!(
        first1[7] == "gpa" && first1[11] == "1",
        "the first chr1 segment is in the grandparent's group, a known ancestor: {first1:?}"
    );
    assert!(
        body.iter().any(|x| x[7] == "gma" && x[11] == "1"),
        "the other grandparent has a group of its own"
    );
    assert!(
        body.iter().all(|x| x[11] == "1" || x[11].is_empty()),
        "Ancestor is only 1 or empty"
    );

    // 4. the SVG
    let svg = fs::read_to_string(out.join("kid_segments.svg")).unwrap();
    assert_eq!(
        svg_bars(&svg),
        Ok(rows.len()),
        "SVG: well-formed, a bar per segment"
    );

    // 2. duo
    let duo_members = members_tsv(&d.join("members_duo.tsv"), false);
    let out = d.join("duo");
    let rc = family(&[
        "segments",
        "--members",
        &duo_members,
        "--vcf",
        &vcf,
        "--par-bed",
        &par,
        "--out-dir",
        out.to_str().unwrap(),
    ]);
    assert_eq!(rc, 0, "duo: exits 0");
    let rows = read_tsv(&out.join("kid_segments.tsv"));
    let pat1 = pick(&rows, "paternal", "chr1");
    let anc: Vec<&str> = pat1.iter().map(|r| r["ancestor"].as_str()).collect();
    assert_eq!(anc, ["gpa", "gma"], "duo, chr1: the crossover is found");
    assert!(
        near(n(pat1[0], "end"), CROSSOVER) && near(n(pat1[1], "start"), CROSSOVER),
        "duo, chr1: boundary within 50 kb of the crossover: {pat1:?}"
    );
    let mat: Vec<&Row> = rows.iter().filter(|r| r["side"] == "maternal").collect();
    let chroms: BTreeSet<&str> = mat.iter().map(|r| r["chrom"].as_str()).collect();
    assert!(
        !mat.is_empty()
            && mat
                .iter()
                .all(|r| r["basis"] == "other copy" && r["parent"] == "mum")
            && chroms == BTreeSet::from(["chr1", "chr2"]),
        "duo: the maternal side is the other copy, on chr1 and chr2 only: {mat:?}"
    );
    let want = [
        ("chr1", 1_000_000, 41_000_000),
        ("chr2", 1_000_000, 11_000_000),
        ("chr2", 21_000_000, 31_000_000),
    ];
    assert!(
        mat.len() == 3
            && mat.iter().zip(want).all(|(r, (c, s, e))| r["chrom"] == c
                && near(n(r, "start"), s)
                && near(n(r, "end"), e)),
        "duo: the other copy covers chr1 and the two chr2 stretches: {mat:?}"
    );

    // 5. no --par-bed
    let out = d.join("nopar");
    let rc = family(&[
        "segments",
        "--members",
        &members,
        "--vcf",
        &vcf,
        "--out-dir",
        out.to_str().unwrap(),
    ]);
    assert_eq!(rc, 0, "no --par-bed: exits 0");
    assert_eq!(
        fs::read_to_string(out.join("kid_segments.tsv")).unwrap(),
        fs::read_to_string(d.join("trio").join("kid_segments.tsv")).unwrap(),
        "no --par-bed: GRCh38's PARs, so the map is the trio's with assets/par_grch38.bed"
    );

    // 6. og family report, twice
    let rel = d.join("relationships.tsv");
    fs::write(
        &rel,
        "sample_a\tsample_b\tdeclared\texpected_relatedness\trelatedness\tibs0_rate\tsites\tverdict\treason\n",
    )
    .unwrap();
    let outs = [d.join("report1"), d.join("report2")];
    for out in &outs {
        let rc = family(&[
            "report",
            "--members",
            &members,
            "--relationships",
            rel.to_str().unwrap(),
            "--vcf",
            &vcf,
            "--par-bed",
            &par,
            "--out-dir",
            out.to_str().unwrap(),
        ]);
        assert_eq!(rc, 0, "og family report exits 0");
    }
    let md = fs::read_to_string(outs[0].join("family_report.md")).unwrap();
    assert!(md.contains("## Chromosome map"), "a Chromosome map section");
    assert!(
        md.contains("The CSV holds GRCh38 positions and no cM")
            && md.contains("DNA Painter draws its chromosome map on build 37 (GRCh37)")
            && md.contains("unless they are lifted over to GRCh37 first"),
        "the section says the DNA Painter CSV is GRCh38 and DNA Painter maps on build 37"
    );
    // The liftover advice names the text the Notes field really holds.
    assert!(
        md.contains(
            "replace Start and End in the CSV, and change `GRCh38 positions` to `GRCh37 positions` \
             in each row's Notes field"
        ),
        "the liftover advice covers Notes as well as Start and End"
    );
    let csv = fs::read_to_string(outs[0].join("kid_dnapainter.csv")).unwrap();
    let mut rows = csv.lines().map(csv_fields);
    let head = rows.next().unwrap_or_default();
    let notes = head
        .iter()
        .position(|f| f == "Notes")
        .expect("a Notes column");
    let rows: Vec<Vec<String>> = rows.collect();
    assert!(!rows.is_empty(), "the CSV has rows");
    for row in &rows {
        assert_eq!(row.len(), head.len(), "{row:?}");
        for (i, field) in row.iter().enumerate() {
            assert_eq!(
                field.starts_with("GRCh38 positions; "),
                i == notes,
                "the Notes field, and no other, names the build the advice tells the reader to change: {row:?}"
            );
        }
    }
    let line = md
        .lines()
        .find(|x| x.starts_with("- kid: from the father (dad)"))
        .unwrap_or_default();
    // The first "; N crossover" or "; N crossovers" followed by a comma.
    let count = line.match_indices("; ").find_map(|(i, _)| {
        let rest = &line[i + 2..];
        let digits = rest.len() - rest.trim_start_matches(|c: char| c.is_ascii_digit()).len();
        let tail = &rest[digits..];
        (digits > 0 && (tail.starts_with(" crossover,") || tail.starts_with(" crossovers,")))
            .then(|| &rest[..digits])
    });
    assert_eq!(
        count,
        Some("1"),
        "the section counts kid's one crossover: {line}"
    );
    for name in [
        "kid_segments.tsv",
        "kid_dnapainter.csv",
        "kid_segments.svg",
        "dad_segments.tsv",
    ] {
        let a = fs::read(outs[0].join(name)).unwrap();
        let b = fs::read(outs[1].join(name)).unwrap();
        assert!(
            a == b,
            "report writes {name}, the same bytes on a second run"
        );
    }
    fs::remove_dir_all(d).unwrap();
}

/// chr1 from 1 Mb, every 25 kb: the grandchild got the grandfather's copy
/// all along. At 30 sites from 5 Mb (725 kb) the grandmother's column holds
/// `cell` instead of her true 1/1, with the grandfather 0/1 there: called
/// 0/0, it makes those sites point to her copy.
fn weak_run_vcf(path: &Path, cell: &str) -> String {
    let mut out = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tgpa\tgma\tdad\tmum\tkid\n",
    );
    let good = |g: &str| format!("{g}:40:30:PASS");
    for i in 0..400 {
        let pos = 1_000_000 + i * 25_000;
        let planted = (5_000_000..5_000_000 + 30 * 25_000).contains(&pos);
        let (gpa, gma) = if planted {
            (good("0/1"), cell.to_owned())
        } else {
            (good("0/0"), good("1/1"))
        };
        out += &format!(
            "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP:FT\t{gpa}\t{gma}\t{}\t{}\t{}\n",
            good("0/1"),
            good("0/0"),
            good("0/0"),
        );
    }
    fs::write(path, out).unwrap();
    path.display().to_string()
}

/// A family where the father's parents are sequenced, but some stretches
/// have too few sites that tell the grandparents' copies apart. chr1: 400
/// sites that tell them apart (1 to 11 Mb), 100 where both grandparents are
/// 0/1 and only the father's own sites tell (20 to 22.5 Mb), 400 more that
/// tell them apart (30 to 40 Mb). chr2: 100 sites where only the father's
/// own sites tell, and a single site in the middle that tells the
/// grandparents apart.
fn sparse_grandparent_vcf(path: &Path) -> String {
    let mut out = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chr2,length=242193529>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tgpa\tgma\tdad\tmum\tkid\n",
    );
    let mut site = |chrom: &str, pos: i64, told: bool| {
        let (gpa, gma) = if told { ("0/0", "1/1") } else { ("0/1", "0/1") };
        let g = [gpa, gma, "0/1", "0/0", "0/0"].map(|g| format!("{g}:50:30"));
        out += &format!(
            "{chrom}\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t{}\n",
            g.join("\t")
        );
    };
    for (lo, n, told) in [
        (1_000_000, 400, true),
        (20_000_000, 100, false),
        (30_000_000, 400, true),
    ] {
        for i in 0..n {
            site("chr1", lo + i * 25_000, told);
        }
    }
    for i in 0..100 {
        site("chr2", 1_000_000 + i * 25_000, i == 50);
    }
    fs::write(path, out).unwrap();
    path.display().to_string()
}

/// A run of 20 or more weak genotypes over 500 kb is no evidence of a
/// crossover: a call with GQ under 20, depth under 10, no GQ or depth, or a
/// failed FT counts as no call. The same run with good calls still makes
/// a segment of the grandmother's copy.
#[test]
fn weak_genotypes_make_no_grandparent_segment() {
    let d = scratch("weak");
    let members = members_tsv(&d.join("members.tsv"), true);
    let cases = [
        ("0/0:40:30:PASS", 3),
        ("0/0:0:0:PASS", 1),
        ("0/0:5:30:PASS", 1),
        ("0/0:40:3:PASS", 1),
        ("0/0:.:.:.", 1),
        ("0/0:40:30:LowQual", 1),
    ];
    for (k, (cell, want)) in cases.into_iter().enumerate() {
        let vcf = weak_run_vcf(&d.join(format!("{k}.vcf")), cell);
        let out = d.join(format!("out{k}"));
        let rc = family(&[
            "segments",
            "--members",
            &members,
            "--vcf",
            &vcf,
            "--out-dir",
            out.to_str().unwrap(),
        ]);
        assert_eq!(rc, 0, "og family segments exits 0");
        let rows = read_tsv(&out.join("kid_segments.tsv"));
        let pat = pick(&rows, "paternal", "chr1");
        let names: Vec<&str> = pat.iter().map(|r| r["ancestor"].as_str()).collect();
        assert_eq!(pat.len(), want, "grandmother's call {cell}: {names:?}");
        assert_eq!(names[0], "gpa", "grandmother's call {cell}: {names:?}");
        if want == 1 {
            assert_eq!(
                n(pat[0], "sites"),
                370,
                "{cell}: the weak sites tell nothing"
            );
        }
    }
    fs::remove_dir_all(d).unwrap();
}

/// Where the grandparents' sites are too few for a segment, the father's
/// own sites still map the stretch to him: a gap in the middle of chr1, and
/// all of chr2, whose single grandparent site is smoothed away. A
/// grandparent row and a parent row never overlap.
#[test]
fn sparse_grandparent_sites_keep_the_parent_stretch() {
    let d = scratch("sparse");
    let members = members_tsv(&d.join("members.tsv"), true);
    let vcf = sparse_grandparent_vcf(&d.join("family.vcf"));
    let out = d.join("seg");
    let rc = family(&[
        "segments",
        "--members",
        &members,
        "--vcf",
        &vcf,
        "--out-dir",
        out.to_str().unwrap(),
    ]);
    assert_eq!(rc, 0, "og family segments exits 0");
    let rows = read_tsv(&out.join("kid_segments.tsv"));
    let got = |chrom: &str| -> Vec<(String, i64, i64, i64, String)> {
        pick(&rows, "paternal", chrom)
            .iter()
            .map(|r| {
                (
                    r["ancestor"].clone(),
                    n(r, "start"),
                    n(r, "end"),
                    n(r, "sites"),
                    r["basis"].clone(),
                )
            })
            .collect()
    };
    let gp = "parent and grandparents".to_owned();
    assert_eq!(
        got("chr1"),
        [
            ("gpa".to_owned(), 1_000_000, 10_975_000, 400, gp.clone()),
            (
                ".".to_owned(),
                20_000_000,
                22_475_000,
                100,
                "parent".to_owned()
            ),
            ("gpa".to_owned(), 30_000_000, 39_975_000, 400, gp),
        ],
        "chr1: the parent row fills only the gap between the grandparent rows"
    );
    assert_eq!(
        got("chr2"),
        [(
            ".".to_owned(),
            1_000_000,
            3_475_000,
            100,
            "parent".to_owned()
        )],
        "chr2: one grandparent site does not erase the father's stretch"
    );

    let rel = d.join("relationships.tsv");
    fs::write(
        &rel,
        "sample_a\tsample_b\tdeclared\texpected_relatedness\trelatedness\tibs0_rate\tsites\tverdict\treason\n",
    )
    .unwrap();
    let rep = d.join("report");
    let rc = family(&[
        "report",
        "--members",
        &members,
        "--relationships",
        rel.to_str().unwrap(),
        "--vcf",
        &vcf,
        "--out-dir",
        rep.to_str().unwrap(),
    ]);
    assert_eq!(rc, 0, "og family report exits 0");
    let md = fs::read_to_string(rep.join("family_report.md")).unwrap();
    let line = md
        .lines()
        .find(|x| x.starts_with("- kid: from the father (dad)"))
        .unwrap_or_default();
    assert!(
        line.contains("told apart as the copy from gpa;")
            && line.contains("0 crossovers")
            && line.contains("2 of these stretches"),
        "the report names only real grandparents and counts the parent-only stretches: {line}"
    );
    fs::remove_dir_all(d).unwrap();
}

/// The father's parents are sequenced, but on each of chr1 and chr2 only 10
/// of 100 sites tell their copies apart: 20 in all, enough to try, too few
/// for a grandparent row on either chromosome. The report keeps the
/// father's own stretches and says the grandparents are sequenced but their
/// sites too few, not that no grandparent is sequenced.
#[test]
fn too_few_grandparent_sites_are_not_an_unsequenced_grandparent() {
    let d = scratch("sparse-only");
    let members = members_tsv(&d.join("members.tsv"), true);
    let path = d.join("family.vcf");
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chr2,length=242193529>\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tgpa\tgma\tdad\tmum\tkid\n",
    );
    for chrom in ["chr1", "chr2"] {
        for i in 0..100 {
            let (gpa, gma) = if i % 10 == 0 {
                ("0/0", "1/1")
            } else {
                ("0/1", "0/1")
            };
            let g = [gpa, gma, "0/1", "0/0", "0/0"].map(|g| format!("{g}:50:30"));
            vcf += &format!(
                "{chrom}\t{}\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t{}\n",
                1_000_000 + i * 25_000,
                g.join("\t")
            );
        }
    }
    fs::write(&path, vcf).unwrap();
    let rel = d.join("relationships.tsv");
    fs::write(
        &rel,
        "sample_a\tsample_b\tdeclared\texpected_relatedness\trelatedness\tibs0_rate\tsites\tverdict\treason\n",
    )
    .unwrap();
    let rep = d.join("report");
    let rc = family(&[
        "report",
        "--members",
        &members,
        "--relationships",
        rel.to_str().unwrap(),
        "--vcf",
        path.to_str().unwrap(),
        "--out-dir",
        rep.to_str().unwrap(),
    ]);
    assert_eq!(rc, 0, "og family report exits 0");
    let rows = read_tsv(&rep.join("kid_segments.tsv"));
    for chrom in ["chr1", "chr2"] {
        let pat = pick(&rows, "paternal", chrom);
        assert!(
            pat.len() == 1 && pat[0]["basis"] == "parent" && n(pat[0], "sites") == 100,
            "{chrom}: the father's own stretch stays: {pat:?}"
        );
    }
    let md = fs::read_to_string(rep.join("family_report.md")).unwrap();
    let line = md
        .lines()
        .find(|x| x.starts_with("- kid: from the father (dad)"))
        .unwrap_or_default();
    assert!(
        line.contains("2 stretches")
            && !line.contains("no grandparent on this side is sequenced")
            && line.contains("too few sites"),
        "the report says the grandparents are sequenced but their sites too few: {line}"
    );
    fs::remove_dir_all(d).unwrap();
}

/// The map reads chrX from the mother only. A son's SVG has no father's
/// chrX bar (his other sex chromosome is the father's Y); a daughter's
/// father's chrX bar says it is not mapped; the legend says both.
#[test]
fn the_fathers_chrx_bar_follows_the_childs_sex() {
    let d = scratch("chrx");
    let vcf = family_vcf(&d.join("family.vcf"));
    let son = members_tsv(&d.join("members.tsv"), true);
    let daughter = d.join("members_daughter.tsv");
    fs::write(
        &daughter,
        fs::read_to_string(&son)
            .unwrap()
            .replace("kid\tmale\t", "kid\tfemale\t"),
    )
    .unwrap();
    let par = par_bed();
    let map = |members: &str, name: &str| -> String {
        let out = d.join(name);
        let rc = family(&[
            "segments",
            "--members",
            members,
            "--vcf",
            &vcf,
            "--par-bed",
            &par,
            "--out-dir",
            out.to_str().unwrap(),
        ]);
        assert_eq!(rc, 0, "{name}: og family segments exits 0");
        fs::read_to_string(out.join("kid_segments.svg")).unwrap()
    };
    let grey = |svg: &str| svg.matches("fill=\"#2a2d33\"").count();
    let legend = "chrX: only the copy from the mother is mapped. A son's other sex chromosome \
                  is the father's Y; a daughter gets the father's single X whole.";
    let label = "<title>the father's X, passed on whole, not mapped</title>";

    let s = map(&son, "son");
    assert!(s.contains(legend), "son: the legend explains chrX: {s}");
    assert_eq!(
        grey(&s),
        5,
        "son: chr1, chr2 two bars each, chrX the mother's only"
    );
    assert!(!s.contains(label), "son: no father's X");
    assert!(svg_bars(&s).is_ok(), "son: well-formed");

    let s = map(daughter.to_str().unwrap(), "daughter");
    assert!(s.contains(legend), "daughter: the legend explains chrX");
    assert_eq!(grey(&s), 6, "daughter: two bars per chromosome");
    assert_eq!(
        s.matches(label).count(),
        1,
        "daughter: the father's X is labelled"
    );
    assert!(svg_bars(&s).is_ok(), "daughter: well-formed");
}

/// The fields of one CSV line, their quotes taken off.
fn csv_fields(line: &str) -> Vec<String> {
    let mut fields = vec![String::new()];
    let (mut quoted, mut chars) = (false, line.chars().peekable());
    while let Some(c) = chars.next() {
        match c {
            '"' if quoted && chars.peek() == Some(&'"') => {
                chars.next();
                fields.last_mut().unwrap().push('"');
            }
            '"' => quoted = !quoted,
            ',' if !quoted => fields.push(String::new()),
            c => fields.last_mut().unwrap().push(c),
        }
    }
    fields
}
