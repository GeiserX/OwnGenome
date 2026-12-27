//! The genes of the male-specific part of chrY are not counted as unread
//! for a sample whose sex chromosomes show no Y: somalier's or indexcov's
//! chrY depth reads no copy and a read sex is female. A female label alone,
//! a male label anywhere, or chrY evidence that disagrees keeps them
//! counted.

use og_summary::collect::{Group, Input, post};
use pycompat::json::Value;
use std::fs;
use std::io::Write;
use std::path::PathBuf;

const REPO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../..");

struct Dir(PathBuf);

impl Dir {
    fn new(tag: &str) -> Dir {
        let d =
            std::env::temp_dir().join(format!("og-callability-no-y-{}-{tag}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
    fn put(&self, rel: &str, body: &[u8]) {
        let p = self.0.join(rel);
        fs::create_dir_all(p.parent().unwrap()).unwrap();
        fs::write(&p, body).unwrap();
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// The shipped catalog's genes with a position: gene, chrom, start, end.
fn catalog() -> Vec<[String; 4]> {
    let text = fs::read_to_string(format!("{REPO}/assets/callability_genes.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            [f[0], f[2], f[3], f[4]].map(str::to_owned)
        })
        .filter(|r| r[2] != ".")
        .collect()
}

/// Every hard-to-read gene of the catalog, with a position or not.
fn catalog_rows() -> i128 {
    let text = fs::read_to_string(format!("{REPO}/assets/callability_genes.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.starts_with('#') && !l.contains("\tclinical_panel\t"))
        .skip(1)
        .count() as i128
}

fn chr_y_genes() -> Vec<String> {
    catalog()
        .into_iter()
        .filter(|r| r[1] == "chrY")
        .map(|r| r[0].clone())
        .collect()
}

/// What a sample has besides step 16b's table.
struct Case {
    tag: &'static str,
    /// Step 33's somalier rows: inferred sex, y_depth_ratio.
    somalier: Option<(&'static str, &'static str)>,
    /// somalier's chrX sites: more than 10 make its depths count.
    x_sites: &'static str,
    /// indexcov's sex code and CNchrY.
    indexcov: Option<(&'static str, &'static str)>,
    indexcov_rows: Option<&'static str>,
    declared: Option<&'static str>,
    /// A chrY gene that was read all the same.
    read_on_y: bool,
}

/// The summary of a sample with every catalog gene read but those on chrY.
fn collect(c: &Case) -> Value {
    let d = Dir::new(c.tag);
    let mut bed = String::from("#chrom\tstart\tend\tregion\t10X\n");
    let y = chr_y_genes();
    for [gene, chrom, start, end] in catalog() {
        let (s, e): (i64, i64) = (start.parse().unwrap(), end.parse().unwrap());
        let ok = if chrom == "chrY" && !(c.read_on_y && gene == y[0]) {
            0
        } else {
            e - s
        };
        bed.push_str(&format!("{chrom}\t{s}\t{e}\t{gene}\t{ok}\n"));
    }
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    e.write_all(bed.as_bytes()).unwrap();
    d.put("mosdepth/S_callability.bed.gz", &e.finish().unwrap());
    if let Some((sex, yr)) = c.somalier {
        let x_sites = c.x_sites;
        d.put(
            "qc/S_sample_qc.tsv",
            format!(
                "key\tvalue\nsample\tS\ninferred_sex\t{sex}\nx_sites\t{x_sites}\nx_depth_ratio\t0.50\n\
                 y_sites\t5\ny_depth_ratio\t{yr}\n"
            )
            .as_bytes(),
        );
    }
    if let Some((code, cn)) = c.indexcov {
        let rows = c.indexcov_rows.map(str::to_owned).unwrap_or_else(|| {
            let x = if code == "1" { "1.00" } else { "2.01" };
            format!("S\tS\t-9\t-9\t{code}\t-9\t{x}\t{cn}\t312\t205\t174820\n")
        });
        d.put(
            "indexcov/S-indexcov.ped",
            format!(
                "#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\tCNchrX\tCNchrY\tbins.out\tbins.lo\tbins.in\n{rows}"
            )
            .as_bytes(),
        );
    }
    post::collect(&Input {
        sample: "S".into(),
        sample_dir: d.0.to_str().unwrap().to_owned(),
        declared_sex: c.declared.map(str::to_owned),
        assets: format!("{REPO}/assets"),
        group: Group::A,
        tables: format!("{REPO}/bin"),
    })
    .unwrap()
}

fn get<'a>(v: &'a Value, key: &str) -> Option<&'a Value> {
    match v {
        Value::Object(m) => m.get(key),
        _ => panic!("not an object: {v:?}"),
    }
}

fn genes(v: Option<&Value>) -> Vec<String> {
    match v {
        None => Vec::new(),
        Some(Value::Array(a)) => a
            .iter()
            .map(|g| match g {
                Value::Str(s) => s.clone(),
                g => match get(g, "gene") {
                    Some(Value::Str(s)) => s.clone(),
                    o => panic!("not a gene: {o:?}"),
                },
            })
            .collect(),
        Some(o) => panic!("not a list: {o:?}"),
    }
}

/// (unread chrY genes, genes with no Y, catalog_genes) of the summary.
fn callability(v: &Value) -> (Vec<String>, Vec<String>, i128) {
    let data = get(
        get(get(v, "sections").unwrap(), "callability").unwrap(),
        "data",
    )
    .unwrap();
    let Some(Value::Int(n)) = get(data, "catalog_genes") else {
        panic!("no catalog_genes in {data:?}");
    };
    (
        genes(get(data, "not_read"))
            .into_iter()
            .filter(|g| chr_y_genes().contains(g))
            .collect(),
        genes(get(data, "no_y_chromosome")),
        *n,
    )
}

const BASE: Case = Case {
    tag: "",
    somalier: None,
    x_sites: "40",
    indexcov: None,
    indexcov_rows: None,
    declared: None,
    read_on_y: false,
};

#[test]
fn a_sample_with_no_y_leaves_the_chr_y_genes_out_of_the_count() {
    let y = chr_y_genes();
    assert_eq!(y.len(), 30, "{y:?}");
    let all = catalog_rows();
    for c in [
        Case {
            tag: "somalier",
            somalier: Some(("female", "0.01")),
            ..BASE
        },
        Case {
            tag: "both",
            somalier: Some(("female", "0.00")),
            indexcov: Some(("2", "0.02")),
            declared: Some("female"),
            ..BASE
        },
        Case {
            tag: "indexcov",
            indexcov: Some(("2", "0.05")),
            ..BASE
        },
        // The control of "few-sites-and-slice": the same on a whole genome.
        Case {
            tag: "few-sites-and-genome",
            somalier: Some(("female", "0.00")),
            x_sites: "8",
            indexcov: Some(("2", "0.00")),
            ..BASE
        },
        // 45,X: goleft's column says male, and there is no Y all the same.
        Case {
            tag: "one-x-no-y",
            somalier: Some(("female", "0.01")),
            indexcov: Some(("1", "0.02")),
            ..BASE
        },
    ] {
        let (unread, no_y, n) = callability(&collect(&c));
        assert_eq!(unread, Vec::<String>::new(), "{}", c.tag);
        assert_eq!(no_y, y, "{}", c.tag);
        assert_eq!(n, all - 30, "{}", c.tag);
    }
}

#[test]
fn a_male_unknown_or_conflicting_sample_keeps_them_counted() {
    let y = chr_y_genes();
    let all = catalog_rows();
    for c in [
        Case {
            tag: "no-evidence",
            ..BASE
        },
        Case {
            tag: "declared-female-only",
            declared: Some("female"),
            ..BASE
        },
        Case {
            tag: "male",
            somalier: Some(("male", "0.48")),
            ..BASE
        },
        Case {
            tag: "female-with-y-depth",
            somalier: Some(("female", "0.45")),
            ..BASE
        },
        Case {
            tag: "unknown-sex",
            somalier: Some(("unknown", "0.01")),
            ..BASE
        },
        Case {
            tag: "declared-male",
            somalier: Some(("female", "0.01")),
            declared: Some("male"),
            ..BASE
        },
        Case {
            tag: "indexcov-disagrees",
            somalier: Some(("female", "0.01")),
            indexcov: Some(("2", "0.90")),
            ..BASE
        },
        Case {
            tag: "indexcov-male",
            somalier: Some(("female", "0.01")),
            indexcov: Some(("1", "0.90")),
            ..BASE
        },
        Case {
            // A slice reads no sex, whatever goleft's column says.
            tag: "indexcov-slice",
            indexcov: Some(("2", "0.02")),
            indexcov_rows: Some("S\tS\t-9\t-9\t2\t-9\t2.01\t0.02\t10\t5\t900\n"),
            ..BASE
        },
        // somalier's own depths are too thin to count, and a slice's chrY 0
        // is no copy number either.
        Case {
            tag: "few-sites-and-slice",
            somalier: Some(("female", "0.00")),
            x_sites: "8",
            indexcov: Some(("2", "0.00")),
            indexcov_rows: Some("S\tS\t-9\t-9\t2\t-9\t2.01\t0.00\t10\t5\t900\n"),
            ..BASE
        },
        Case {
            tag: "a-y-gene-read",
            somalier: Some(("female", "0.01")),
            read_on_y: true,
            ..BASE
        },
    ] {
        let (unread, no_y, n) = callability(&collect(&c));
        let expect: Vec<String> = if c.read_on_y {
            y[1..].to_vec()
        } else {
            y.clone()
        };
        assert_eq!(unread, expect, "{}", c.tag);
        assert_eq!(no_y, Vec::<String>::new(), "{}", c.tag);
        assert_eq!(n, all, "{}", c.tag);
    }
}

#[test]
fn indexcov_evidence_matches_the_requested_sample() {
    let y = chr_y_genes();
    let all = catalog_rows();
    for (tag, rows) in [
        (
            "sample-first",
            "S\tS\t-9\t-9\t1\t-9\t1.0\t0.90\t312\t205\t174820\nA\tA\t-9\t-9\t2\t-9\t2.01\t0.02\t312\t205\t174820\n",
        ),
        (
            "sample-missing",
            "A\tA\t-9\t-9\t2\t-9\t2.01\t0.02\t312\t205\t174820\n",
        ),
    ] {
        let summary = collect(&Case {
            tag,
            indexcov: Some(("1", "0.90")),
            indexcov_rows: Some(rows),
            ..BASE
        });
        // The section still shows the ped as it always did; only the no-Y
        // reading needs the sample's own row.
        let sex_check = get(get(&summary, "sections").unwrap(), "sex_check").unwrap();
        assert_eq!(
            get(sex_check, "state"),
            Some(&Value::Str("ok".into())),
            "{tag}"
        );
        let (unread, no_y, n) = callability(&summary);
        assert_eq!(unread, y, "{tag}");
        assert_eq!(no_y, Vec::<String>::new(), "{tag}");
        assert_eq!(n, all, "{tag}");
    }
}
