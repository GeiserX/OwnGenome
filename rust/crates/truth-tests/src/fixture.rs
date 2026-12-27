use super::*;
use flate2::{Compression, write::GzEncoder};
use og_summary::collect::{Group, Input, post};
use std::io::Write;

const HITS: &str = "clinvar/S_clinvar_hits.vcf";
const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";

pub fn hits() -> String {
    format!(
        "##fileformat=VCFv4.2\n{COLUMNS}chr7\t117300000\t7105\tT\tA\t60\tPASS\t\
         GENEINFO=CFTR:1080;CLNSIG=Pathogenic;\
         CLNREVSTAT=criteria_provided,_multiple_submitters,_no_conflicts;\
         CLNDN=Cystic_fibrosis\tGT:GQ:DP:AD\t0/1:60:36:18,18\n"
    )
}

fn gzip(path: &str, body: &str) {
    let mut e = GzEncoder::new(fs::File::create(path).unwrap(), Compression::fast());
    e.write_all(body.as_bytes()).unwrap();
    e.finish().unwrap();
}

/// Like the scope tests in og-summary, give every chromosome calls and
/// every catalogue interval its full length at the depth threshold.
pub fn collect(d: &Dir, fault: Fault) -> Value {
    let mut vcf = format!("##fileformat=VCFv4.2\n{COLUMNS}");
    let mut depth = String::from("chrom\tlength\tbases\tmean\tmin\tmax\n");
    let mut roh = String::from("# ST\n# RG\n");
    for chr in (1..=22)
        .map(|n| n.to_string())
        .chain(["X".into(), "Y".into()])
    {
        if fault != Fault::MissingChromosome || chr != "17" {
            vcf.push_str(&format!(
                "chr{chr}\t1000000\t.\tT\tA\t50\tPASS\t.\tGT\t0/1\n"
            ));
        }
        if chr == "7" {
            vcf.push_str(
                "chr7\t117300000\t7105\tT\tA\t60\tPASS\t.\tGT:GQ:DP:AD\t0/1:60:36:18,18\n",
            );
        }
        depth.push_str(&format!("chr{chr}\t1000\t30000\t30.00\t0\t60\n"));
        roh.push_str(&format!("ST\tS\tchr{chr}\t1000000\t1\t50\n"));
    }

    let length = if fault == Fault::InvalidLength {
        "unknown"
    } else {
        "6000001"
    };
    roh.push_str(&format!("RG\tS\tchr1\t1000000\t7000000\t{length}\t9\t50\n"));
    d.put("vcf/S_roh.txt", &roh);
    gzip(&d.path("vcf/S.vcf.gz"), &vcf);
    depth.push_str("total\t24000\t720000\t30.00\t0\t60\n");
    d.put("mosdepth/S.mosdepth.summary.txt", &depth);
    let mut bed = String::from("#chrom\tstart\tend\tregion\t10X\n");
    for line in fs::read_to_string(repo("assets/callability_genes.tsv"))
        .unwrap()
        .lines()
        .filter(|s| !s.starts_with('#'))
        .skip(1)
    {
        let f: Vec<_> = line.split('\t').collect();
        if f[3] != "." {
            let len = f[4].parse::<u64>().unwrap() - f[3].parse::<u64>().unwrap();
            bed.push_str(&format!("{}\t{}\t{}\t{}\t{len}\n", f[2], f[3], f[4], f[0]));
        }
    }
    gzip(&d.path("mosdepth/S_callability.bed.gz"), &bed);
    // A gene of ACMG SF or CPIC counts as read only when each of its coding
    // exons was.
    let mut exons = String::from("#chrom\tstart\tend\tregion\t10X\n");
    for line in fs::read_to_string(repo("assets/callability_exons.tsv"))
        .unwrap()
        .lines()
        .filter(|s| !s.starts_with('#'))
        .skip(1)
    {
        let f: Vec<_> = line.split('\t').collect();
        let len = f[5].parse::<u64>().unwrap() - f[4].parse::<u64>().unwrap();
        exons.push_str(&format!("{}\t{}\t{}\t{}\t{len}\n", f[3], f[4], f[5], f[0]));
    }
    gzip(&d.path("mosdepth/S_callability_exons.bed.gz"), &exons);
    if fault == Fault::Intervals {
        d.put(
            "run_manifest.tsv",
            "run\tintervals\tchr7:117000000-118000000\n",
        );
    }
    let hit = match fault {
        Fault::NoHeader => hits().replace(COLUMNS, ""),
        Fault::LowQuality => hits().replace("0/1:60:", "0/1:5:"),
        _ => hits(),
    };
    d.put(HITS, &hit);
    // A missing structural screen would make BRCA1 partial even before
    // the small-variant screen loses a chromosome.
    d.put("annotsv/S_sv_class4_5_checked.tsv",
        "AnnotSV_ID\tSV_chrom\tSV_start\tSV_end\tSV_length\tSV_type\tGene_name\tACMG_class\tCaller\tExon_edge\tPopulation_AF\tCommon\n");
    d.put("annotsv/S_annotsv_status.tsv",
        "status\tinput_svs\tannotated_svs\tunannotated_svs\tclassified_svs\nclassified\t2\t2\t0\t2\n");
    pgx(d, fault);
    let mut summary = json_value(
        &post::collect(&Input {
            sample: "S".into(),
            sample_dir: d.path(""),
            declared_sex: Some("male".into()),
            assets: repo("assets"),
            group: Group::All,
            tables: repo("bin"),
        })
        .unwrap(),
    );
    if fault == Fault::Unreadable {
        // A saved section can go bad without updating the old not_run list.
        summary["sections"]["clinvar"]["state"] =
            json!(og_summary::collect::model::State::Unreadable.word());
    }
    d.put("summary.json", &summary.to_string());
    summary
}

fn pgx(d: &Dir, fault: Fault) {
    // Two independent pairs, so a hold on one must leave the other intact.
    let outside = "*1/*1";
    let mut genes = json!({});
    let mut drugs = json!({});
    for (drug, text, a, b) in [
        (
            "azathioprine",
            "Synthetic thiopurine guidance.",
            ("TPMT", "*1/*3A", "Intermediate Metabolizer"),
            ("NUDT15", "*1/*2", "Intermediate Metabolizer"),
        ),
        (
            "amitriptyline",
            "Synthetic tricyclic guidance.",
            ("CYP2C19", "*1/*2", "Intermediate Metabolizer"),
            ("CYP2D6", outside, "Normal Metabolizer"),
        ),
    ] {
        for (gene, label, function) in [a, b] {
            genes[gene] = json!({"geneSymbol":gene,"sourceDiplotypes":[{"gene":gene,"label":label,"phenotypes":[function]}]});
        }
        drugs[drug] = json!({"guidelines":[{"annotations":[{
            "classification":"Strong","drugRecommendation":text,
            "phenotypes":{(a.0):a.2,(b.0):b.2},
            "genotypes":[{"diplotypes":[{"gene":a.0,"label":a.1},{"gene":b.0,"label":b.1}]}]
        }]}]});
    }
    genes["CYP2D6"]["callSource"] = json!("OUTSIDE");
    genes["NUDT15"]["variants"] =
        json!([{"position":1,"dbSnpId":"rs116855232","call":"C/C","alleles":["*3"]}]);
    if fault == Fault::UnreadPosition {
        genes["NUDT15"]["variants"][0]["call"] = Value::Null;
    }
    if fault == Fault::UnnamedAllele {
        genes["TPMT"]["sourceDiplotypes"][0]["label"] = json!("*1/Unknown");
    }
    let report = json!({
        "pharmcatVersion":"3.4.0",
        "genes":genes,
        "drugs":{"CPIC Guideline Annotation":drugs}
    });
    let report = d.put("pharmcat/S.report.json", &report.to_string());
    d.put("pypgx/S_pypgx_summary.tsv",
        &format!("Gene\tDiplotype\tPhenotype\tCNV_call\tSource\tStatus\tDefining_filter\tQuality\n\
         CYP2D6\t{outside}\tNormal Metabolizer\tNormal\tBAM\tcalled\tPASS\tok (defining ALT copies verified)\n"));
    d.put("pypgx/S_cyp2d6_depth_check.tsv", "status\tok\n");
    d.put(
        "cyrius/S_cyp2d6.tsv",
        &format!("Sample\tGenotype\tFilter\nS\t{outside}\tPASS\n"),
    );
    let row = if fault == Fault::Withdrawn {
        "indeterminate\tno\tpypgx and Cyrius disagree"
    } else {
        &format!("{outside}\tyes\tpypgx and Cyrius agree")
    };
    let consensus = d.put(
        "pgx_consensus/S_pgx_consensus.tsv",
        &format!("Gene\tResult\tOutside_call\tReason\tEvidence\nCYP2D6\t{row}\tpypgx, Cyrius\n"),
    );
    assert_eq!(
        og_pgx::main(&[
            "cpic-report".into(),
            "--sample".into(),
            "S".into(),
            "--report".into(),
            report,
            "--consensus".into(),
            consensus,
            "--outdir".into(),
            d.path("cpic"),
        ]),
        0
    );
}

pub fn directory(fault: Fault) -> Dir {
    use std::sync::atomic::{AtomicUsize, Ordering};
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    Dir::new(&format!(
        "weakening-{fault:?}-{}",
        NEXT.fetch_add(1, Ordering::Relaxed)
    ))
}
