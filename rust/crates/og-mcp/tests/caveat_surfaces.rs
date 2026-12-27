//! End-to-end cross-surface conformance tests for `og-caveat`, non-ClinVar
//! `og-mcp` section caveats, exhaustive `State` badges, and downstream
//! consumer `CarrierEligibility` verification across `og-render`, `og-live`,
//! `og-lookup`, `og-facts`, `og-couple`, and `og-mcp`.

use og_caveat::conformance::{
    Presentation, Surface, SurfaceObservation, check_surface_obligations, parse_active,
    parse_surfaces,
};
use og_caveat::{SURFACES_TSV, text as caveat_text};
use og_facts::build::{Genome, build as build_facts};
use og_facts::panels::Panels;
use og_mcp::config::{Kind, Settings, Share};
use og_mcp::server::Server;
use og_render::charts;
use og_render::model::{Colour, Inline, Summary};
use og_render::sections::{
    carrier as render_carrier, clinvar as render_clinvar, cpsr as render_cpsr,
};
use og_summary::collect::phase::MultipleHits;
use pycompat::json::{self as pyjson, Value as PyValue};
use serde_json::{Value as SerdeValue, json};
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

const HASH: &str = "0123456789abcdef0123456789abcdef01234567";

fn repo() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../..")
}

type Observations = BTreeMap<(Surface, Presentation), SurfaceObservation>;

struct SynthGenome;

impl Genome for SynthGenome {
    fn get(&mut self, _chrom: &str, beg: u64, end: u64) -> Result<Vec<u8>, String> {
        Ok((beg..end).map(|p| b"ACGT"[(p % 4) as usize]).collect())
    }
}

fn snv(pos: u64) -> (String, String) {
    let r = b"ACGT"[((pos - 1) % 4) as usize];
    let a = b"ACGT"[(pos % 4) as usize];
    (char::from(r).to_string(), char::from(a).to_string())
}

fn make_summary_json(construct: bool, with_trans_pair: bool) -> String {
    let (r1, a1) = snv(117_300_000);
    let (r2, a2) = snv(117_300_100);
    let construct_val = if construct {
        r#""CFTR construct site""#
    } else {
        "null"
    };
    let construct_sites_field = if construct {
        format!(
            r#","construct_sites":[{{"gene":"CFTR","chrom":"chr7","pos":117300000,"ref":"{r1}","alt":"{a1}","genotype":"het","significance":"Pathogenic","stars":3,"review_status":"reviewed by expert panel","combined_allele":".","dp":35,"gq":60,"low_confidence":false,"af":0.001,"common":false,"cdna":{{"check":"clear","note":"","alt_reads":18,"alt_clipped":0,"ref_reads":17,"ref_clipped":0,"construct":"CFTR construct site"}}}}]"#
        )
    } else {
        String::new()
    };
    let hit1 = format!(
        r#"{{"stars":3,"chrom":"chr7","pos":117300000,"ref":"{r1}","alt":"{a1}","genotype":"het","gene":"CFTR","significance":"Pathogenic","review_status":"reviewed by expert panel","combined_allele":".","dp":35,"gq":60,"low_confidence":false,"af":0.001,"common":false,"rsids":["rs999117300000"],"clinvar_condition":"Cystic fibrosis","cdna":{{"check":"clear","note":"","alt_reads":18,"alt_clipped":0,"ref_reads":17,"ref_clipped":0,"construct":{construct_val}}}}}"#
    );
    let hit2 = format!(
        r#"{{"stars":3,"chrom":"chr7","pos":117300100,"ref":"{r2}","alt":"{a2}","genotype":"het","gene":"CFTR","significance":"Pathogenic","review_status":"reviewed by expert panel","combined_allele":".","dp":35,"gq":60,"low_confidence":false,"af":0.001,"common":false,"rsids":["rs999117300100"],"clinvar_condition":"Cystic fibrosis","cdna":{{"check":"clear","note":"","alt_reads":18,"alt_clipped":0,"ref_reads":17,"ref_clipped":0,"construct":null}}}}"#
    );
    let hits = if with_trans_pair {
        format!("[{hit1},{hit2}]")
    } else {
        format!("[{hit1}]")
    };
    let count = if with_trans_pair { 2 } else { 1 };
    let carrier_section = if with_trans_pair {
        let v1 = format!("chr7:117300000 {r1}>{a1}");
        let v2 = format!("chr7:117300100 {r2}>{a2}");
        format!(
            r#","carrier":{{"state":"ok","title":"Carrier list","step":"24","data":{{"carriers":[
                {{"gene":"CFTR","condition":"Cystic fibrosis","inheritance":"AR","variant":"{v1}","genotype":"het","significance":"Pathogenic","stars":3,"assessment":"Both copies of the gene carry a pathogenic or likely pathogenic variant (trans).","assessment_variants":["{v1}","{v2}"],"clinical_assessment":{{"version":8,"outcome":"trans","witness":["{v1}","{v2}"]}}}},
                {{"gene":"CFTR","condition":"Cystic fibrosis","inheritance":"AR","variant":"{v2}","genotype":"het","significance":"Pathogenic","stars":3,"assessment":"Both copies of the gene carry a pathogenic or likely pathogenic variant (trans).","assessment_variants":["{v1}","{v2}"],"clinical_assessment":{{"version":8,"outcome":"trans","witness":["{v1}","{v2}"]}}}}
            ],"hom_or_hemizygous":[],"uncertain":[],"set_aside":[]}}}}"#
        )
    } else {
        String::new()
    };
    format!(
        r#"{{
  "sample": "SYN-CAV",
  "generated_utc": "2026-01-01 00:00 UTC",
  "og_version": "1.0.1",
  "run": {{"declared_sex": "male", "genome_build": "GRCh38"}},
  "databases": {{"clinvar_release": "2026-01-01"}},
  "manifest": [["run", "pipeline_version", "1.0.1"]],
  "not_run": [],
  "not_assessed": [],
  "sections": {{
    "roh": {{
      "state": "ok",
      "title": "Runs of homozygosity",
      "step": "11",
      "data": {{
        "segments": 0,
        "total_mb": 0.0,
        "largest_mb": 0.0,
        "autosomal_over_5mb": [],
        "masked_mb": 0.0,
        "sex_chromosome_segments": 0
      }}
    }},
    "clinvar": {{
      "state": "ok",
      "title": "ClinVar pathogenic or likely pathogenic",
      "step": "06",
      "data": {{
        "count": {count},
        "by_stars": {{"0": 0, "1": 0, "2": 0, "3": {count}, "4": 0}},
        "common": 0,
        "low_confidence": 0,
        "hits": {hits}{construct_sites_field}
      }}
    }},
    "cpsr": {{
      "state": "ok",
      "title": "Cancer predisposition (CPSR)",
      "step": "17",
      "data": {{
        "html_report": true,
        "low_confidence": 0,
        "call_floor_dp": 8,
        "classification_column": "CLASSIFICATION",
        "classification": {{"Pathogenic": 1}},
        "disagreements": [],
        "plp": [{{
          "gene": "BRCA1",
          "variant": "17:43091983 C>T",
          "final": "Pathogenic",
          "cpsr": "Pathogenic",
          "clinvar": "Pathogenic",
          "authority": "ClinVar",
          "acmg_codes": "PVS1",
          "dp": 35,
          "low_confidence": false,
          "cdna": {{"check": "clear", "note": "", "alt_reads": 18, "alt_clipped": 0, "ref_reads": 17, "ref_clipped": 0, "construct": null}}
        }}]
      }}
    }}{carrier_section}
  }}
}}"#
    )
}

/// The same summary after the read check flagged the ClinVar hits. The CPSR
/// row keeps its clear check.
fn flagged(summary: &str) -> String {
    let clear = r#""check":"clear","note":"","alt_reads":18,"alt_clipped":0"#;
    let out = summary.replace(
        clear,
        &format!(
            r#""check":"flagged","note":"{}","alt_reads":18,"alt_clipped":9"#,
            og_caveat::CDNA_FLAG_DEFAULT
        ),
    );
    assert_ne!(out, summary, "the summary has no clear read check to flag");
    out
}

fn run_mcp_findings(name: &str, summary_str: &str) -> SerdeValue {
    run_mcp_findings_args(name, summary_str, json!({"sample": "me"}))
}

fn run_mcp_findings_args(name: &str, summary_str: &str, args_val: SerdeValue) -> SerdeValue {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("og-caveat-mcp-{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    let s1 = dir.join("genomes/S1");
    std::fs::create_dir_all(s1.join("logs")).unwrap();
    std::fs::write(s1.join("summary.json"), summary_str).unwrap();
    std::fs::write(
        s1.join("logs/run_status.tsv"),
        format!(
            "meta\tstarted_utc\t2026-01-01 00:00 UTC\nmeta\tcommand\tcd /d && /x/scripts/run-all.sh S1 male\nmeta\tswitches\t{}\nmeta\tfinished_utc\t2026-01-01 01:00 UTC\nstep\t06\tok\nstep\t17\tok\n",
            og_recheck::rerun::SWITCHES.join(" ")
        ),
    )
    .unwrap();
    std::fs::create_dir_all(dir.join("state")).unwrap();

    let settings = Settings {
        genome_dir: std::fs::canonicalize(dir.join("genomes")).unwrap(),
        state_dir: std::fs::canonicalize(dir.join("state")).unwrap(),
        assets: Some(repo().join("assets")),
        share: Share::Findings,
        samples: BTreeMap::from([("me".to_owned(), "S1".to_owned())]),
        open: BTreeMap::from([(
            "me".to_owned(),
            BTreeSet::from([Kind::Act, Kind::Sensitive]),
        )]),
    };
    let server = Server::new(og_mcp::env(settings, HASH).map_err(|e| e.0).unwrap());
    let SerdeValue::Object(args) = args_val else {
        unreachable!()
    };
    let (res, _, _) = server.call("og_findings", Some(args)).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    assert_ne!(res.is_error, Some(true), "og_findings failed: {res:?}");
    res.structured_content.expect("structured_content present")
}

fn run_facts_for(name: &str, sample: &str, summary_str: &str) -> PyValue {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("og-caveat-facts-{name}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(dir.join("summary.json"), summary_str).unwrap();
    let panels = Panels::load(&repo().join("assets")).expect("panels load");
    let mut genome = SynthGenome;
    let built = build_facts(sample, &dir, &panels, &mut genome).expect("facts build");
    let _ = std::fs::remove_dir_all(&dir);
    built.doc
}

fn run_facts(name: &str, summary_str: &str) -> PyValue {
    run_facts_for(name, "SYN-CAV", summary_str)
}

fn collect_html_text(part: &og_render::model::HtmlPart) -> String {
    let mut out = Vec::new();
    for card in &part.cards {
        for c in &card.caveats {
            out.push((*c).to_owned());
        }
        for line in &card.body {
            if let og_render::model::Line::Note(t) = line {
                out.push(t.clone());
            }
        }
    }
    out.join("\n")
}

fn collect_chart_clinvar_caveats(summary: &Summary) -> String {
    let doc = charts::json(summary).unwrap();
    let PyValue::Object(root) = doc else {
        return String::new();
    };
    let Some(PyValue::Array(specs)) = root.get("charts") else {
        return String::new();
    };
    let mut out = Vec::new();
    for spec in specs {
        if let PyValue::Object(sp) = spec
            && let Some(PyValue::Array(marks)) = sp.get("marks")
        {
            for m in marks {
                if let PyValue::Object(mo) = m
                    && matches!(mo.get("id"), Some(PyValue::Str(id)) if id.starts_with("hit-"))
                    && let Some(PyValue::Str(c)) = mo.get("caveat")
                {
                    out.push(c.clone());
                }
            }
        }
    }
    out.join("\n")
}

/// The limitations of the facts of `alleles` variants: one for a hit, two for
/// a trans pair.
fn collect_facts_limitations(doc: &PyValue, alleles: usize) -> String {
    let PyValue::Object(root) = doc else {
        return String::new();
    };
    let Some(PyValue::Array(facts)) = root.get("facts") else {
        return String::new();
    };
    let mut out = Vec::new();
    for f in facts {
        if let PyValue::Object(obj) = f
            && matches!(obj.get("variants"), Some(PyValue::Array(v)) if v.len() == alleles)
            && let Some(PyValue::Array(limits)) = obj.get("limitations")
        {
            for l in limits {
                if let PyValue::Str(s) = l {
                    out.push(s.clone());
                }
            }
        }
    }
    out.join("\n")
}

fn collect_live_finding_caveats(summary_str: &str, card_id: &str) -> String {
    let root = pyjson::loads(summary_str).unwrap();
    let views = og_live::results::findings(&root).unwrap();
    views
        .into_iter()
        .filter(|v| v.section == card_id)
        .flat_map(|v| v.caveat)
        .collect::<Vec<_>>()
        .join("\n")
}

/// Verify that `findingLine` in `assets/live/person.js` draws the finding's own
/// caveats, and collect those that `og_live::results::build` gives it. The
/// browser test `rv_live_finding_line_caveats` reads the drawn page.
fn collect_live_finding_line_js_caveats(summary_str: &str, card_id: &str) -> String {
    let js = std::fs::read_to_string(repo().join("assets/live/person.js")).unwrap();
    let fn_start = js
        .find("function findingLine(f)")
        .expect("findingLine present in person.js");
    let fn_end = js[fn_start..]
        .find("return li;")
        .expect("findingLine returns li");
    let body = &js[fn_start..fn_start + fn_end];
    if !body.contains("caveatNote(f.finding_caveats") {
        return String::new();
    }
    let root = pyjson::loads(summary_str).unwrap();
    let results = og_live::results::build("SYN-CAV", &root, None).unwrap();
    let PyValue::Object(obj) = results else {
        return String::new();
    };
    let Some(PyValue::Array(findings)) = obj.get("findings") else {
        return String::new();
    };
    let mut out = Vec::new();
    for f in findings {
        if let PyValue::Object(fo) = f
            && matches!(fo.get("card"), Some(PyValue::Str(c)) if c == card_id)
            && let Some(PyValue::Array(cavs)) = fo.get("finding_caveats")
        {
            for c in cavs {
                if let PyValue::Str(s) = c {
                    out.push(s.clone());
                }
            }
        }
    }
    out.join("\n")
}

fn collect_lookup_summary_lines(summary_str: &str, gene: &str) -> String {
    let root = pyjson::loads(summary_str).unwrap();
    let summary = Ok(root);
    let genes = BTreeSet::from([gene.to_owned()]);
    og_lookup::names::summary_lines(Some(&summary), &genes, &[])
        .unwrap()
        .join("\n")
}

fn collect_live_card_caveats(summary_str: &str, card_id: &str) -> String {
    let root = pyjson::loads(summary_str).unwrap();
    let results = og_live::results::build("SYN-CAV", &root, None).unwrap();
    let PyValue::Object(obj) = results else {
        return String::new();
    };
    let Some(PyValue::Array(chapters)) = obj.get("chapters") else {
        return String::new();
    };
    let mut out = Vec::new();
    for ch in chapters {
        if let PyValue::Object(cobj) = ch
            && let Some(PyValue::Array(cards)) = cobj.get("sections")
        {
            for card in cards {
                if let PyValue::Object(m) = card
                    && matches!(m.get("id"), Some(PyValue::Str(id)) if id == card_id)
                    && let Some(PyValue::Array(cavs)) = m.get("caveat")
                {
                    for c in cavs {
                        if let PyValue::Str(s) = c {
                            out.push(s.clone());
                        }
                    }
                }
            }
        }
    }
    out.join("\n")
}

fn collect_live_card_lines(summary_str: &str, card_id: &str) -> String {
    let root = pyjson::loads(summary_str).unwrap();
    let results = og_live::results::build("SYN-CAV", &root, None).unwrap();
    let PyValue::Object(obj) = results else {
        return String::new();
    };
    let Some(PyValue::Array(chapters)) = obj.get("chapters") else {
        return String::new();
    };
    let mut out = Vec::new();
    for ch in chapters {
        if let PyValue::Object(cobj) = ch
            && let Some(PyValue::Array(cards)) = cobj.get("sections")
        {
            for card in cards {
                if let PyValue::Object(m) = card
                    && matches!(m.get("id"), Some(PyValue::Str(id)) if id == card_id)
                    && let Some(PyValue::Array(lines)) = m.get("lines")
                {
                    for l in lines {
                        if let PyValue::Str(s) = l {
                            out.push(s.clone());
                        }
                    }
                }
            }
        }
    }
    out.join("\n")
}

fn collect_bam_cdna_stdout(tag: &str, with_construct: bool) -> String {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("og-bam-cdna-obs-{tag}"));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let hits = dir.join("hits.tsv");
    let out_tsv = dir.join("cdna.tsv");
    let construct_tsv = dir.join("construct.tsv");
    let (pos, r, a) = if with_construct {
        ("117559593", "ATCT", "A")
    } else {
        ("117559599", "G", "A")
    };
    std::fs::write(
        &hits,
        format!("chrom\tpos\tref\talt\tgene\tgenotype\tsignificance\nchr7\t{pos}\t{r}\t{a}\tCFTR\thet\tPathogenic\n"),
    )
    .unwrap();
    std::fs::write(
        &construct_tsv,
        "chrom\tpos\tref\talt\tgene\tname\nchr7\t117559593\tATCT\tA\tCFTR\tCFTR F508del test plasmid\n",
    )
    .unwrap();
    let argv: Vec<String> = vec![
        "--hits".into(),
        hits.to_string_lossy().into_owned(),
        "--skip".into(),
        "no BAM".into(),
        "--construct".into(),
        construct_tsv.to_string_lossy().into_owned(),
        "--out".into(),
        out_tsv.to_string_lossy().into_owned(),
    ];
    let mut stdout = Vec::new();
    let mut stderr = Vec::new();
    let rc = og_bam::cdna::check_cli(&argv, &mut stdout, &mut stderr);
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!(
        rc,
        0,
        "og bam cdna check failed: {}",
        String::from_utf8_lossy(&stderr)
    );
    String::from_utf8(stdout).unwrap()
}

fn collect_mcp_caveats(structured: &SerdeValue, section: &str) -> String {
    let mut out: Vec<String> = structured["section_caveats"][section]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|c| c.as_str().map(str::to_owned))
        .collect();
    for item in structured["items"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|item| item["section"].as_str() == Some(section))
    {
        for c in item["caveats"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(|c| c.as_str().map(str::to_owned))
        {
            out.push(c);
        }
    }
    out.join("\n")
}

/// What every surface says of a ClinVar hit: of the hit and its pair with
/// another one, beside the same results with no construct site.
fn clinvar_hit_observations(
    tag: &str,
    [target_str, control_str, pair_target_str, pair_control_str]: [&str; 4],
    [mcp_target, mcp_control]: [&SerdeValue; 2],
) -> Observations {
    let target_sum = Summary::parse(target_str).unwrap();
    let control_sum = Summary::parse(control_str).unwrap();
    let mut obs = BTreeMap::new();
    obs.insert(
        (Surface::OgRender, Presentation::ClinvarText),
        SurfaceObservation {
            target_text: render_clinvar::text(&target_sum).unwrap().join("\n"),
            control_text: Some(render_clinvar::text(&control_sum).unwrap().join("\n")),
        },
    );
    obs.insert(
        (Surface::OgRender, Presentation::ClinvarHtml),
        SurfaceObservation {
            target_text: collect_html_text(&render_clinvar::html(&target_sum).unwrap()),
            control_text: Some(collect_html_text(
                &render_clinvar::html(&control_sum).unwrap(),
            )),
        },
    );
    obs.insert(
        (Surface::OgRender, Presentation::GenomeChartMark),
        SurfaceObservation {
            target_text: collect_chart_clinvar_caveats(&target_sum),
            control_text: Some(collect_chart_clinvar_caveats(&control_sum)),
        },
    );
    obs.insert(
        (Surface::OgLive, Presentation::FindingView),
        SurfaceObservation {
            target_text: collect_live_finding_caveats(target_str, "clinvar"),
            control_text: Some(collect_live_finding_caveats(control_str, "clinvar")),
        },
    );
    obs.insert(
        (Surface::OgLive, Presentation::FindingLineJs),
        SurfaceObservation {
            target_text: collect_live_finding_line_js_caveats(target_str, "clinvar"),
            control_text: Some(collect_live_finding_line_js_caveats(control_str, "clinvar")),
        },
    );
    obs.insert(
        (Surface::OgLive, Presentation::ClinvarTable),
        SurfaceObservation {
            target_text: collect_live_card_lines(target_str, "clinvar"),
            control_text: Some(collect_live_card_lines(control_str, "clinvar")),
        },
    );
    obs.insert(
        (Surface::OgBam, Presentation::CdnaStdout),
        SurfaceObservation {
            target_text: collect_bam_cdna_stdout(&format!("{tag}-target"), true),
            control_text: Some(collect_bam_cdna_stdout(&format!("{tag}-control"), false)),
        },
    );
    obs.insert(
        (Surface::OgLookup, Presentation::ClinvarSummary),
        SurfaceObservation {
            target_text: collect_lookup_summary_lines(target_str, "CFTR"),
            control_text: Some(collect_lookup_summary_lines(control_str, "CFTR")),
        },
    );
    obs.insert(
        (Surface::OgFacts, Presentation::ClinvarFact),
        SurfaceObservation {
            target_text: collect_facts_limitations(
                &run_facts(&format!("{tag}-single"), target_str),
                1,
            ),
            control_text: Some(collect_facts_limitations(
                &run_facts(&format!("{tag}-control"), control_str),
                1,
            )),
        },
    );
    obs.insert(
        (Surface::OgFacts, Presentation::TransPairFact),
        SurfaceObservation {
            target_text: collect_facts_limitations(
                &run_facts(&format!("{tag}-pair"), pair_target_str),
                2,
            ),
            control_text: Some(collect_facts_limitations(
                &run_facts(&format!("{tag}-pair-control"), pair_control_str),
                2,
            )),
        },
    );
    obs.insert(
        (Surface::OgMcp, Presentation::FindingItem),
        SurfaceObservation {
            target_text: collect_mcp_caveats(mcp_target, "clinvar"),
            control_text: Some(collect_mcp_caveats(mcp_control, "clinvar")),
        },
    );
    obs
}

#[test]
fn every_active_caveat_reaches_every_required_surface_non_vacuously() {
    let surfaces = parse_surfaces(SURFACES_TSV).expect("assets/caveat_surfaces.tsv parses");
    let active_tsv = std::fs::read_to_string(repo().join("tests/caveat-active.tsv"))
        .expect("tests/caveat-active.tsv exists");
    let active = parse_active(&active_tsv).expect("tests/caveat-active.tsv parses");

    // Single-hit target (construct site present) and control (clean hit).
    let target_str = make_summary_json(true, false);
    let control_str = make_summary_json(false, false);
    let flagged_str = flagged(&target_str);
    let control_sum = Summary::parse(&control_str).unwrap();

    // Trans-pair target (one allele is a construct site) and control (neither is).
    let pair_target_str = make_summary_json(true, true);
    let pair_control_str = make_summary_json(false, true);

    let mcp_target = run_mcp_findings("target", &target_str);
    let mcp_control = run_mcp_findings("control", &control_str);

    // Verify og-mcp keeps caveat_first alongside Item.caveats and section_caveats.
    let clinvar_item = mcp_target["items"]
        .as_array()
        .unwrap()
        .iter()
        .find(|i| i["section"].as_str() == Some("clinvar"))
        .expect("clinvar item present in og_findings");
    assert!(clinvar_item["caveat_first"].as_str().is_some());
    assert!(
        clinvar_item["caveats"]
            .as_array()
            .is_some_and(|a| !a.is_empty()),
        "expected finding-level construct-site caveat in Item.caveats, got {clinvar_item:?}"
    );
    assert!(
        mcp_target["section_caveats"]["clinvar"]
            .as_array()
            .is_some_and(|a| a.len() >= 2),
        "expected full clinvar section caveats in section_caveats, got {:?}",
        mcp_target["section_caveats"]
    );

    let mut observations_by_kind: BTreeMap<(&str, &str), Observations> = BTreeMap::new();

    observations_by_kind.insert(
        ("clinvar.hit", "construct_site"),
        clinvar_hit_observations(
            "clear",
            [
                &target_str,
                &control_str,
                &pair_target_str,
                &pair_control_str,
            ],
            [&mcp_target, &mcp_control],
        ),
    );
    observations_by_kind.insert(
        ("clinvar.hit", "construct_site_flagged"),
        clinvar_hit_observations(
            "flagged",
            [
                &flagged_str,
                &control_str,
                &flagged(&pair_target_str),
                &pair_control_str,
            ],
            [&run_mcp_findings("flagged", &flagged_str), &mcp_control],
        ),
    );

    let mut clinvar_sec_obs = BTreeMap::new();
    clinvar_sec_obs.insert(
        (Surface::OgRender, Presentation::ClinvarText),
        SurfaceObservation {
            target_text: render_clinvar::text(&control_sum).unwrap().join("\n"),
            control_text: None,
        },
    );
    clinvar_sec_obs.insert(
        (Surface::OgRender, Presentation::ClinvarHtml),
        SurfaceObservation {
            target_text: collect_html_text(&render_clinvar::html(&control_sum).unwrap()),
            control_text: None,
        },
    );
    clinvar_sec_obs.insert(
        (Surface::OgLive, Presentation::SectionCard),
        SurfaceObservation {
            target_text: collect_live_card_caveats(&control_str, "clinvar"),
            control_text: None,
        },
    );
    clinvar_sec_obs.insert(
        (Surface::OgMcp, Presentation::FindingItem),
        SurfaceObservation {
            target_text: collect_mcp_caveats(&mcp_control, "clinvar"),
            control_text: None,
        },
    );
    observations_by_kind.insert(("clinvar.section", "clinvar_ran"), clinvar_sec_obs);

    let mut cpsr_sec_obs = BTreeMap::new();
    cpsr_sec_obs.insert(
        (Surface::OgRender, Presentation::CpsrText),
        SurfaceObservation {
            target_text: render_cpsr::text(&control_sum).unwrap().join("\n"),
            control_text: None,
        },
    );
    cpsr_sec_obs.insert(
        (Surface::OgRender, Presentation::CpsrHtml),
        SurfaceObservation {
            target_text: collect_html_text(&render_cpsr::html(&control_sum).unwrap()),
            control_text: None,
        },
    );
    cpsr_sec_obs.insert(
        (Surface::OgLive, Presentation::SectionCard),
        SurfaceObservation {
            target_text: collect_live_card_caveats(&control_str, "cpsr"),
            control_text: None,
        },
    );
    cpsr_sec_obs.insert(
        (Surface::OgMcp, Presentation::FindingItem),
        SurfaceObservation {
            target_text: collect_mcp_caveats(&mcp_control, "cpsr"),
            control_text: None,
        },
    );
    observations_by_kind.insert(("cpsr.section", "cpsr_ran"), cpsr_sec_obs);

    // Non-vacuous loop over EVERY active kind and EVERY active caveat listed in
    // `tests/caveat-active.tsv`: nothing listed as active can go unchecked.
    // Every state that `assets/caveat_surfaces.tsv` names for the kind counts.
    let mut checked = BTreeSet::new();
    for ak in &active {
        let states: BTreeSet<&str> = surfaces
            .iter()
            .filter(|row| row.kind == ak.kind)
            .map(|row| row.state.as_str())
            .collect();
        for state in states {
            let obs = observations_by_kind
                .get(&(ak.kind.as_str(), state))
                .unwrap_or_else(|| {
                    panic!(
                        "no conformance harness driver for active kind '{}' in state '{state}'",
                        ak.kind
                    )
                });
            for caveat_id in &ak.caveats {
                let expected = if state.ends_with("_flagged") {
                    og_caveat::text_flagged(caveat_id)
                } else {
                    caveat_text(caveat_id)
                }
                .unwrap_or_else(|| {
                    panic!("no text of active caveat '{caveat_id}' for state '{state}'")
                });
                check_surface_obligations(&surfaces, &ak.kind, state, expected, obs)
                    .unwrap_or_else(|errs| {
                        panic!(
                            "conformance failure for active caveat '{caveat_id}' on kind '{}' in state '{state}': {errs:?}",
                            ak.kind
                        )
                    });
                checked.insert((caveat_id.as_str(), state));
            }
        }
    }
    assert_eq!(
        checked,
        BTreeSet::from([
            ("clinvar.construct_site", "construct_site"),
            ("clinvar.construct_site", "construct_site_flagged"),
            ("clinvar.freq", "clinvar_ran"),
            ("clinvar.small_variant_scope", "clinvar_ran"),
            ("cpsr.scope", "cpsr_ran"),
        ])
    );

    // What a flagged hit says of itself never tells the reader not to doubt
    // the call. The reports print that line once, for the section.
    let flagged_obs = &observations_by_kind[&("clinvar.hit", "construct_site_flagged")];
    for ((surface, presentation), obs) in flagged_obs {
        let section_line = matches!(
            presentation,
            Presentation::ClinvarText | Presentation::ClinvarHtml | Presentation::CdnaStdout
        );
        assert_eq!(
            obs.target_text.contains("not doubt the call"),
            section_line,
            "{}:{}: {}",
            surface.as_str(),
            presentation.as_str(),
            obs.target_text
        );
    }

    // A finding in the page's short list shows its own caveats, and the card
    // of its section shows the section's.
    let line = collect_live_finding_line_js_caveats(&target_str, "clinvar");
    assert_eq!(line, og_caveat::CONSTRUCT_CAVEAT);
    let card = collect_live_card_caveats(&target_str, "clinvar");
    assert!(card.contains(og_caveat::CLINVAR_FREQ_NOTE), "{card}");
}

#[test]
fn og_mcp_exposes_full_section_caveats_for_non_clinvar_sections() {
    let raw =
        std::fs::read_to_string(repo().join("tests/parity/golden/summary-collect/all/all.json"))
            .unwrap();
    let carrier_res = run_mcp_findings_args(
        "non-clinvar-carrier",
        &raw,
        json!({"sample": "me", "gene": "CFTR"}),
    );
    let carrier_cavs = carrier_res["section_caveats"]
        .as_object()
        .and_then(|m| m.get("carrier-list"))
        .and_then(SerdeValue::as_array)
        .expect("carrier-list section_caveats present");
    assert!(
        carrier_cavs
            .iter()
            .filter_map(SerdeValue::as_str)
            .any(|c| c.contains(og_render::notes::CARRIER_NOTE)),
        "expected full CARRIER_NOTE in section_caveats[carrier-list], got {carrier_cavs:?}"
    );

    let med_res = run_mcp_findings_args(
        "non-clinvar-cpic",
        &raw,
        json!({"sample": "me", "level": "medicine"}),
    );
    let cpic_cavs = med_res["section_caveats"]
        .as_object()
        .and_then(|m| m.get("cpic"))
        .and_then(SerdeValue::as_array)
        .expect("cpic section_caveats present");
    assert!(
        cpic_cavs
            .iter()
            .filter_map(SerdeValue::as_str)
            .any(|c| c.contains(og_render::notes::CPIC_NOTE)),
        "expected full CPIC_NOTE in section_caveats[cpic], got {cpic_cavs:?}"
    );
}

#[test]
fn section_done_never_badges_unreadable_or_failed_as_complete() {
    let raw = r#"{
        "sample": "S",
        "run": {"declared_sex": null},
        "databases": {},
        "sections": {
            "a": {"state": "unreadable", "note": "corrupt"},
            "b": {"state": "failed", "note": "step failed"},
            "c": {"state": "missing"},
            "d": {"state": "mystery_future_state"}
        }
    }"#;
    let sum = Summary::parse(raw).unwrap();
    assert_eq!(
        sum.section("a").done(),
        Inline::Badge("Unreadable".into(), Colour::Gray)
    );
    assert_eq!(
        sum.section("b").done(),
        Inline::Badge("Failed".into(), Colour::Red)
    );
    assert_eq!(
        sum.section("c").done(),
        Inline::Badge("Not run".into(), Colour::Gray)
    );
    assert_eq!(
        sum.section("d").done(),
        Inline::Badge("Unreadable".into(), Colour::Gray)
    );
}

/// Audit real downstream consumers (`og-render`, `og-live`, `og-facts`, `og-couple`)
/// against autosomal-dominant-only and dual-mode dominant genes, plus a pure-AR
/// control (`CFTR`).
fn audit_downstream_consumers(
    dominant_genes: &[&str],
    classify_render: impl Fn(&PyValue) -> render_carrier::Group,
) -> Result<(), Vec<String>> {
    let mut leaks = Vec::new();
    let pairs = MultipleHits::default();

    for (idx, gene) in dominant_genes.iter().enumerate() {
        let pos = 10_000_000u64 + (idx as u64) * 1000;
        let (r, a) = snv(pos);
        let variant = format!("chr1:{pos} {r}>{a}");

        // 1. og-render carrier::group on a legacy-shaped row (no `dominant` column).
        let row = pyjson::loads(&format!(
            r#"{{"gene":"{gene}","condition":"Synthetic condition","inheritance":"AR","variant":"{variant}","genotype":"het","significance":"Pathogenic","stars":3}}"#
        ))
        .unwrap();
        if classify_render(&row) == render_carrier::Group::Carrier {
            leaks.push(format!(
                "og-render classified dominant gene {gene} as Group::Carrier"
            ));
        }

        // 2. og-live findings on a summary holding this row in `carrier.carriers` + `clinvar.hits`.
        let summary_str = format!(
            r#"{{
              "sample": "ADV-{idx}",
              "generated_utc": "2026-01-01 00:00 UTC",
              "og_version": "1.0.1",
              "run": {{"declared_sex": "female", "genome_build": "GRCh38"}},
              "databases": {{"clinvar_release": "2026-01-01"}},
              "manifest": [["run", "pipeline_version", "1.0.1"]],
              "not_run": [],
              "not_assessed": [],
              "sections": {{
                "clinvar": {{
                  "state": "ok",
                  "title": "ClinVar",
                  "step": "06",
                  "data": {{
                    "count": 1,
                    "by_stars": {{"0":0,"1":0,"2":0,"3":1,"4":0}},
                    "common": 0,
                    "low_confidence": 0,
                    "hits": [{{
                      "stars": 3, "chrom": "chr1", "pos": {pos}, "ref": "{r}", "alt": "{a}",
                      "genotype": "het", "gene": "{gene}", "significance": "Pathogenic",
                      "review_status": "reviewed by expert panel", "combined_allele": ".",
                      "dp": 35, "gq": 60, "low_confidence": false, "af": 0.0001, "common": false,
                      "rsids": ["rs100{idx}"], "clinvar_condition": "Hereditary cancer syndrome",
                      "cdna": {{"check": "clear", "note": "", "alt_reads": 18, "alt_clipped": 0, "ref_reads": 17, "ref_clipped": 0, "construct": null}}
                    }}]
                  }}
                }},
                "carrier": {{
                  "state": "ok",
                  "title": "Carrier list",
                  "step": "24",
                  "data": {{
                    "carriers": [{{
                      "gene": "{gene}", "condition": "Hereditary syndrome", "inheritance": "AR",
                      "variant": "{variant}", "genotype": "het", "significance": "Pathogenic", "stars": 3
                    }}],
                    "hom_or_hemizygous": [], "uncertain": [], "set_aside": []
                  }}
                }}
              }}
            }}"#
        );
        let root = pyjson::loads(&summary_str).unwrap();
        let views = og_live::results::findings(&root).unwrap();
        if views.iter().any(|v| {
            v.gene.as_deref() == Some(*gene)
                && (v.level == "carrier" || v.text.to_ascii_lowercase().contains("not affected"))
        }) {
            leaks.push(format!(
                "og-live emitted unaffected carrier framing for dominant gene {gene}"
            ));
        }

        // 3. og-facts build on the exact same summary.
        let doc = run_facts_for(&format!("adv-{gene}"), &format!("ADV-{idx}"), &summary_str);
        if let PyValue::Object(top) = &doc
            && let Some(PyValue::Array(facts)) = top.get("facts")
            && facts.iter().any(|f| {
                matches!(f, PyValue::Object(m)
                    if matches!(m.get("gene"), Some(PyValue::Str(g)) if g == gene)
                    && matches!(m.get("category"), Some(PyValue::Str(c)) if c == "carrier"))
            })
        {
            leaks.push(format!(
                "og-facts exported dominant gene {gene} with category == carrier"
            ));
        }

        // 4. og-couple end-to-end CLI screen for dual-mode AR|AD genes on carrier_genes.tsv.
        let couple_condition = match *gene {
            "BRCA1" => Some("Fanconi_anemia"),
            "MUTYH" => Some("MUTYH-related_polyposis"),
            "LDLR" => Some("Homozygous_familial_hypercholesterolemia"),
            _ => None,
        };
        if let Some(cond) = couple_condition {
            let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("og-couple-adv-{gene}"));
            let _ = std::fs::remove_dir_all(&dir);
            std::fs::create_dir_all(&dir).unwrap();
            let ped = dir.join("ped.tsv");
            std::fs::write(&ped, "sample\tsex\tpartner\nA\tfemale\tB\nB\tmale\tA\n").unwrap();
            let vcf_a = dir.join("A_clinvar_hits.vcf");
            let vcf_b = dir.join("B_clinvar_hits.vcf");
            let hdr = concat!(
                "##fileformat=VCFv4.2\n",
                "##INFO=<ID=CLNSIG,Number=.,Type=String,Description=\"sig\">\n",
                "##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description=\"rev\">\n",
                "##INFO=<ID=CLNDN,Number=.,Type=String,Description=\"dn\">\n",
                "##INFO=<ID=GENEINFO,Number=.,Type=String,Description=\"gene\">\n",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"gt\">\n",
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"dp\">\n",
                "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"gq\">\n",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n",
            );
            let rec = format!(
                "chr1\t{pos}\t.\t{r}\t{a}\t60\tPASS\tCLNSIG=Pathogenic;CLNREVSTAT=reviewed_by_expert_panel;CLNDN={cond};GENEINFO={gene}:1\tGT:DP:GQ\t0/1:35:60\n"
            );
            std::fs::write(&vcf_a, format!("{hdr}{rec}")).unwrap();
            std::fs::write(&vcf_b, format!("{}{rec}", hdr.replace("\tA\n", "\tB\n"))).unwrap();
            let out_dir = dir.join("out");
            let argv: Vec<String> = vec![
                "--pedigree".into(),
                ped.to_string_lossy().into_owned(),
                "--genes".into(),
                repo()
                    .join("assets/carrier_genes.tsv")
                    .to_string_lossy()
                    .into_owned(),
                "--clinvar".into(),
                format!("A={}", vcf_a.display()),
                "--clinvar".into(),
                format!("B={}", vcf_b.display()),
                "--out-dir".into(),
                out_dir.to_string_lossy().into_owned(),
            ];
            let mut stdout = Vec::new();
            let mut stderr = Vec::new();
            let rc = og_couple::screen::cli(&argv, &mut stdout, &mut stderr);
            assert_eq!(
                rc,
                0,
                "og couple screen failed for {gene}: {}",
                String::from_utf8_lossy(&stderr)
            );
            let tsv = std::fs::read_to_string(out_dir.join("couple_A_B.tsv")).unwrap();
            let _ = std::fs::remove_dir_all(&dir);
            match tsv.lines().find(|l| l.starts_with(&format!("{gene}\t"))) {
                None => leaks.push(format!(
                    "og-couple produced no row for dual-mode gene {gene} ({cond}); tsv:\n{tsv}"
                )),
                Some(line) => {
                    if !line.contains("can cause a dominant condition") {
                        leaks.push(format!(
                            "og-couple omitted dominant-condition warning for {gene}: {line}"
                        ));
                    }
                }
            }
        }
    }

    // Positive control: pure autosomal-recessive CFTR remains Group::Carrier.
    let cftr_row = pyjson::loads(
        r#"{"gene":"CFTR","condition":"Cystic fibrosis","inheritance":"AR","variant":"chr7:117300000 T>A","genotype":"het","significance":"Pathogenic","stars":3}"#,
    )
    .unwrap();
    if render_carrier::group(&cftr_row, &[], &pairs, false) != render_carrier::Group::Carrier {
        leaks.push("positive AR control CFTR failed to classify as Group::Carrier".to_owned());
    }

    if leaks.is_empty() { Ok(()) } else { Err(leaks) }
}

#[test]
fn downstream_consumers_never_classify_dominant_genes_as_unaffected_ar_carrier() {
    let dominant_panel = [
        "TP53", "BRCA1", "LDLR", "MSH2", "MYBPC3", "LMNA", "MUTYH", "TSC2", "ASCL1",
    ];
    let pairs = MultipleHits::default();
    audit_downstream_consumers(&dominant_panel, |row| {
        render_carrier::group(row, &[], &pairs, false)
    })
    .expect("all downstream consumers must block dominant genes from unaffected AR carrier status");

    // Consumer-level red control: a defective consumer leaking TP53 as Group::Carrier must fail.
    let err = audit_downstream_consumers(&["TP53"], |_| render_carrier::Group::Carrier)
        .expect_err("consumer adversary must fail when a consumer leaks TP53 as Group::Carrier");
    assert!(
        err.iter().any(|e| e.contains("TP53")),
        "expected TP53 leak in consumer adversary failure, got {err:?}"
    );
}
