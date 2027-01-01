//! `og pgx cpic-report`, `og pgx html-warning` and `og pgx step36-outside`.

use crate::guidance::{
    INDETERMINATE_NOTE, drug_guidance, drug_level_phenotype_for, drug_lines, shown_co_genes,
};
use crate::origin::{Origin, origin, verify_pharmcat_pair};
use crate::pyio::{PyErr, basename, load_json};
use crate::report::{
    CYP2C19_REVIEW, CYP2C19_REVIEW_WARNING, CallSource, GeneCall, Parsed, cyp2c19_core_matches,
    cyp2c19_review_call, parse_genes, parse_genes_with_core_hold, related_drugs, text,
};
use crate::sections::{
    NO_CONVERSION, PHENOCONVERSION_GENES, Phenoconversion, called_position_lines,
    compare_with_core_hold, consensus_lines, contraindication_lines, fallback_lines, hit_genes,
    is_plp, passed_not_in_report, phenoconversion, pypgx_warnings_with_noted, stale_lines,
    unconfirm_outside,
};
use crate::status::Status;
use crate::tables::{
    Medication, clinical_clinvar_hits, read_consensus, read_contraindications, read_inhibitors,
    read_medications, read_pypgx_with_marker,
};
use og_clinvar::{
    ARRAY_CALL_SOURCE, ARRAY_REVIEW, OUTSIDE_CALL_SOURCE, UNKNOWN_CALL_SOURCE,
    UNKNOWN_SOURCE_REVIEW, array_source,
};
use og_io::write_atomic;
use og_steps::pypgx_summary::{Cyp2c19Marker, DEFAULT_GQ_FLOOR, cyp2c19_vcf_marker};
use pycompat::csv::Writer;
use pycompat::json::Value;
use std::collections::HashSet;
use std::io::{self, BufRead};
use std::path::Path;

const USAGE: &str = "usage: og pgx cpic-report --sample S --report R.json --outdir DIR
                          [--pypgx S_pypgx_summary.tsv --comparison OUT.tsv
                           | --marker-vcf S.vcf.gz]
                          [--consensus S_pgx_consensus.tsv]
                          [--medications LIST --inhibitors pgx_inhibitors.tsv]
                          [--contraindications pgx_contraindications.tsv
                           [--clinvar-hits S_clinvar_hits.vcf|.tsv]]
                          [--vcf S.vcf.gz | --pharmcat-html S.report.html]
       og pgx html-warning --vcf S.vcf.gz --html S.report.html
       og pgx step36-outside --report R.json
       og pgx origin --dir SAMPLE_DIR --sample S --report R.json [--pipeline P.json]
";

/// What `--help` adds to the usage: each verb in one line.
const VERBS: &str = "
  cpic-report     writes DIR/S_phenotypes.tsv and DIR/S_cpic_recommendations.txt from
                  PharmCAT's report, and with --pypgx and --comparison the PharmCAT/pypgx
                  comparison; --medications, --consensus and --contraindications add sections;
                  --marker-vcf, for an exome (PyPGx does not run), checks CYP2C19 against
                  rs4244285 in the VCF as PyPGx's summary would, or says it was not done;
                  --vcf (PharmCAT's input VCF) marks VCF-derived calls as array calls when its
                  header says it came from a genotyping array, and as of unknown source when
                  its header cannot be read; --pharmcat-html gives PharmCAT's HTML report
                  instead, where html-warning wrote that of the run that made the report
  step36-outside  lists step 36 genes (CYP2D6, HLA-A, HLA-B) with outside entries in the
                  report, including unresolved calls, one per line
  origin          prints whether step 07's report in SAMPLE_DIR/vcf was made from the VCF
                  there now: same, other or unknown (P.json: the pipeline's report)
  html-warning    puts cpic-report's array (or unknown-source) warning at the top of
                  PharmCAT's own HTML report when --vcf, PharmCAT's input VCF, is marked
                  as genotyping array data or its header cannot be read, and records the
                  call source in a comment of the page in every case
  An optional option given as an empty string counts as not given.
";

/// The options of `cpic-report`. An option given as an empty string counts
/// as not given, as the Python's truth tests read it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CpicArgs {
    pub sample: String,
    pub report: String,
    pub outdir: String,
    pub pypgx: Option<String>,
    pub comparison: Option<String>,
    pub consensus: Option<String>,
    pub medications: Option<String>,
    pub inhibitors: Option<String>,
    pub contraindications: Option<String>,
    pub clinvar_hits: Option<String>,
    /// The VCF whose rs4244285 genotype stands in for the marker evidence
    /// of a pypgx summary, when the run skipped pypgx.
    pub marker_vcf: Option<String>,
    /// PharmCAT's input VCF. Its header says whether the genotypes came
    /// from a genotyping array (chip-to-vcf.sh).
    pub vcf: Option<String>,
    /// PharmCAT's own HTML report, beside `report`, for a run whose input VCF
    /// is not at hand: [`html_warning`] records the call source in it.
    pub pharmcat_html: Option<String>,
    /// The `Date:` line (`YYYY-MM-DD`); today in UTC when `None`. Hidden:
    /// for fixed test outputs.
    pub date: Option<String>,
}

/// argparse's refusal: usage and the error on stderr, exit 2.
fn usage_error(msg: &str) -> u8 {
    eprint!("{USAGE}");
    eprintln!("og pgx: error: {msg}");
    2
}

/// `--name VALUE` and `--name=VALUE`, the last one given winning, as
/// argparse reads them.
fn options(args: &[String], names: &[&str]) -> Result<Vec<Option<String>>, String> {
    let mut values = vec![None; names.len()];
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let (key, inline) = match a.split_once('=') {
            Some((k, v)) if k.starts_with("--") => (k, Some(v.to_owned())),
            _ => (a.as_str(), None),
        };
        let Some(k) = names.iter().position(|n| *n == key) else {
            return Err(format!("unrecognized arguments: {a}"));
        };
        let v = match inline {
            Some(v) => v,
            None => match it.next() {
                Some(v) if !v.starts_with("--") || v == "--" => v.clone(),
                _ => return Err(format!("argument {key}: expected one argument")),
            },
        };
        values[k] = Some(v);
    }
    Ok(values)
}

/// `og pgx <verb> [args]`: the exit code.
pub fn main(args: &[String]) -> u8 {
    // A help word after `--` is an argument, as in og's own help rule.
    if args
        .iter()
        .take_while(|a| *a != "--")
        .any(|a| a == "-h" || a == "--help")
    {
        print!("{USAGE}{VERBS}");
        return 0;
    }
    match args.first().map(String::as_str) {
        Some("cpic-report") => {
            const NAMES: [&str; 14] = [
                "--sample",
                "--report",
                "--outdir",
                "--pypgx",
                "--comparison",
                "--consensus",
                "--medications",
                "--inhibitors",
                "--contraindications",
                "--clinvar-hits",
                "--date",
                "--marker-vcf",
                "--vcf",
                "--pharmcat-html",
            ];
            let v = match options(&args[1..], &NAMES) {
                Ok(v) => v,
                Err(e) => return usage_error(&e),
            };
            let missing: Vec<&str> = NAMES[..3]
                .iter()
                .zip(&v)
                .filter(|(_, v)| v.is_none())
                .map(|(n, _)| *n)
                .collect();
            if !missing.is_empty() {
                return usage_error(&format!(
                    "the following arguments are required: {}",
                    missing.join(", ")
                ));
            }
            let given = |i: usize| v[i].clone().filter(|s| !s.is_empty());
            let a = CpicArgs {
                sample: v[0].clone().unwrap_or_default(),
                report: v[1].clone().unwrap_or_default(),
                outdir: v[2].clone().unwrap_or_default(),
                pypgx: given(3),
                comparison: given(4),
                consensus: given(5),
                medications: given(6),
                inhibitors: given(7),
                contraindications: given(8),
                clinvar_hits: given(9),
                date: given(10),
                marker_vcf: given(11),
                vcf: given(12),
                pharmcat_html: given(13),
            };
            if a.vcf.is_some() && a.pharmcat_html.is_some() {
                return usage_error("--vcf and --pharmcat-html do not go together");
            }
            if a.marker_vcf.is_some() && a.pypgx.is_some() {
                return usage_error(
                    "--marker-vcf goes without --pypgx: the summary holds the marker evidence",
                );
            }
            if a.medications.is_some() && a.inhibitors.is_none() {
                return usage_error("--medications needs --inhibitors (assets/pgx_inhibitors.tsv)");
            }
            if a.clinvar_hits.is_some() && a.contraindications.is_none() {
                return usage_error(
                    "--clinvar-hits needs --contraindications (assets/pgx_contraindications.tsv)",
                );
            }
            if let Some(d) = &a.date
                && !is_iso_date(d)
            {
                return usage_error(&format!("argument --date: not a YYYY-MM-DD date: {d}"));
            }
            cpic_report(&a)
        }
        Some("html-warning") => match options(&args[1..], &["--vcf", "--html"]) {
            Ok(v) => match (&v[0], &v[1]) {
                (Some(vcf), Some(html)) => html_warning(vcf, html),
                _ => usage_error("the following arguments are required: --vcf, --html"),
            },
            Err(e) => usage_error(&e),
        },
        Some("step36-outside") => match options(&args[1..], &["--report"]) {
            Ok(v) => match &v[0] {
                Some(report) => step36_outside(report),
                None => usage_error("the following arguments are required: --report"),
            },
            Err(e) => usage_error(&e),
        },
        Some("origin") => {
            let v = match options(&args[1..], &["--dir", "--sample", "--report", "--pipeline"]) {
                Ok(v) => v,
                Err(e) => return usage_error(&e),
            };
            let [Some(dir), Some(sample), Some(report), pipeline] = v.as_slice() else {
                return usage_error("--dir, --sample and --report are required");
            };
            let pipeline = pipeline.as_deref().filter(|p| !p.is_empty()).map(Path::new);
            match origin(Path::new(dir), sample, Path::new(report), pipeline) {
                Ok(o) => {
                    println!(
                        "{}",
                        match o {
                            Origin::Same => "same",
                            Origin::Other => "other",
                            Origin::Unknown => "unknown",
                        }
                    );
                    0
                }
                Err(e) => {
                    eprintln!("og pgx origin: {report}: {e}");
                    1
                }
            }
        }
        Some(other) => usage_error(&format!("unknown pgx tool '{other}'")),
        None => usage_error("the following arguments are required: pgx tool"),
    }
}

fn is_iso_date(d: &str) -> bool {
    let b = d.as_bytes();
    b.len() == 10
        && b[4] == b'-'
        && b[7] == b'-'
        && b.iter()
            .enumerate()
            .all(|(i, c)| i == 4 || i == 7 || c.is_ascii_digit())
}

/// Last second of year 9999 (`9999-12-31T23:59:59Z`), the upper bound for the
/// four-digit `YYYY-MM-DD` date format checked by `is_iso_date`.
const MAX_ISO_DATE_EPOCH_SECS: u64 = 253_402_300_799;

/// Resolves the UTC timestamp used for `today_utc`: prefers a valid numeric
/// `SOURCE_DATE_EPOCH` within the four-digit year range (matching `og-steps`
/// consumer export and `scripts/ci/oracle-diff.sh`) and falls back to `now_secs`.
fn resolve_utc_secs(epoch_env: Option<&str>, now_secs: u64) -> u64 {
    epoch_env
        .and_then(|v| v.trim().parse::<u64>().ok())
        .filter(|&secs| secs <= MAX_ISO_DATE_EPOCH_SECS)
        .unwrap_or(now_secs)
}

/// Today's date in UTC, `YYYY-MM-DD` (honoring `SOURCE_DATE_EPOCH` when set so
/// proof hashes of the recommendations text remain deterministic across dates).
fn today_utc() -> String {
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    let env_val = std::env::var("SOURCE_DATE_EPOCH").ok();
    utc_date_from_secs(resolve_utc_secs(env_val.as_deref(), now))
}

fn utc_date_from_secs(secs: u64) -> String {
    let days = i64::try_from(secs / 86_400).unwrap_or(0);
    // Howard Hinnant's civil_from_days.
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + i64::from(month <= 2);
    format!("{year:04}-{month:02}-{day:02}")
}

/// The rows as Python's `csv.writer(f, delimiter="\t", lineterminator="\n")`.
fn tsv<R, I>(rows: R) -> Vec<u8>
where
    R: IntoIterator<Item = I>,
    I: IntoIterator,
    I::Item: AsRef<str>,
{
    let mut w = Writer::new(Vec::new(), '\t');
    for r in rows {
        // Writing to a Vec cannot fail.
        let _ = w.write_row(r);
    }
    w.into_inner()
}

/// Exit 1 with `what` and the error, for a write that failed.
fn write_failed(path: &Path, e: &io::Error) -> u8 {
    eprintln!("ERROR: could not write {}: {e}", path.display());
    1
}

/// The report that says the parse failed, never an all-clear, and an empty
/// phenotypes table.
fn write_failure(a: &CpicArgs, date: &str, why: &str) -> io::Result<()> {
    let dir = Path::new(&a.outdir);
    let body = format!(
        "Pharmacogenomic Drug Recommendations\n=====================================\nSample: {}\nDate: {date}\n\n\
         !! PARSING FAILED -- RESULTS CANNOT BE TRUSTED !!\n{why}\n\
         This is NOT a clean result. Confirm pharmacogenomic calls with clinical testing,\n\
         and report this as a pipeline bug (likely a PharmCAT output-format change).\n",
        a.sample
    );
    let proof_path = dir.join(format!("{}_cpic.proof", a.sample));
    let _ = std::fs::remove_file(&proof_path);
    write_atomic(
        dir.join(format!("{}_cpic_recommendations.txt", a.sample)),
        body.as_bytes(),
    )?;
    write_atomic(
        dir.join(format!("{}_phenotypes.tsv", a.sample)),
        b"Gene\tDiplotype\tPhenotype\tStatus\n",
    )
}

/// `-` repeated 72 times, the rule under each heading.
fn rule() -> String {
    "-".repeat(72)
}

/// The medication list and its phenoconversion, or why there is none.
struct Medications {
    meds: Vec<Medication>,
    error: Option<PyErr>,
    conversion: Phenoconversion,
}

fn medications(
    a: &CpicArgs,
    calls: &[GeneCall],
    guidance: &crate::guidance::GuidanceMap,
    related: &std::collections::HashMap<String, Vec<String>>,
) -> Medications {
    let empty = || Phenoconversion {
        column: std::collections::HashMap::new(),
        lines: Vec::new(),
    };
    let (Some(list), Some(inhibitors)) = (&a.medications, &a.inhibitors) else {
        return Medications {
            meds: Vec::new(),
            error: None,
            conversion: empty(),
        };
    };
    let run = || -> Result<(Vec<Medication>, Phenoconversion), PyErr> {
        let meds = read_medications(list)?;
        let inhibitors = read_inhibitors(inhibitors)?;
        let conversion = phenoconversion(calls, &meds, &inhibitors, guidance, related)?;
        Ok((meds, conversion))
    };
    match run() {
        Ok((meds, conversion)) => Medications {
            meds,
            error: None,
            conversion,
        },
        Err(e) => {
            // Opt-in and beside the report: say why it is missing, never fail the step.
            eprintln!(
                "WARNING: could not read the medication list or the inhibitor table ({e}); no phenotype is converted"
            );
            Medications {
                meds: Vec::new(),
                error: Some(e),
                conversion: empty(),
            }
        }
    }
}

/// What an empty contraindication screen did not check.
const CONTRA_SCOPE: &str = "  This is not a test for these disorders: copy-number changes, variants ClinVar does not list, and positions the data did not read are not checked.";

/// The `Drug Contraindications From Disease Variants` section: the
/// contraindication table against step 06's ClinVar hits. Never fails the
/// step: an unreadable file is said in the section.
fn contraindication_section(a: &CpicArgs, table_path: &str) -> Vec<String> {
    let mut out = vec![
        "Drug Contraindications From Disease Variants (ClinVar hits, step 06):".to_owned(),
        rule(),
        String::new(),
    ];
    let table = match read_contraindications(table_path) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("WARNING: could not read the contraindication table ({e})");
            out.extend([
                format!("  Could not read the contraindication table ({e})."),
                String::new(),
            ]);
            return out;
        }
    };
    let mut genes: Vec<&str> = Vec::new();
    for r in &table {
        if !genes.contains(&r.gene.as_str()) {
            genes.push(&r.gene);
        }
    }
    let target_genes: HashSet<_> = genes.iter().copied().collect();
    let genes = genes.join(", ");
    let Some(hits_path) = &a.clinvar_hits else {
        out.extend([
            "  Not checked: no current ClinVar hits table (step 06, or clinvar in --tools, did not run, or its table is older than the VCF)."
                .to_owned(),
            format!("  Genes it would check: {genes}."),
            String::new(),
        ]);
        return out;
    };
    let (hits, held, array) = match clinical_clinvar_hits(hits_path, &a.sample) {
        Ok(h) => h,
        Err(e) => {
            eprintln!("WARNING: could not read the ClinVar hits table ({e})");
            out.extend([
                format!("  Could not read the ClinVar hits table ({e})."),
                format!("  Not checked: {genes}. Run step 06 again, then this step."),
                String::new(),
            ]);
            return out;
        }
    };
    let held = held
        .iter()
        .filter(|hit| {
            is_plp(hit.clnsig.as_deref())
                && hit_genes(hit.geneinfo.as_deref())
                    .iter()
                    .any(|gene| target_genes.contains(gene.as_str()))
        })
        .count();
    if held > 0 {
        out.push(format!(
            "  {held} ClinVar hit(s) need clinical confirmation before use in drug guidance. See step 06 for the calls."
        ));
    }
    // The phenoconversion section already says when the list is unreadable.
    let med_names: HashSet<String> = a
        .medications
        .as_deref()
        .and_then(|m| read_medications(m).ok())
        .map(|m| m.into_iter().flat_map(|m| m.names).collect())
        .unwrap_or_default();
    let found = contraindication_lines(&hits, &table, &med_names);
    if found.is_empty() {
        let result = if held == 0 {
            format!(
                "  No ClinVar pathogenic or likely pathogenic variant was found among the called variants in {genes}."
            )
        } else {
            format!(
                "  No ClinVar hit with sufficient call evidence for the drug screen in {genes}."
            )
        };
        out.push(result);
        if array {
            out.push("  Input: genotyping array.".to_owned());
        }
        // A negative screen is not a negative test for these disorders.
        out.extend([CONTRA_SCOPE.to_owned(), String::new()]);
        return out;
    }
    out.extend(found);
    out.extend(
        [
            "  In a recessive gene a WARNING needs both copies changed or two variants in the gene.",
            "  Two variants are not phased here: on the same copy they make a carrier. One variant",
            "  in a recessive gene gives a NOTE: a carrier, not a patient, unless a second variant",
            "  was missed. Whether a line applies depends on the disorder the gene causes.",
            "  Review it with your clinician before taking or stopping the drug.",
            "",
        ]
        .map(str::to_owned),
    );
    out
}

/// The section of a run that skipped pypgx: what the VCF's rs4244285 says
/// about CYP2C19, or that nothing checked it, and what else was not done.
fn marker_section(marker: &Result<Cyp2c19Marker, String>, calls: &[GeneCall]) -> Vec<String> {
    let cyp2c19 = calls.iter().find(|c| c.gene == "CYP2C19");
    let outcome = match cyp2c19 {
        Some(c) if !c.called && c.phenotype == CYP2C19_REVIEW => {
            "CYP2C19 is held for review (Uncallable Genes, above)."
        }
        Some(c) if c.called => "PharmCAT's CYP2C19 result agrees with it.",
        _ => "PharmCAT has no CYP2C19 result to check against it.",
    };
    let mut out = vec![
        "CYP2C19 Marker Check Without pypgx:".to_owned(),
        rule(),
        String::new(),
    ];
    out.push(match marker {
        Ok(Cyp2c19Marker::Dosage(n)) => format!(
            "  The VCF has {n} rs4244285-A {} (the *2 variant). {outcome}",
            if *n == 1 { "copy" } else { "copies" }
        ),
        Ok(Cyp2c19Marker::Unresolved) => format!(
            "  The VCF's rs4244285 genotype (the *2 variant) is incomplete, conflicting or of low quality. {outcome}"
        ),
        Ok(Cyp2c19Marker::NotRead) => {
            "  NOT DONE: the VCF has no usable genotype at rs4244285 (the *2 variant), so nothing but PharmCAT itself checked CYP2C19."
                .to_owned()
        }
        Err(e) => format!(
            "  NOT DONE: could not read the VCF ({e}), so nothing but PharmCAT itself checked CYP2C19."
        ),
    });
    out.extend(
        [
            "  pypgx (step 32) did not run: its copy-number model needs a whole genome. Its own",
            "  star-allele and copy-number calls were not made, so no gene's PharmCAT result here",
            "  was compared with a second caller.",
            "",
        ]
        .map(str::to_owned),
    );
    out
}

/// Where the genotypes of PharmCAT's input VCF came from, as its header or
/// the record of its run says.
#[derive(Clone, Copy, PartialEq, Eq)]
enum InputSource {
    /// No `--vcf`, or a header with no array mark.
    Unmarked,
    /// A header from a genotyping array (scripts/chip-to-vcf.sh).
    Array,
    /// A `--vcf` whose header could not be read to its `#CHROM` line.
    Unknown,
    /// A `--pharmcat-html` with no readable record that is this report's.
    Unrecorded,
}

impl InputSource {
    /// The `Call_source` value and the note on `call`; none when unmarked.
    /// Only a call PharmCAT made from the VCF (`callSource` `MATCHER`) has
    /// the VCF's source. Of a call with no `callSource`, or one this reader
    /// does not know, nothing says that the VCF gave it.
    fn label(self, call: &GeneCall) -> Option<(&'static str, &'static str)> {
        match (self, call.source) {
            (InputSource::Unmarked, _) => None,
            _ if call.outside => Some((OUTSIDE_CALL_SOURCE, "")),
            (InputSource::Array, CallSource::Matcher) => Some((ARRAY_CALL_SOURCE, ARRAY_REVIEW)),
            _ => Some((UNKNOWN_CALL_SOURCE, UNKNOWN_SOURCE_REVIEW)),
        }
    }

    /// The name of the source in PharmCAT's HTML report ([`RECORD`]).
    fn record(self) -> &'static str {
        match self {
            InputSource::Unmarked => "unmarked",
            InputSource::Array => "array",
            InputSource::Unknown | InputSource::Unrecorded => "unknown",
        }
    }

    /// The source `html_warning` recorded in the HTML report of the run that
    /// made `report`. The page must be the one that step 07's record
    /// (`S.report.pair.tsv`) pairs with the report: a page of another run says
    /// nothing of this one.
    fn recorded(html: &str, report: &[u8]) -> InputSource {
        let source = || {
            let page = std::fs::read(html).ok()?;
            let pair = std::fs::read(format!("{}.pair.tsv", html.strip_suffix(".html")?)).ok()?;
            verify_pharmcat_pair(&pair, report, &page)?;
            let page = String::from_utf8(page).ok()?;
            let (_, rest) = page.split_once(RECORD)?;
            [
                InputSource::Unmarked,
                InputSource::Array,
                InputSource::Unknown,
            ]
            .into_iter()
            .find(|s| rest.starts_with(&format!("{} -->", s.record())))
        };
        source().unwrap_or(InputSource::Unrecorded)
    }
}

/// Whether the header of PharmCAT's input VCF says its genotypes come from
/// a genotyping array, as step 06 reads it. `None` when the file ends
/// before the `#CHROM` line, so the whole header was not read.
fn array_input(path: &str) -> io::Result<Option<bool>> {
    let mut array = false;
    for line in og_io::open(path)?.lines() {
        let line = line?;
        if !line.starts_with("##") {
            return Ok(line.starts_with("#CHROM").then_some(array));
        }
        array |= array_source(&line);
    }
    Ok(None)
}

/// The report's header line for array input. A `WARNING:` line, so the
/// summary and the reports carry it.
const ARRAY_WARNING: &str = "WARNING: The input VCF holds genotyping array (chip) calls. Every VCF-derived gene result and its drug guidance below is a genotyping array call (outside calls from a BAM, marked [outside call], come from their own callers): an array can miss the rare variants that define many alleles, and a rare variant it reports is often not there. Confirm with clinical testing before acting on any of them.";

/// The report's header line when the input VCF's header could not be read.
const UNKNOWN_SOURCE_WARNING: &str = "WARNING: The header of the input VCF could not be read, so this report cannot tell whether its calls come from a genotyping array (chip). Outside calls from a BAM (marked [outside call]) come from their own callers; if the VCF may come from a chip, confirm every VCF-derived gene result and drug line below with clinical testing before acting on any of them.";

/// The report's header line when PharmCAT's HTML report has no record of the
/// source.
const UNRECORDED_SOURCE_WARNING: &str = "WARNING: Nothing records whether the calls of this PharmCAT report come from a genotyping array (chip): the PharmCAT HTML report beside it has no call-source record that belongs to it. Outside calls from a BAM (marked [outside call]) come from their own callers; if the calls may come from a chip, confirm every VCF-derived gene result and drug line below with clinical testing before acting on any of them.";

/// The array warning as PharmCAT's own HTML report shows it. That page has no
/// `[outside call]` mark, so the genes are named.
const ARRAY_HTML_WARNING: &str = "WARNING: The input VCF holds genotyping array (chip) calls. Every gene result on this page that comes from the VCF, and its drug guidance, is a genotyping array call (calls made from a BAM, such as CYP2D6, HLA-A, HLA-B and MT-RNR1, come from their own callers): an array can miss the rare variants that define many alleles, and a rare variant it reports is often not there. Confirm with clinical testing before acting on any of them.";

/// The unknown-source warning as PharmCAT's own HTML report shows it.
const UNKNOWN_SOURCE_HTML_WARNING: &str = "WARNING: The header of the input VCF could not be read, so this report cannot tell whether its calls come from a genotyping array (chip). Calls made from a BAM, such as CYP2D6, HLA-A, HLA-B and MT-RNR1, come from their own callers. If the VCF may come from a chip, confirm every gene result and drug recommendation on this page that comes from the VCF with clinical testing before acting on any of them.";

/// The id of the warning `html-warning` puts in PharmCAT's HTML report.
const HTML_WARNING_ID: &str = "og-call-source-warning";

/// How the comment starts that `html-warning` writes in PharmCAT's HTML
/// report: then the source ([`InputSource::record`]) and ` -->`.
const RECORD: &str = "<!-- og-call-source: ";

/// `og pgx html-warning`: PharmCAT's own HTML report shows the same
/// diplotypes and drug recommendations as step 27, so it gets the same
/// warning at its top (after the `<body>` tag) when PharmCAT's input VCF is
/// marked as genotyping array data or its header cannot be read. An
/// unmarked header leaves what the page shows as it is. In every case a
/// comment records the source (`RECORD`), which step 27 reads when the VCF
/// beside a report can be another one. A report that already has the record
/// is not changed again. Exit 1 when the report cannot be
/// read or written. The messages name no file: the names carry the sample.
pub fn html_warning(vcf: &str, html: &str) -> u8 {
    let (source, warning) = match array_input(vcf) {
        Ok(Some(false)) => (InputSource::Unmarked, None),
        Ok(Some(true)) => (InputSource::Array, Some(ARRAY_HTML_WARNING)),
        Ok(None) | Err(_) => {
            eprintln!(
                "WARNING: the header of PharmCAT's input VCF could not be read; its HTML report is marked as of unknown call source"
            );
            (InputSource::Unknown, Some(UNKNOWN_SOURCE_HTML_WARNING))
        }
    };
    let page = match std::fs::read_to_string(html) {
        Ok(p) => p,
        Err(e) => {
            eprintln!("og pgx html-warning: cannot read PharmCAT's HTML report ({e})");
            return 1;
        }
    };
    if page.contains(RECORD) {
        return 0;
    }
    let banner = warning.map_or_else(String::new, |warning| {
        let text = warning
            .replace('&', "&amp;")
            .replace('<', "&lt;")
            .replace('>', "&gt;");
        format!(
            "<div id=\"{HTML_WARNING_ID}\" role=\"alert\" style=\"border:3px solid #b00020;background:#fdecea;color:#5f0010;padding:1em 1.25em;margin:1em;font:bold 1.05em/1.4 sans-serif\">{text}</div>"
        )
    });
    let banner = format!("{banner}{RECORD}{} -->", source.record());
    // After the `<body ...>` tag; at the start when there is none.
    let at = page
        .to_ascii_lowercase()
        .find("<body")
        .and_then(|b| page[b..].find('>').map(|e| b + e + 1))
        .unwrap_or(0);
    let out = format!("{}{banner}{}", &page[..at], &page[at..]);
    match write_atomic(Path::new(html), out.as_bytes()) {
        Ok(()) => {
            if warning.is_some() {
                println!("PharmCAT's HTML report: marked with the call-source warning");
            }
            0
        }
        Err(e) => {
            eprintln!("og pgx html-warning: cannot write PharmCAT's HTML report ({e})");
            1
        }
    }
}

/// `og pgx cpic-report`: `DIR/S_phenotypes.tsv`, `DIR/S_cpic_recommendations.txt`
/// and, with `--pypgx` and `--comparison`, the PharmCAT/pypgx comparison.
/// Exit 1 when the report cannot be read or yields no gene, after writing a
/// report that says so: a report that parses to nothing is a format change,
/// never an all-clear.
pub fn cpic_report(a: &CpicArgs) -> u8 {
    let date = a.date.clone().unwrap_or_else(today_utc);
    let dir = Path::new(&a.outdir);
    if let Err(e) = std::fs::create_dir_all(dir) {
        eprintln!("ERROR: could not create {}: {e}", a.outdir);
        return 1;
    }
    let (report_bytes, data) = match crate::pyio::load_json_with_bytes(&a.report) {
        Ok(pair) => pair,
        Err(e) => {
            let why = format!("Could not read {}: {}", a.report, e.msg);
            if let Err(w) = write_failure(a, &date, &why) {
                return write_failed(dir, &w);
            }
            eprintln!(
                "ERROR: could not read PharmCAT report {}: {}",
                a.report, e.msg
            );
            return 1;
        }
    };
    let (parsed, mut held_comparison_call) = parse_genes_with_core_hold(&data);
    let mut calls = match parsed {
        Parsed::Ok(c) => c,
        failed => {
            let (status, why) = match failed {
                Parsed::UnknownFormat => (
                    "UNKNOWN_FORMAT",
                    "The report has no gene results in any known layout.",
                ),
                Parsed::TooDeep => (
                    "TOO_DEEP",
                    "The report nests its gene section deeper than this version reads, so no gene result is taken from it.",
                ),
                _ => (
                    "PARSE_EMPTY",
                    "The report's gene section was recognised but no gene diplotype could be read.",
                ),
            };
            if let Err(w) = write_failure(a, &date, why) {
                return write_failed(dir, &w);
            }
            eprintln!(
                "ERROR: {status}: no gene parsed from {}; refusing to write an all-clear report",
                a.report
            );
            return 1;
        }
    };
    // The review hold on CYP2C19 stands in for a call PharmCAT read from the
    // VCF, so it keeps that call's source.
    if held_comparison_call
        .as_ref()
        .is_some_and(|held| held.source == CallSource::Matcher)
        && let Some(held) = calls
            .iter_mut()
            .find(|c| c.gene == "CYP2C19" && c.source == CallSource::Unknown)
    {
        held.source = CallSource::Matcher;
    }
    let mut guidance = drug_guidance(&data);
    let related = related_drugs(&data);
    let input_source = if let Some(html) = &a.pharmcat_html {
        let source = InputSource::recorded(html, &report_bytes);
        if source == InputSource::Unrecorded {
            eprintln!(
                "WARNING: --pharmcat-html has no call-source record of this PharmCAT report; every VCF-derived call is marked as of unknown source"
            );
        }
        source
    } else {
        match a.vcf.as_deref().map(array_input) {
            None | Some(Ok(Some(false))) => InputSource::Unmarked,
            Some(Ok(Some(true))) => InputSource::Array,
            Some(Ok(None)) => {
                eprintln!(
                    "WARNING: --vcf ends before its #CHROM line; every VCF-derived call is marked as of unknown source"
                );
                InputSource::Unknown
            }
            Some(Err(_)) => {
                eprintln!(
                    "WARNING: could not read the header of --vcf; every VCF-derived call is marked as of unknown source"
                );
                InputSource::Unknown
            }
        }
    };

    let mut consensus = Vec::new();
    let mut consensus_error = None;
    if let Some(path) = &a.consensus {
        match read_consensus(path) {
            Ok(c) => consensus = c,
            Err(e) => {
                eprintln!("WARNING: could not read the consensus table {path} ({e})");
                consensus_error = Some(e);
            }
        }
    }
    let held_back: HashSet<String> = consensus
        .iter()
        .filter(|r| !r.passed)
        .map(|r| r.gene.clone())
        .collect();
    // Without `--consensus` the table is empty, and an empty table confirms
    // no outside call of a step 36 gene: the report may be older than the
    // step 36 run whose table is gone. An outside call of another gene
    // (MT-RNR1 from step 20) is not step 36's and stays.
    let stale = unconfirm_outside(&mut calls, &consensus);
    // A withdrawn outside call also withdraws the guidance PharmCAT chose
    // with it for another gene (phenytoin under CYP2C9 needs HLA-B).
    let withdrawn: std::collections::BTreeSet<String> =
        stale.iter().map(|&i| calls[i].gene.clone()).collect();
    crate::guidance::strip_blocked_unscoped_messages(&mut guidance, &calls);
    crate::guidance::withdraw_dependent(&mut guidance, &withdrawn);
    let calls_snapshot = calls.clone();
    for c in &mut calls {
        if let Some(p) = drug_level_phenotype_for(c, &calls_snapshot, &guidance) {
            c.phenotype = p;
            c.note = Some(INDETERMINATE_NOTE);
        }
    }

    let mut pypgx = std::collections::HashMap::new();
    let mut pypgx_error = None;
    let mut pypgx_core_dosage = None;
    if let Some(path) = &a.pypgx {
        match read_pypgx_with_marker(path) {
            Ok((p, dosage)) => {
                pypgx = p;
                pypgx_core_dosage = dosage;
            }
            Err(e) => {
                // The CPIC report does not depend on pypgx: write it, say
                // why the comparison is missing, and write no comparison.
                eprintln!(
                    "WARNING: could not read the pypgx summary {path} ({e}); no PharmCAT/pypgx comparison is made"
                );
                pypgx_error = Some(e);
            }
        }
    }
    let mut pypgx_review =
        crate::tables::pypgx_call(&pypgx, "CYP2C19").is_some_and(|p| p.phenotype == CYP2C19_REVIEW);
    // Without a pypgx summary the VCF's marker takes its place in the check.
    let marker = a.marker_vcf.as_deref().map(|path| {
        cyp2c19_vcf_marker(path, DEFAULT_GQ_FLOOR).map_err(|e| {
            eprintln!("WARNING: could not read CYP2C19 rs4244285 in {path} ({e})");
            e.to_string()
        })
    });
    match marker {
        Some(Ok(Cyp2c19Marker::Dosage(copies))) => pypgx_core_dosage = Some(copies),
        Some(Ok(Cyp2c19Marker::Unresolved)) => pypgx_review = true,
        _ => {}
    }
    // Zero verified A copies leave nothing for a PharmCAT no-call to explain.
    let zero_only = !pypgx_review && pypgx_core_dosage == Some(0);
    if pypgx_core_dosage.is_some() || pypgx_review {
        match calls.iter_mut().find(|call| call.gene == "CYP2C19") {
            // parse_genes already checks that the PharmCAT diplotype
            // accounts for the dosage of its own observed marker.
            Some(call)
                if call.called
                    && !call.ambiguous()
                    && pypgx_core_dosage
                        .is_some_and(|copies| cyp2c19_core_matches(&data, copies)) => {}
            Some(call) if zero_only && !call.called => {}
            Some(call) => {
                let was_undoc = call.undocumented;
                let undoc_sites = call.undocumented_sites.clone();
                let source = std::mem::replace(call, cyp2c19_review_call());
                // The held call is still the one PharmCAT read from the VCF.
                if source.source == CallSource::Matcher {
                    call.source = source.source;
                }
                if was_undoc {
                    call.diplotype = "Unknown/Unknown".to_owned();
                    call.labels = vec!["Unknown/Unknown".to_owned()];
                    call.undocumented = true;
                    call.undocumented_sites = undoc_sites;
                    held_comparison_call = None;
                } else if source.called && !source.ambiguous() {
                    held_comparison_call = Some(source);
                }
            }
            // No PharmCAT entry: add an ordinary no-call, so pypgx's call
            // still gets its warning and drug list.
            None if zero_only => calls.push(GeneCall::single(
                "CYP2C19".to_owned(),
                "Unknown/Unknown".to_owned(),
                "No Result".to_owned(),
                false,
            )),
            None => calls.push(cyp2c19_review_call()),
        }
    }
    let meds = medications(a, &calls, &guidance, &related);

    // The phenotypes table: the converted phenotype beside the genotype
    // one, never in its place.
    // Array or unknown-source input adds a last column, Call_source, so the
    // table itself says where every call came from.
    let with_source = |mut head: Vec<String>, rows: Vec<Vec<String>>| {
        if input_source != InputSource::Unmarked {
            head.push("Call_source".to_owned());
            tsv(
                std::iter::once(head).chain(rows.into_iter().zip(&calls).map(|(mut row, c)| {
                    let source = input_source.label(c).map_or("", |(value, _)| value);
                    row.push(source.to_owned());
                    row
                })),
            )
        } else {
            tsv(std::iter::once(head).chain(rows))
        }
    };
    let table = if meds.meds.is_empty() {
        let head = vec!["Gene", "Diplotype", "Phenotype", "Status"]
            .into_iter()
            .map(str::to_owned)
            .collect::<Vec<_>>();
        with_source(
            head,
            calls
                .iter()
                .map(|c| {
                    vec![
                        c.gene.clone(),
                        c.diplotype.clone(),
                        c.shown(),
                        c.status().to_string(),
                    ]
                })
                .collect(),
        )
    } else {
        let head = [
            "Gene",
            "Diplotype",
            "Phenotype",
            "Status",
            "Phenoconverted_phenotype",
        ]
        .map(str::to_owned)
        .to_vec();
        with_source(
            head,
            calls
                .iter()
                .map(|c| {
                    let conv = meds
                        .conversion
                        .column
                        .get(c.gene.as_str())
                        .map_or(NO_CONVERSION, String::as_str);
                    vec![
                        c.gene.clone(),
                        c.diplotype.clone(),
                        c.shown(),
                        c.status().to_string(),
                        conv.to_owned(),
                    ]
                })
                .collect(),
        )
    };

    let version = match crate::report::field(&data, "pharmcatVersion") {
        Some(v) => text(v),
        None => String::new(),
    };
    let source = format!(
        "Source: PharmCAT {version} report ({})",
        basename(&a.report)
    );
    let mut lines: Vec<String> = vec![
        "Pharmacogenomic Drug Recommendations".to_owned(),
        "=====================================".to_owned(),
        format!("Sample: {}", a.sample),
        format!("Date: {date}"),
        pycompat::text::rstrip(&source, None).to_owned(),
    ];
    match input_source {
        InputSource::Unmarked => {}
        InputSource::Array => lines.push(ARRAY_WARNING.to_owned()),
        InputSource::Unknown => lines.push(UNKNOWN_SOURCE_WARNING.to_owned()),
        InputSource::Unrecorded => lines.push(UNRECORDED_SOURCE_WARNING.to_owned()),
    }
    lines.extend([
        String::new(),
        "Gene Results:".to_owned(),
        rule(),
        format!("{:<12} {:<30} Phenotype", "Gene", "Diplotype"),
    ]);
    for c in &calls {
        let outside = if c.outside { "  [outside call]" } else { "" };
        let src = match input_source.label(c) {
            Some((_, review)) if !review.is_empty() => format!("  [{review}]"),
            _ => String::new(),
        };
        lines.push(format!(
            "{:<12} {:<30} {}{outside}{src}",
            c.gene,
            c.diplotype,
            c.shown()
        ));
    }
    let genes = PHENOCONVERSION_GENES.join(", ");
    if let Some(list) = &a.medications {
        lines.extend([
            String::new(),
            format!("Medications and Phenoconversion ({genes}):"),
            rule(),
            String::new(),
        ]);
        if let Some(e) = &meds.error {
            lines.push(format!(
                "  Could not read the medication list or the inhibitor table ({e})."
            ));
            lines.push("  No phenotype is converted.".to_owned());
        } else if meds.meds.is_empty() {
            lines
                .push("  The medication list names no drug: no phenotype is converted.".to_owned());
        } else {
            let n = meds.meds.len();
            lines.push(format!(
                "  Medication list: {} ({n} line{}).",
                basename(list),
                if n == 1 { "" } else { "s" }
            ));
            if meds.conversion.lines.is_empty() {
                lines.push(format!(
                    "  No drug on the list is an inhibitor of {genes} in the inhibitor table."
                ));
            } else {
                lines.extend(meds.conversion.lines.iter().cloned());
            }
            lines.extend(
                [
                    "  The genotype phenotype in the table above is unchanged. A phenoconverted phenotype",
                    "  holds while the inhibitor is taken, and it can last after the last dose: about",
                    "  5 weeks for fluoxetine, by its FDA label. A drug you stopped is not on the list and",
                    "  gets no conversion here: tell your clinician about recent use.",
                    "  This is an aid for your clinician, not advice.",
                ]
                .map(str::to_owned),
            );
        }
    }
    lines.extend([
        String::new(),
        "Affected Medications:".to_owned(),
        rule(),
        String::new(),
    ]);
    let by_status = |s: Status| calls.iter().filter(move |c| c.status() == s);
    let contra = a
        .contraindications
        .as_deref()
        .map(|t| contraindication_section(a, t))
        .unwrap_or_default();
    let listed: Vec<&GeneCall> = by_status(Status::NonNormal).collect();
    for c in &listed {
        lines.push(format!("  {} -- {}:", c.gene, c.shown()));
        lines.push(format!("    Diplotype: {}", c.diplotype));
        let source = input_source.label(c).map(|(value, _)| value);
        if source == Some(ARRAY_CALL_SOURCE) {
            lines.push(
                "    Unverified: a genotyping array call. Confirm with clinical testing before acting on the guidance below."
                    .to_owned(),
            );
        } else if source == Some(UNKNOWN_CALL_SOURCE) {
            lines.push(
                "    Unverified: the call source is not known. Confirm with clinical testing before acting on the guidance below."
                    .to_owned(),
            );
        }
        // A joint recommendation also rests on the co-gene's call, whose
        // source can be a weaker one than this gene's.
        if source.is_some_and(|s| s != UNKNOWN_CALL_SOURCE) {
            let shown = shown_co_genes(c, &calls, &guidance);
            for (value, from) in [
                (ARRAY_CALL_SOURCE, "VCF-derived genotyping array call(s)"),
                (UNKNOWN_CALL_SOURCE, "call(s) of unknown source"),
            ] {
                let names: Vec<&str> = shown
                    .iter()
                    .filter(|other| {
                        source != Some(value)
                            && input_source.label(other).is_some_and(|(v, _)| v == value)
                    })
                    .map(|other| other.gene.as_str())
                    .collect();
                if !names.is_empty() {
                    lines.push(format!(
                        "    Unverified: joint drug guidance below also rests on {from} ({}). Confirm with clinical testing before acting on it.",
                        names.join(", ")
                    ));
                }
            }
        }
        lines.extend(drug_lines(c, &calls, &guidance, &related));
        lines.push(
            "    Action: Consult CPIC guidelines at https://cpicpgx.org/guidelines/".to_owned(),
        );
        lines.push(String::new());
    }
    if listed.is_empty() {
        lines.extend([
            "  No gene with a non-normal phenotype.".to_owned(),
            String::new(),
        ]);
    }
    lines.extend(contra);

    let ambiguous: Vec<&GeneCall> = by_status(Status::Ambiguous).collect();
    if !ambiguous.is_empty() {
        lines.extend([
            "Genes With More Than One Possible Result:".to_owned(),
            rule(),
            String::new(),
        ]);
        for c in &ambiguous {
            let more = if c.phenotypes.len() > 5 { ", ..." } else { "" };
            lines.push(format!(
                "  {} -- {} possible diplotypes, {} different phenotypes ({}{more}).",
                c.gene,
                c.labels.len(),
                c.phenotypes.len(),
                c.phenotypes[..c.phenotypes.len().min(5)].join(", ")
            ));
        }
        lines.extend(
            [
                "  The data cannot tell them apart (often positions missing from the VCF), so no",
                "  drug guidance is given for them here. Confirm with clinical testing.",
                "",
            ]
            .map(str::to_owned),
        );
    }

    let unread: Vec<&GeneCall> = calls.iter().filter(|c| c.incomplete()).collect();
    if !unread.is_empty() {
        lines.extend([
            "Genes Called With Positions Not Read:".to_owned(),
            rule(),
            String::new(),
        ]);
        for c in &unread {
            let n = c.unread.len();
            let mark = if c.status() == Status::Incomplete {
                "incomplete, "
            } else {
                ""
            };
            lines.push(format!(
                "  {} -- {}, {}: {mark}{n} defining position{} not read ({}).",
                c.gene,
                c.diplotype,
                c.phenotype,
                if n == 1 { "" } else { "s" },
                c.unread.join(", ")
            ));
            lines.extend(called_position_lines(c, &data));
        }
        lines.extend(
            [
                "  PharmCAT calls a gene from the positions it read. An allele defined at a",
                "  position it never read cannot be called, so the gene can come out normal",
                "  when it is not (an exome misses many such positions). A gene marked",
                "  incomplete gets no drug guidance here. A non-normal gene keeps its drug",
                "  list above, but its true result can differ. Step 07's missing_pgx_var.vcf",
                "  lists the positions it could not read.",
                "",
            ]
            .map(str::to_owned),
        );
    }

    let unclassified: Vec<&GeneCall> = by_status(Status::Unclassified).collect();
    if !unclassified.is_empty() {
        lines.extend([
            "Called Genes Without a Function Phenotype:".to_owned(),
            rule(),
            String::new(),
        ]);
        for c in &unclassified {
            lines.push(format!("  {} -- {} ({})", c.gene, c.shown(), c.diplotype));
            lines.extend(called_position_lines(c, &data));
        }
        lines.extend(
            [
                "  PharmCAT called these genes but its phenotype (n/a, a reference genotype,",
                "  'no phenotype assigned', an uncertain result) names no changed function, so",
                "  they are not counted as non-normal and get no drug list here. A variant allele",
                "  among them can still matter: confirm with clinical testing.",
                "",
            ]
            .map(str::to_owned),
        );
    }

    if a.consensus.is_some() || !stale.is_empty() {
        lines.extend([
            "Calls From Other Tools (outside calls, step 36):".to_owned(),
            rule(),
            String::new(),
        ]);
        if a.consensus.is_none() {
            lines.push(
                "  No consensus table was given, so no outside call is confirmed.".to_owned(),
            );
            lines.push("  Run step 36, then steps 07 and 27.".to_owned());
        } else if let Some(e) = &consensus_error {
            lines.push(format!("  Could not read the consensus table ({e})."));
            lines.push("  Run step 36 again, then steps 07 and 27.".to_owned());
        } else {
            let cl = consensus_lines(&consensus, &calls, &guidance, &related);
            if cl.is_empty() {
                lines.push("  The table lists no gene.".to_owned());
            } else {
                lines.extend(cl);
            }
        }
        let stale: Vec<&GeneCall> = stale.iter().map(|&i| &calls[i]).collect();
        let read = (a.consensus.is_some() && consensus_error.is_none()).then_some(&consensus[..]);
        lines.extend(stale_lines(&stale, &guidance, &related, read));
        lines.push(String::new());
    }

    lines.extend(["Uncallable Genes:".to_owned(), rule(), String::new()]);
    let uncalled: Vec<&GeneCall> = by_status(Status::NotCalled).collect();
    let unclear: Vec<&GeneCall> = by_status(Status::Unclear).collect();
    for c in &unclear {
        lines.push(format!("  {} -- {}", c.gene, c.phenotype));
    }
    let missing = passed_not_in_report(&consensus, &calls);
    let mut missing_shown: Vec<&str> = Vec::new();
    for c in &uncalled {
        if missing.contains(&c.gene.as_str()) {
            if !missing_shown.contains(&c.gene.as_str()) {
                lines.push(format!(
                    "  {} -- passed by step 36 but missing from this PharmCAT report: rerun step 07; no guidance shown",
                    c.gene
                ));
                missing_shown.push(c.gene.as_str());
            }
            continue;
        }
        lines.push(format!(
            "  {} -- {} (not callable from available data)",
            c.gene, c.phenotype
        ));
    }
    for gene in &missing {
        if missing_shown.contains(gene) || calls.iter().any(|c| c.gene == *gene && c.called) {
            continue;
        }
        lines.push(format!(
            "  {gene} -- passed by step 36 but missing from this PharmCAT report: rerun step 07; no guidance shown"
        ));
        missing_shown.push(gene);
    }
    if uncalled.is_empty() && unclear.is_empty() && missing_shown.is_empty() {
        // Not an all-clear while a gene above has no usable result. Name the
        // groups that are listed: a non-normal gene with positions not read
        // keeps its drug list, so it is not one of them.
        let open: Vec<&str> = [
            (!ambiguous.is_empty(), "with more than one possible result"),
            (
                by_status(Status::Incomplete).next().is_some(),
                "marked incomplete",
            ),
            (!unclassified.is_empty(), "without a function phenotype"),
        ]
        .into_iter()
        .filter_map(|(listed, what)| listed.then_some(what))
        .collect();
        lines.push(match open.split_last() {
            None => "  None -- all genes were successfully called.".to_owned(),
            Some((last, [])) => format!(
                "  None in this category. The genes above {last} get no drug guidance either."
            ),
            Some((last, rest)) => format!(
                "  None in this category. The genes above {} or {last} get no drug guidance either.",
                rest.join(", ")
            ),
        });
    }
    if uncalled.iter().any(|c| c.phenotype == CYP2C19_REVIEW) {
        lines.push(format!("  WARNING: {CYP2C19_REVIEW_WARNING}"));
    }
    let mut noted_undoc: HashSet<String> = HashSet::new();
    for c in &uncalled {
        if c.undocumented && noted_undoc.insert(c.gene.to_ascii_uppercase()) {
            lines.push(format!(
                "  NOTE: {}: PharmCAT result withheld due to undocumented variation ({}); confirm with clinical testing.",
                c.gene, c.phenotype
            ));
        }
    }
    lines.push(String::new());

    let fallback = fallback_lines(&calls, &data);
    if !fallback.is_empty() {
        lines.extend([
            "Single-Position Fallback (not a PharmCAT call):".to_owned(),
            rule(),
            String::new(),
        ]);
        lines.extend(fallback);
        lines.extend(
            [
                "  Read from the genotype PharmCAT lists at the position in its report.json. Confirm",
                "  it before acting on it: PharmCAT itself made no call for the gene.",
                "",
            ]
            .map(str::to_owned),
        );
    }

    if a.pypgx.is_some() {
        lines.extend(["PharmCAT and pypgx:".to_owned(), rule(), String::new()]);
        if let Some(e) = &pypgx_error {
            lines.push(format!(
                "  Could not read the pypgx summary ({e}); no comparison was made."
            ));
            lines.push("  Run step 32 again, then this step.".to_owned());
        } else {
            let warn = pypgx_warnings_with_noted(
                &calls,
                &pypgx,
                &guidance,
                &related,
                &held_back,
                &noted_undoc,
            );
            if warn.is_empty() {
                let has_undoc_pypgx = noted_undoc
                    .iter()
                    .any(|g| crate::tables::pypgx_call(&pypgx, g).is_some());
                if has_undoc_pypgx {
                    lines.push(
                        "  No additional comparison warnings beyond the withheld genes noted above."
                            .to_owned(),
                    );
                } else {
                    let tail = if held_back
                        .iter()
                        .any(|g| crate::tables::pypgx_call(&pypgx, g).is_some())
                    {
                        let mut held: Vec<&str> = held_back.iter().map(String::as_str).collect();
                        held.sort_unstable();
                        format!(
                            " outside the ones step 36 held back ({}: see above).",
                            held.join(", ")
                        )
                    } else {
                        ".".to_owned()
                    };
                    lines.push(format!(
                        "  No gene that PharmCAT could not call has a pypgx call{tail}"
                    ));
                }
            } else {
                lines.extend(warn);
            }
        }
        lines.push(String::new());
    }

    if let Some(marker) = &marker {
        lines.extend(marker_section(marker, &calls));
    }

    lines.extend(
        [
            "NOTE: Uncallable genes may lack coverage, have complex structural",
            "variants, or require data not present in your VCF. Their absence",
            "from the recommendations section does NOT mean normal function.",
            "",
        ]
        .map(str::to_owned),
    );
    lines.push(rule());
    lines.extend(
        [
            "DISCLAIMER: These recommendations are based on CPIC clinical",
            "guidelines. Always consult your healthcare provider before",
            "making any medication changes. This is NOT medical advice.",
        ]
        .map(str::to_owned),
    );
    lines.push(rule());
    let mut body = lines.join("\n");
    body.push('\n');
    let rec_path = dir.join(format!("{}_cpic_recommendations.txt", a.sample));
    if let Err(e) = write_atomic(&rec_path, body.as_bytes()) {
        return write_failed(&rec_path, &e);
    }

    let mut comparison_bytes: Option<Vec<u8>> = None;
    if let (Some(_), Some(comparison)) = (&a.pypgx, &a.comparison) {
        let path = Path::new(comparison);
        if pypgx_error.is_some() {
            // An earlier run's comparison must not stand in for this one.
            if path.exists()
                && let Err(e) = std::fs::remove_file(path)
            {
                return write_failed(path, &e);
            }
        } else {
            let rows = compare_with_core_hold(&calls, &pypgx, held_comparison_call.as_ref());
            let head = [
                "Gene",
                "PharmCAT_diplotype",
                "pypgx_diplotype",
                "Match",
                "Called_by",
                "PharmCAT_phenotype",
                "pypgx_phenotype",
            ];
            let comp_body = tsv(std::iter::once(head).chain(rows.iter().map(|r| r.cells())));
            if let Err(e) = write_atomic(path, &comp_body) {
                return write_failed(path, &e);
            }
            comparison_bytes = Some(comp_body);
            let same = rows.iter().filter(|r| r.matched == "Yes").count();
            println!(
                "Comparison written: {comparison} (concordant {same}, other {})",
                rows.len() - same
            );
        }
    }
    // Last: the reports read the step by this table, so a run that stops before
    // it leaves no result that looks finished without its warnings.
    let pheno_path = dir.join(format!("{}_phenotypes.tsv", a.sample));
    if let Err(e) = write_atomic(&pheno_path, &table) {
        return write_failed(&pheno_path, &e);
    }
    let cyp2c19_review = calls
        .iter()
        .any(|c| c.gene == "CYP2C19" && !c.called && c.phenotype == CYP2C19_REVIEW);
    let proof_body = crate::origin::format_cpic_proof(
        &report_bytes,
        &table,
        body.as_bytes(),
        comparison_bytes.as_deref(),
        cyp2c19_review,
    );
    let proof_path = dir.join(format!("{}_cpic.proof", a.sample));
    if let Err(e) = write_atomic(&proof_path, proof_body.as_bytes()) {
        return write_failed(&proof_path, &e);
    }

    // The count of incomplete genes is printed only when there is one, so
    // the line stays the same for every report that has none.
    let incomplete = by_status(Status::Incomplete).count();
    let incomplete = if incomplete > 0 {
        format!("; incomplete: {incomplete}")
    } else {
        String::new()
    };
    println!(
        "Genes parsed: {}; non-normal: {}; ambiguous: {}; unclassified: {}; not called: {}{incomplete}",
        calls.len(),
        listed.len(),
        ambiguous.len(),
        unclassified.len(),
        uncalled.len()
    );
    0
}

/// `og pgx step36-outside` lists each step 36 gene with an outside
/// entry in the report, one per line. Step 27 uses this list to warn
/// about a missing consensus table even if the entry is unresolved.
pub fn step36_outside(report: &str) -> u8 {
    let data: Value = match load_json(report) {
        Ok(d) => d,
        Err(e) => {
            eprintln!("ERROR: could not read PharmCAT report {report}: {}", e.msg);
            return 1;
        }
    };
    if let Parsed::Ok(calls) = parse_genes(&data) {
        for c in calls.iter().filter(|c| c.step36_outside()) {
            println!("{}", c.gene);
        }
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn options_read_as_argparse_reads_them() {
        let args: Vec<String> = ["--b=2", "--a", "1", "--a", "3"]
            .map(str::to_owned)
            .to_vec();
        assert_eq!(
            options(&args, &["--a", "--b"]).unwrap(),
            [Some("3".to_owned()), Some("2".to_owned())]
        );
        let args: Vec<String> = ["--a"].map(str::to_owned).to_vec();
        assert!(options(&args, &["--a"]).is_err());
        let args: Vec<String> = ["--c", "x"].map(str::to_owned).to_vec();
        assert!(options(&args, &["--a"]).is_err());
    }

    #[test]
    fn dates() {
        assert!(is_iso_date("2026-11-10"));
        assert!(!is_iso_date("2026-1-10"));
        assert!(is_iso_date(&today_utc()), "{}", today_utc());
    }

    #[test]
    fn today_utc_honors_source_date_epoch_and_falls_back_cleanly() {
        assert_eq!(
            utc_date_from_secs(resolve_utc_secs(Some("1795608000"), 1_800_000_000)),
            "2026-11-25"
        );
        assert_eq!(
            utc_date_from_secs(resolve_utc_secs(Some("  1795608000\n"), 0)),
            "2026-11-25"
        );
        assert_eq!(
            utc_date_from_secs(resolve_utc_secs(Some("not-a-number"), 1_795_608_000)),
            "2026-11-25"
        );
        assert_eq!(
            utc_date_from_secs(resolve_utc_secs(None, 1_795_608_000)),
            "2026-11-25"
        );
        let max_date = utc_date_from_secs(resolve_utc_secs(Some("253402300799"), 1_795_608_000));
        assert_eq!(max_date, "9999-12-31");
        assert!(is_iso_date(&max_date));
        assert_eq!(
            utc_date_from_secs(resolve_utc_secs(Some("253402300800"), 1_795_608_000)),
            "2026-11-25"
        );
    }
}
