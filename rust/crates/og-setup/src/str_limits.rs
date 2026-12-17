//! `og str limits`: mark in Stranger's VCF the loci where STRchive says
//! short reads cannot detect the expansion.
//!
//! ```text
//! og str limits --catalog <id>_eh_catalog.json --vcf <id>_eh_stranger.vcf --out OUT
//! ```
//!
//! `og str catalog` keeps STRchive's sentence in the catalog field
//! `ShortReadLimit`. Stranger copies no such field, so its VCF shows a plain
//! `STR_STATUS=normal` at such a locus. This adds the INFO flag
//! `STR_SHORT_READ_LIMIT` (declared in the header) to every record whose
//! `REPID` the catalog marks, so a VCF reader sees that a normal status there
//! is not a negative result. Everything else is copied as it is. Run twice,
//! it adds nothing. An input error exits 2 with `ERROR: ...` and writes
//! nothing.

use pycompat::json::{self, Value};
use std::collections::HashSet;

/// The INFO key of the flag.
pub const FLAG: &str = "STR_SHORT_READ_LIMIT";

/// The header line that declares the flag.
pub const HEADER: &str = "##INFO=<ID=STR_SHORT_READ_LIMIT,Number=0,Type=Flag,Description=\"STRchive says short reads cannot reliably detect an expansion at this locus (catalog field ShortReadLimit): STR_STATUS normal here is not a negative result\">";

const USAGE: &str = "usage: og str limits --catalog CATALOG --vcf VCF --out OUT";

/// The `LocusId`s of the catalog entries with a `ShortReadLimit` sentence.
pub fn limited_loci(catalog: &Value) -> Result<HashSet<String>, String> {
    let Value::Array(entries) = catalog else {
        return Err("the catalog is not a JSON list".to_owned());
    };
    let mut out = HashSet::new();
    for e in entries {
        let Value::Object(m) = e else { continue };
        if let (Some(Value::Str(id)), Some(Value::Str(why))) =
            (m.get("LocusId"), m.get("ShortReadLimit"))
            && !why.is_empty()
        {
            out.insert(id.clone());
        }
    }
    Ok(out)
}

/// `vcf` with the header line and the flag on the records of `loci`.
pub fn mark(vcf: &str, loci: &HashSet<String>) -> Result<String, String> {
    let mut out = String::with_capacity(vcf.len() + 256);
    let declared = vcf
        .lines()
        .any(|l| l.starts_with("##INFO=<ID=STR_SHORT_READ_LIMIT,"));
    let mut columns = false;
    for (n, line) in vcf.split_inclusive('\n').enumerate() {
        let body = line.trim_end_matches(['\n', '\r']);
        let end = &line[body.len()..];
        if body.starts_with("##") {
            out.push_str(line);
            continue;
        }
        if body.starts_with("#CHROM") {
            if !declared {
                out.push_str(HEADER);
                out.push('\n');
            }
            columns = true;
            out.push_str(line);
            continue;
        }
        if !columns {
            return Err(format!("line {}: a record before the #CHROM line", n + 1));
        }
        let mut fields: Vec<&str> = body.split('\t').collect();
        if fields.len() < 8 {
            return Err(format!("line {}: fewer than 8 columns", n + 1));
        }
        let info = fields[7];
        let keys: Vec<&str> = info.split(';').collect();
        let repid = keys.iter().find_map(|k| k.strip_prefix("REPID="));
        let marked = keys.contains(&FLAG);
        let new_info;
        if !marked && repid.is_some_and(|r| loci.contains(r)) {
            new_info = if info == "." || info.is_empty() {
                FLAG.to_owned()
            } else {
                format!("{info};{FLAG}")
            };
            fields[7] = &new_info;
        }
        out.push_str(&fields.join("\t"));
        out.push_str(end);
    }
    if !columns {
        return Err("no #CHROM line".to_owned());
    }
    Ok(out)
}

fn run(args: &[String]) -> Result<(), (u8, String)> {
    let (mut catalog, mut vcf, mut out) = (None, None, None);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let slot = match a.as_str() {
            "--catalog" => &mut catalog,
            "--vcf" => &mut vcf,
            "--out" => &mut out,
            _ => {
                return Err((
                    2,
                    format!("{USAGE}\nog str limits: error: unknown argument {a}"),
                ));
            }
        };
        *slot = Some(it.next().ok_or_else(|| {
            (
                2,
                format!("{USAGE}\nog str limits: error: {a} needs a value"),
            )
        })?);
    }
    let (Some(catalog), Some(vcf), Some(out)) = (catalog, vcf, out) else {
        return Err((
            2,
            format!("{USAGE}\nog str limits: error: --catalog, --vcf and --out are required"),
        ));
    };
    // The messages name the option, never the path: a file name carries the
    // sample ID.
    let read = |p: &str, opt: &str| {
        std::fs::read_to_string(p).map_err(|e| {
            (
                2,
                format!("ERROR: {opt}: cannot read the file: {}", e.kind()),
            )
        })
    };
    let cat = json::loads(&read(catalog, "--catalog")?)
        .map_err(|_| (2, "ERROR: --catalog: not valid JSON".to_owned()))?;
    let loci = limited_loci(&cat).map_err(|e| (2, format!("ERROR: --catalog: {e}")))?;
    let text = mark(&read(vcf, "--vcf")?, &loci).map_err(|e| (2, format!("ERROR: --vcf: {e}")))?;
    std::fs::write(out, text).map_err(|e| {
        (
            1,
            format!("ERROR: --out: cannot write the file: {}", e.kind()),
        )
    })?;
    Ok(())
}

/// `og str limits`: 0 when written, 2 for an input error, 1 when the output
/// cannot be written.
pub fn cli(args: &[String]) -> u8 {
    if args.iter().any(|a| a == "-h" || a == "--help") {
        println!(
            "{USAGE}\n\nFlags (INFO {FLAG}) the records of Stranger's VCF at the loci whose catalog\nentry has STRchive's ShortReadLimit sentence."
        );
        return 0;
    }
    match run(args) {
        Ok(()) => 0,
        Err((code, m)) => {
            eprintln!("{m}");
            code
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const VCF: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n\
chr3\t63912684\t.\tC\t<STR12>\t.\tPASS\tEND=63912714;REPID=ATXN7;VARID=ATXN7;\
STR_STATUS=normal,normal\tGT\t1/1\n\
chr4\t3074876\t.\tC\t<STR20>\t.\tPASS\tEND=3074940;REPID=HTT;VARID=HTT;\
STR_STATUS=normal,normal\tGT\t1/1\n";

    fn catalog() -> Value {
        json::loads(
            r#"[{"LocusId": "ATXN7", "ShortReadLimit": "Short-read WGS cannot accurately detect repeat expansions at this locus"},
                {"LocusId": "HTT"}, {"LocusId": "CSTB", "ShortReadLimit": ""}]"#,
        )
        .unwrap()
    }

    #[test]
    fn an_atxn7_record_gets_the_flag_and_its_header() {
        let loci = limited_loci(&catalog()).unwrap();
        assert_eq!(loci, HashSet::from(["ATXN7".to_owned()]));
        let out = mark(VCF, &loci).unwrap();
        let lines: Vec<&str> = out.lines().collect();
        assert_eq!(lines[1], HEADER);
        assert!(lines[2].starts_with("#CHROM"));
        assert!(
            lines[3].ends_with("STR_STATUS=normal,normal;STR_SHORT_READ_LIMIT\tGT\t1/1"),
            "{}",
            lines[3]
        );
        assert!(!lines[4].contains(FLAG), "HTT has no limit: {}", lines[4]);
        // Run again: nothing more.
        assert_eq!(mark(&out, &loci).unwrap(), out);
    }

    /// An error names the option, never the path, which carries the sample
    /// ID.
    #[test]
    fn an_error_does_not_print_the_file_name() {
        let dir = std::env::temp_dir().join(format!("og-str-limits-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let cat = dir.join("SAMPLEX_eh_catalog.json");
        std::fs::write(&cat, "{").unwrap();
        let arg = |p: &std::path::Path| p.to_str().unwrap().to_owned();
        let args = |c: &str, v: &str| {
            [
                "--catalog",
                c,
                "--vcf",
                v,
                "--out",
                &arg(&dir.join("SAMPLEX.part")),
            ]
            .map(str::to_owned)
            .to_vec()
        };
        let (code, m) = run(&args(
            &arg(&cat),
            &arg(&dir.join("SAMPLEX_eh_stranger.vcf")),
        ))
        .unwrap_err();
        assert_eq!((code, m.as_str()), (2, "ERROR: --catalog: not valid JSON"));
        std::fs::write(&cat, "[]").unwrap();
        let (code, m) = run(&args(
            &arg(&cat),
            &arg(&dir.join("SAMPLEX_eh_stranger.vcf")),
        ))
        .unwrap_err();
        assert_eq!(code, 2);
        assert!(m.starts_with("ERROR: --vcf: cannot read the file"), "{m}");
        std::fs::remove_dir_all(&dir).unwrap();
        assert!(!m.contains("SAMPLEX"), "{m}");
    }

    #[test]
    fn bad_input_is_refused() {
        let loci = limited_loci(&catalog()).unwrap();
        assert!(mark("chr1\t1\n", &loci).is_err());
        assert!(mark("##fileformat=VCFv4.2\n", &loci).is_err());
        assert!(limited_loci(&json::loads("{}").unwrap()).is_err());
    }
}
