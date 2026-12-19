//! Step 42's traits section: the traits table, its genotype-rules lines,
//! and the APOL1 G2 deletion read from the sample's VCF beside the APOL1
//! rule, whose single-base sites read G1 only.

use super::util::{Obj, base, count, ragged, s, table};
use super::{Ctx, Out};
use pycompat::json::Value;

/// The columns of step 42's genotype-rules table.
pub const RULE_OUT_COLUMNS: [&str; 15] = [
    "rule",
    "gene",
    "trait",
    "rsids",
    "chrom",
    "pos",
    "genotypes",
    "gq",
    "phase",
    "result",
    "status",
    "reading",
    "ancestry",
    "note",
    "pmids",
];
/// The rules whose line the traits table holds already.
const TRAITS_TABLE_RULES: [&str; 1] = ["APOE"];
const TRAIT_COLUMNS: [&str; 9] = [
    "rsid", "gene", "trait", "genotype", "status", "reading", "ancestry", "note", "pmids",
];

pub fn traits(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("traits/{}_traits.tsv", c.s())) else {
        return Ok(None);
    };
    let t = table(&p.path, true)?;
    if !t.first_has(&TRAIT_COLUMNS) {
        return Err(format!(
            "{} has no rows or lacks a column of {}",
            base(&p.path),
            TRAIT_COLUMNS.join(", ")
        ));
    }
    if let Some(i) = t.rows.iter().position(|r| ragged(r, &TRAIT_COLUMNS)) {
        return Err(format!(
            "{} line {} does not have one field per column",
            base(&p.path),
            i + 2
        ));
    }
    let cell = |r: &pycompat::csv::DictRow, k: &str| r.get(k).flatten().unwrap_or("").to_owned();
    let row = |r: &pycompat::csv::DictRow| {
        TRAIT_COLUMNS
            .iter()
            .fold(Obj::new(), |o, k| o.set(k, s(&cell(r, k))))
            .val()
    };
    let apoe = |r: &&pycompat::csv::DictRow| cell(r, "gene") == "APOE";
    let mut out = Obj::new()
        .set(
            "rows",
            Value::Array(t.rows.iter().filter(|r| !apoe(r)).map(row).collect()),
        )
        .set(
            "apoe",
            Value::Array(t.rows.iter().filter(apoe).map(row).collect()),
        );
    for st in ["called", "not_covered", "other_allele", "low_gq"] {
        out.put(
            st,
            count(
                t.rows
                    .iter()
                    .filter(|r| !apoe(r) && cell(r, "status") == st)
                    .count(),
            ),
        );
    }
    out.put("rules", genotype_rules(c)?);
    Ok(Some((p, out.val())))
}

/// Step 42's genotype-rules lines, `null` without the table; the APOL1 line
/// gets the G2 reading.
fn genotype_rules(c: &Ctx<'_>) -> Result<Value, String> {
    let Some(p) = c.find1(format!("traits/{}_genotype_rules.tsv", c.s())) else {
        return Ok(Value::Null);
    };
    let t = table(&p.path, true)?;
    if !t.rows.is_empty() && RULE_OUT_COLUMNS.iter().any(|k| !t.has(k)) {
        return Err(format!(
            "{} lacks a column of {}",
            base(&p.path),
            RULE_OUT_COLUMNS.join(", ")
        ));
    }
    if let Some(i) = t.rows.iter().position(|r| ragged(r, &RULE_OUT_COLUMNS)) {
        return Err(format!(
            "{} line {} does not have one field per column",
            base(&p.path),
            i + 2
        ));
    }
    let mut out = Vec::new();
    for r in &t.rows {
        let cell = |k: &str| r.get(k).flatten().unwrap_or("").to_owned();
        if TRAITS_TABLE_RULES.contains(&cell("rule").as_str()) {
            continue;
        }
        let mut o = RULE_OUT_COLUMNS
            .iter()
            .fold(Obj::new(), |o, k| o.set(k, s(&cell(k))));
        if cell("rule") == apol1::G2_RULE {
            let g2 = apol1::read(c);
            let result = cell("result");
            let status = cell("status");
            let both = apol1::combine(&result, &status, &g2);
            if g2.copies.is_none() && status == "called" {
                let label = apol1::g1_copies(&result, &status)
                    .map_or_else(|| "G1 unresolved".to_owned(), apol1::g1_label);
                o.put("result", s(&label));
            }
            // Normalize the interpretation in step 42 tables from before
            // the population-specific evidence for one risk copy was added.
            o.put(
                "reading",
                s(&cell("reading").replace(", which did not raise the risk in Genovese 2010", "")),
            );
            o.put(
                "note",
                s(&cell("note").replace(
                    ", and one copy did not raise the risk (a recessive pattern)",
                    "",
                )),
            );
            let mut v = g2.json();
            v.put("result", s(&both.0));
            v.put("reading", s(&both.1));
            o.put("g2", v.val());
        }
        out.push(o.val());
    }
    Ok(Value::Array(out))
}

/// APOL1 G2 (rs71785313), a 6-base deletion: read from the VCF records over
/// its span, and put together with the G1 result of step 42's APOL1 rule.
pub mod apol1 {
    use super::*;

    pub const G2_RULE: &str = "APOL1";
    const CHROM: &str = "chr22";
    const POS: i64 = 36_265_995;
    const REF: &str = "AATAATT";
    const ALT: &str = "A";
    /// GRCh38 chr22:36265975-36266025, the plus strand.
    const CONTEXT_START: i64 = 36_265_975;
    const CONTEXT: &str = "AGAAGCTAAACATTCTCAACAATAATTATAAGATTCTGCAGGCGGACCAAG";
    const CONTEXT_END: i64 = CONTEXT_START + CONTEXT.len() as i64 - 1;
    /// The anchor base of the left-aligned record to the end of the span a
    /// 6-base deletion there can be written over.
    pub const SPAN: (i64, i64) = (36_265_995, 36_266_005);
    const TWO_COPIES: &str = "the high-risk genotype of Genovese 2010, which went with focal segmental glomerulosclerosis and hypertension-attributed kidney failure in African Americans. A risk factor, not a diagnosis.";

    /// What `read_g2` gave, with the file it read.
    #[derive(Debug, Clone, PartialEq)]
    pub struct G2 {
        pub status: &'static str,
        pub copies: Option<i64>,
        pub gq: String,
        pub text: String,
        /// The VCF read, relative to the folder; `None` with no VCF. A
        /// read error writes it before the text.
        pub source: Option<String>,
        pub source_first: bool,
    }

    impl G2 {
        pub fn json(&self) -> Obj {
            let o = Obj::new()
                .set("status", s(self.status))
                .set(
                    "copies",
                    self.copies.map_or(Value::Null, |c| Value::Int(c.into())),
                )
                .set("gq", s(&self.gq));
            let src = super::super::util::opt_s(self.source.as_deref());
            if self.source_first {
                o.set("source", src).set("text", s(&self.text))
            } else {
                o.set("text", s(&self.text)).set("source", src)
            }
        }
    }

    /// The context with `r` at `pos` replaced by `a`, or `None` when `r` is
    /// not the GRCh38 bases there.
    pub fn apply(pos: i64, r: &str, a: &str) -> Option<String> {
        let i = pos - CONTEXT_START;
        if i < 0 || pos + r.len() as i64 - 1 > CONTEXT_END {
            return None;
        }
        let i = i as usize;
        if CONTEXT.get(i..i + r.len()) != Some(r) {
            return None;
        }
        Some(format!("{}{a}{}", &CONTEXT[..i], &CONTEXT[i + r.len()..]))
    }

    fn haplotype() -> Option<String> {
        apply(POS, REF, ALT)
    }

    fn digits(x: &str) -> bool {
        pycompat::text::isdigit(x)
    }

    fn record_end(r: &[String]) -> Option<i64> {
        if let Some(info) = r.get(7) {
            for (i, _) in info.match_indices("END=") {
                if i == 0 || info.as_bytes()[i - 1] == b';' {
                    let d: String = info[i + 4..]
                        .chars()
                        .take_while(char::is_ascii_digit)
                        .collect();
                    if !d.is_empty() {
                        return d.parse().ok();
                    }
                }
            }
        }
        Some(r[1].parse::<i64>().ok()? + r[3].chars().count() as i64 - 1)
    }

    fn overlaps(r: &[String]) -> bool {
        r.len() > 4
            && r[0] == CHROM
            && digits(&r[1])
            && r[1].parse::<i64>().is_ok_and(|p| p <= SPAN.1)
            && record_end(r).is_some_and(|e| e >= SPAN.0)
    }

    /// A call below this GQ is not read (decision D10, the floor of step
    /// 42's trait sites). A missing GQ stays readable.
    const MIN_GQ: f64 = 20.0;

    /// The GQ of a call when it is below [`MIN_GQ`].
    fn weak_gq(gq: &str) -> Option<&str> {
        gq.parse::<f64>()
            .is_ok_and(|q| q.is_finite() && q < MIN_GQ)
            .then_some(gq)
    }

    fn symbolic(a: &str) -> bool {
        a == "*" || a == "." || (a.len() >= 2 && a.starts_with('<') && a.ends_with('>'))
    }

    /// G2 from the records over [`SPAN`]; `gvcf` says a base with no
    /// record has no reads.
    pub fn read_g2(records: &[Vec<String>], gvcf: bool) -> G2 {
        let g2_hap = haplotype();
        let (mut copies, mut covered, mut gqs, mut problems) = (
            0i64,
            Vec::<(i64, i64)>::new(),
            Vec::<String>::new(),
            Vec::<String>::new(),
        );
        let (mut seen, mut g2_records) = (false, 0);
        'records: for r in records {
            if !overlaps(r) {
                continue;
            }
            if r.len() < 10 {
                problems.push("a record over G2 has no sample column".into());
                continue;
            }
            seen = true;
            let pos: i64 = r[1].parse().unwrap_or(0);
            let end = record_end(r).unwrap_or(pos);
            let rf = r[3].as_str();
            let alleles: Vec<&str> = std::iter::once(rf).chain(r[4].split(',')).collect();
            let mut fmt = indexmap::IndexMap::new();
            for (k, v) in r[8].split(':').zip(r[9].split(':')) {
                fmt.insert(k, v);
            }
            let field = |k: &str| fmt.get(k).copied().unwrap_or(".").to_owned();
            let gt = field("GT");
            let gt: Vec<&str> = gt.split(['/', '|']).collect();
            if gt.iter().any(|g| !digits(g)) {
                problems.push(format!("a no-call at {}:{pos}", r[0]));
                continue;
            }
            let idx: Vec<usize> = gt.iter().map(|g| g.parse().unwrap_or(usize::MAX)).collect();
            if idx.iter().any(|i| *i >= alleles.len()) {
                problems.push(format!(
                    "a genotype at {}:{pos} names an allele the record lacks",
                    r[0]
                ));
                continue;
            }
            let reference = idx.iter().all(|i| *i == 0);
            // A reference call may carry DeepVariant's RefCall; a G2 call must pass.
            let readable =
                ["PASS", "."].contains(&r[6].as_str()) || (reference && r[6] == "RefCall");
            if !readable {
                problems.push(format!(
                    "a call at {}:{pos} that failed the caller's filter ({})",
                    r[0], r[6]
                ));
                continue;
            }
            let gq = field("GQ");
            if let Some(q) = weak_gq(&gq) {
                problems.push(format!(
                    "a call at {}:{pos} with genotype quality {q}, below 20",
                    r[0]
                ));
                continue;
            }
            // An explicit depth of 0 (FORMAT/DP, or a block's MIN_DP) holds
            // no read: a reference record covers nothing, and a G2 call is
            // not read. A missing depth stays readable.
            let no_reads = ["DP", "MIN_DP"]
                .iter()
                .any(|k| field(k).parse::<f64>().is_ok_and(|v| v == 0.0));
            if no_reads && !reference {
                problems.push(format!("a call at {}:{pos} with no reads (depth 0)", r[0]));
                continue;
            }
            if reference {
                if !no_reads {
                    covered.push((pos, end));
                    gqs.push(gq);
                }
                continue;
            }
            let mut n = 0;
            let mut stopped = false;
            for &i in &idx {
                if i == 0 {
                    continue;
                }
                let a = alleles[i];
                let inside = pos >= CONTEXT_START && end <= CONTEXT_END;
                if inside && apply(pos, rf, rf).is_none() {
                    problems.push(format!(
                        "REF {rf} at {}:{pos} is not the GRCh38 base (is the VCF on GRCh38?)",
                        r[0]
                    ));
                    stopped = true;
                    break;
                }
                let hap = if symbolic(a) || !inside {
                    None
                } else {
                    apply(pos, rf, a)
                };
                if hap.is_some() && hap == g2_hap {
                    n += 1;
                } else {
                    problems.push(format!(
                        "an allele other than G2 inside its span ({}:{pos} {rf}>{a})",
                        r[0]
                    ));
                    stopped = true;
                    break;
                }
            }
            if stopped {
                continue;
            }
            if n > 0 {
                g2_records += 1;
                if g2_records > 1 {
                    problems.push("more than one record calls the G2 deletion".into());
                    break 'records;
                }
            }
            copies += n;
            covered.push((pos, end));
            gqs.push(gq);
        }
        let gq = if gqs.is_empty() {
            ".".to_owned()
        } else {
            gqs.join(",")
        };
        let g2 = |status, copies, gq: String, text: String| G2 {
            status,
            copies,
            gq,
            text,
            source: None,
            source_first: false,
        };
        if let Some(p) = problems.first() {
            return g2(
                "not_read",
                None,
                gq,
                format!("G2 (rs71785313) not read: {p}."),
            );
        }
        if copies > 0 {
            return g2(
                "called",
                Some(copies),
                gq,
                format!(
                    "G2 (rs71785313): {copies} cop{} of the deletion called.",
                    if copies > 1 { "ies" } else { "y" }
                ),
            );
        }
        if (SPAN.0..=SPAN.1).all(|p| covered.iter().any(|(a, b)| *a <= p && p <= *b)) {
            return g2(
                "called",
                Some(0),
                gq,
                "G2 (rs71785313): the reference over the whole deletion span, no G2 copy.".into(),
            );
        }
        if !gvcf && !seen {
            return g2(
                "no_call_record",
                None,
                ".".into(),
                "G2 (rs71785313) is unresolved because the variant-only VCF has no record over the deletion span."
                    .into(),
            );
        }
        g2(
            "not_covered",
            None,
            gq,
            "G2 (rs71785313) not read: no genotype over part of the deletion span.".into(),
        )
    }

    /// Only records overlapping the span. Like the Python window reader,
    /// stop past the window or after leaving chr22 on sorted input.
    fn window_records(
        lines: impl IntoIterator<Item = Result<String, String>>,
    ) -> Result<Vec<Vec<String>>, String> {
        let mut out = Vec::new();
        let mut seen = false;
        for line in lines {
            let line = line?;
            if line.starts_with('#') {
                continue;
            }
            let c = super::super::util::cells(line.strip_suffix('\n').unwrap_or(&line).as_bytes());
            if c.len() < 2 || !digits(&c[1]) {
                continue;
            }
            if c[0] != CHROM {
                if seen {
                    break;
                }
                continue;
            }
            seen = true;
            if c[1].parse::<i128>().is_ok_and(|p| p > i128::from(SPAN.1)) {
                break;
            }
            if overlaps(&c) {
                out.push(c);
            }
        }
        Ok(out)
    }

    /// The records over the G2 span: through the index og built for this
    /// file when there is one ([`og_io::owned_index`]), otherwise streaming
    /// up to the end of the window. Any other index beside the VCF is never
    /// read: one that lacks the span would read as no call.
    fn window(
        path: &str,
        index: &crate::collect::scan::FolderIndex,
    ) -> Result<Vec<Vec<String>>, String> {
        let tbi = format!("{path}.tbi");
        let marker = format!("{path}{}", og_io::owned_index::MARKER);
        let mut out = Vec::new();
        // Both sidecars the marker check opens must be ones the folder's
        // policy allows; otherwise the VCF is streamed. Neither type nor
        // place is trusted from the path here: a path can turn into a pipe
        // or a link out of the folder after the check, so `open_owned`
        // checks both on the descriptor it reads.
        let owned = (index.allows(&tbi) && index.allows(&marker))
            .then(|| index.open_owned(std::path::Path::new(path)))
            .flatten();
        if let Some(mut rd) = owned {
            for line in rd.query(CHROM, (SPAN.0 - 1) as u64, SPAN.1 as u64) {
                let line = line.map_err(|e| e.to_string())?;
                out.push(super::super::util::cells(&line));
            }
            return Ok(out);
        }
        let mut rd = crate::text_lines(path)?;
        window_records(std::iter::from_fn(|| {
            let mut line = String::new();
            match rd.read_line(&mut line) {
                Ok(true) => Some(Ok(line)),
                Ok(false) => None,
                Err(e) => Some(Err(format!(
                    "{}: {}",
                    base(path),
                    crate::collect::sections::gzip_message(&e)
                ))),
            }
        }))
    }

    /// G2 from the sample's gVCF when it is there, else its VCF.
    pub fn read(c: &Ctx<'_>) -> G2 {
        for (name, gvcf) in [
            (format!("vcf/{}.g.vcf.gz", c.sample), true),
            (format!("vcf/{}.vcf.gz", c.sample), false),
        ] {
            let p = c.path(&name);
            if !c.index.is_file(&p) {
                continue;
            }
            return match window(&p, c.index) {
                Err(e) => G2 {
                    status: "not_read",
                    copies: None,
                    gq: ".".into(),
                    text: format!("G2 (rs71785313) not read: {name} could not be read ({e})."),
                    source: Some(name),
                    source_first: true,
                },
                Ok(recs) => G2 {
                    source: Some(name),
                    ..read_g2(&recs, gvcf)
                },
            };
        }
        G2 {
            status: "not_read",
            copies: None,
            gq: ".".into(),
            text: "G2 (rs71785313) not read: no VCF of the sample in this folder.".into(),
            source: None,
            source_first: true,
        }
    }

    pub(super) fn g1_copies(result: &str, status: &str) -> Option<i64> {
        match (result, status) {
            ("G0/G0", "called") => Some(0),
            ("G0/G1", "called") => Some(1),
            ("G1/G1", "called") => Some(2),
            _ => None,
        }
    }

    pub(super) fn g1_label(copies: i64) -> String {
        format!(
            "{copies} G1 {}",
            if copies == 1 { "copy" } else { "copies" }
        )
    }

    /// The G1 + G2 result and its reading, from step 42's APOL1 line
    /// (`result`, `status`) and the G2 reading.
    pub fn combine(result: &str, status: &str, g2: &G2) -> (String, String) {
        let two = |label: &str| format!("Two APOL1 risk copies ({label}): {TWO_COPIES}");
        let Some(g1) = g1_copies(result, status) else {
            if g2.status == "called" && g2.copies == Some(2) {
                return (
                    "G2/G2".into(),
                    two("G2/G2")
                        + " The G1 sites were not read, but two G2 copies leave no copy for G1.",
                );
            }
            return (
                ".".into(),
                "Not read: the G1 sites of the APOL1 rule were not read.".into(),
            );
        };
        let Some(c) = g2.copies else {
            return (
                ".".into(),
                format!(
                    "{} detected. The combined APOL1 genotype is unresolved.",
                    g1_label(g1)
                ),
            );
        };
        if g1 + c > 2 {
            return (
                ".".into(),
                format!(
                    "{g1} G1 and {c} G2 copies do not fit two copies of the gene (G1 and G2 never share a copy): not read. Check the calls."
                ),
            );
        }
        let label = std::iter::repeat_n("G0", (2 - g1 - c) as usize)
            .chain(std::iter::repeat_n("G1", g1 as usize))
            .chain(std::iter::repeat_n("G2", c as usize))
            .collect::<Vec<_>>()
            .join("/");
        let reading = match g1 + c {
            2 => two(&label),
            1 => format!(
                "One APOL1 risk copy ({label}). In a cohort from Ghana and Nigeria, one risk copy was associated with modestly higher odds of chronic kidney disease (adjusted odds ratio 1.18, PMID 39465900)."
            ),
            _ => "No G1 and no G2 risk copies were detected.".into(),
        };
        (label, reading)
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        #[test]
        fn unindexed_window_stops_at_the_end_or_next_chromosome() {
            let call = rec(POS, REF, ALT, "0/1", ".");
            for stop in [
                format!("chr22\t{}\t.\tA\tT", SPAN.1 + 1),
                "chr23\t1\t.\tA\tT".into(),
            ] {
                let lines = [
                    Ok(call.join("\t")),
                    Ok(stop),
                    Err("must stop before reading this line".into()),
                ];
                assert_eq!(window_records(lines).unwrap(), vec![call.clone()]);
            }
        }

        /// A gVCF that gained the G2 call after its index was built: that
        /// index, older, as old or newer than the file, never hides the
        /// call. The index og builds for the file is read.
        #[test]
        fn an_index_og_did_not_build_never_hides_the_call() {
            use std::io::Write;
            let d = crate::testutil::Dir::new("g2-window-index");
            let path = d.put("S.g.vcf.gz", "");
            let call = rec(POS, REF, ALT, "0/1", ".");
            let head =
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
            let chr1 = "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/1:40\n";
            let bgzip = |text: &str| {
                let mut w = og_io::bgzf::Writer::new(
                    std::fs::File::create(&path).unwrap(),
                    std::num::NonZero::<usize>::MIN,
                )
                .unwrap();
                w.write_all(text.as_bytes()).unwrap();
                w.finish().unwrap();
            };
            bgzip(&format!("{head}{chr1}"));
            let tbi = format!("{path}.tbi");
            og_io::tabix_write::build(std::fs::File::open(&path).unwrap())
                .unwrap()
                .write_tbi(std::path::Path::new(&tbi), true)
                .unwrap();
            bgzip(&format!("{head}{chr1}{}\n", call.join("\t")));
            let folder = crate::collect::scan::FolderIndex::default();
            let t = std::fs::metadata(&path).unwrap().modified().unwrap();
            let minute = std::time::Duration::from_secs(60);
            for at in [t - minute, t, t + minute] {
                std::fs::File::options()
                    .write(true)
                    .open(&tbi)
                    .unwrap()
                    .set_modified(at)
                    .unwrap();
                assert_eq!(window(&path, &folder).unwrap(), vec![call.clone()]);
            }
            og_io::owned_index::own(std::path::Path::new(&path)).unwrap();
            assert_eq!(window(&path, &folder).unwrap(), vec![call.clone()]);
        }

        /// A contained collection reads through the index og built only
        /// when its marker, too, is a regular file inside the sample folder.
        /// A marker linked out of the folder, or a pipe in it, is never
        /// opened (a read of a pipe with no writer never returns): the VCF
        /// is streamed and the call is read.
        #[test]
        fn a_marker_out_of_the_folder_or_not_a_file_is_never_read() {
            use std::io::Write;
            let d = crate::testutil::Dir::new("g2-window-marker");
            let out = crate::testutil::Dir::new("g2-window-marker-out");
            let path = d.put("S/vcf/S.g.vcf.gz", "");
            let call = rec(POS, REF, ALT, "0/1", ".");
            let head =
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
            let mut w = og_io::bgzf::Writer::new(
                std::fs::File::create(&path).unwrap(),
                std::num::NonZero::<usize>::MIN,
            )
            .unwrap();
            w.write_all(format!("{head}{}\n", call.join("\t")).as_bytes())
                .unwrap();
            w.finish().unwrap();
            og_io::owned_index::own(std::path::Path::new(&path)).unwrap();
            let marker = format!("{path}{}", og_io::owned_index::MARKER);
            let mkfifo = |p: &std::path::Path| {
                assert!(
                    std::process::Command::new("mkfifo")
                        .arg(p)
                        .status()
                        .unwrap()
                        .success()
                );
            };
            let pipe = out.0.join("pipe");
            mkfifo(&pipe);
            for inside in [false, true] {
                std::fs::remove_file(&marker).unwrap();
                if inside {
                    mkfifo(std::path::Path::new(&marker));
                } else {
                    std::os::unix::fs::symlink(&pipe, &marker).unwrap();
                }
                let folder =
                    crate::collect::scan::FolderIndex::walk_within(&d.0.join("S")).unwrap();
                let (tx, rx) = std::sync::mpsc::channel();
                let p = path.clone();
                std::thread::spawn(move || {
                    let _ = tx.send(window(&p, &folder));
                });
                let got = rx
                    .recv_timeout(std::time::Duration::from_secs(10))
                    .unwrap_or_else(|_| panic!("inside {inside}: still reading the marker"));
                assert_eq!(got.unwrap(), vec![call.clone()], "inside {inside}");
            }
        }

        /// The marker turns into a link out of the sample folder after the
        /// folder check, again and again, while the window is read: the
        /// marker out of the folder is never trusted. It vouches for an
        /// index without the call, so a window read through it would miss
        /// the call; the marker in the folder vouches for nothing, so the
        /// VCF is streamed and the call is read.
        #[test]
        fn a_marker_swapped_for_a_link_out_of_the_folder_is_never_read() {
            use sha2::Digest;
            use std::io::Write;
            use std::sync::Arc;
            use std::sync::atomic::{AtomicBool, Ordering};
            let d = crate::testutil::Dir::new("g2-window-swap");
            let out = crate::testutil::Dir::new("g2-window-swap-out");
            let path = d.put("S/vcf/S.g.vcf.gz", "");
            let call = rec(POS, REF, ALT, "0/1", ".");
            let head =
                "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n";
            let bgzip = |p: &str, text: &str| {
                let mut w = og_io::bgzf::Writer::new(
                    std::fs::File::create(p).unwrap(),
                    std::num::NonZero::<usize>::MIN,
                )
                .unwrap();
                w.write_all(text.as_bytes()).unwrap();
                w.finish().unwrap();
            };
            bgzip(&path, &format!("{head}{}\n", call.join("\t")));
            og_io::owned_index::own(std::path::Path::new(&path)).unwrap();
            let marker = format!("{path}{}", og_io::owned_index::MARKER);
            let real = std::fs::read_to_string(&marker).unwrap();
            // An index of a VCF with no chr22 record, under the VCF's name.
            let other = out.0.join("other.vcf.gz").display().to_string();
            bgzip(
                &other,
                &format!("{head}chr1\t1\t.\tA\tG\t60\tPASS\t.\tGT\t0/1\n"),
            );
            let [tbi, _] = og_io::owned_index::sidecars(std::path::Path::new(&path));
            og_io::tabix_write::build(std::fs::File::open(&other).unwrap())
                .unwrap()
                .write_tbi(&tbi, true)
                .unwrap();
            let hex: String = sha2::Sha256::digest(std::fs::read(&tbi).unwrap())
                .iter()
                .map(|b| format!("{b:02x}"))
                .collect();
            let id: String = real.lines().skip(3).map(|l| format!("{l}\n")).collect();
            let away = out.0.join("away.og-index");
            std::fs::write(
                &away,
                format!("og-index 1\nindex S.g.vcf.gz.tbi\nsha256 {hex}\n{id}"),
            )
            .unwrap();
            // The marker og wrote vouches for the index it built, not this one.
            assert_eq!(
                og_io::owned_index::open(std::path::Path::new(&path)).map(|_| ()),
                None
            );
            std::fs::copy(&away, &marker).unwrap();
            assert_eq!(
                window(&path, &crate::collect::scan::FolderIndex::default()).unwrap(),
                Vec::<Vec<String>>::new(),
                "the marker out of the folder vouches for an index without the call"
            );
            std::fs::write(&marker, "inside, vouches for nothing\n").unwrap();
            let (file, tmp) = (d.0.join("file"), d.0.join("tmp"));
            std::fs::rename(&marker, &file).unwrap();
            let folder = crate::collect::scan::FolderIndex::walk_within(&d.0.join("S")).unwrap();
            // From the start, a link out of the folder is never read.
            std::os::unix::fs::symlink(&away, &marker).unwrap();
            assert_eq!(window(&path, &folder).unwrap(), vec![call.clone()]);
            let stop = Arc::new(AtomicBool::new(false));
            let swapper = {
                let (stop, marker) = (Arc::clone(&stop), marker.clone());
                std::thread::spawn(move || {
                    while !stop.load(Ordering::Relaxed) {
                        // Each rename replaces the marker at once: it is never
                        // missing, only a file in one moment and a link the next.
                        std::fs::hard_link(&file, &tmp).unwrap();
                        std::fs::rename(&tmp, &marker).unwrap();
                        std::os::unix::fs::symlink(&away, &tmp).unwrap();
                        std::fs::rename(&tmp, &marker).unwrap();
                    }
                })
            };
            let start = std::time::Instant::now();
            let mut reads = 0usize;
            let mut wrong = None;
            while wrong.is_none() && start.elapsed() < std::time::Duration::from_secs(3) {
                let got = window(&path, &folder);
                reads += 1;
                if got.as_ref() != Ok(&vec![call.clone()]) {
                    wrong = Some(got);
                }
            }
            stop.store(true, Ordering::Relaxed);
            swapper.join().unwrap();
            assert_eq!(
                wrong, None,
                "after {reads} reads: the marker out of the folder was read"
            );
        }

        #[test]
        fn unindexed_window_retains_only_overlaps() {
            use std::io::Write;
            let d = crate::testutil::Dir::new("g2-window-bounded");
            let path = d.put("calls.vcf", "##fileformat=VCFv4.2\n");
            let mut f = std::io::BufWriter::new(
                std::fs::OpenOptions::new()
                    .append(true)
                    .open(&path)
                    .unwrap(),
            );
            writeln!(f, "chr21\t1\t.\tA\tT\t.\tPASS\t.").unwrap();
            writeln!(f, "chr22\t1\t.\tA\tT\t.\tPASS\t.").unwrap();
            let block = rec(
                SPAN.0 - 20,
                "A",
                "<NON_REF>",
                "0/0",
                &format!("END={}", SPAN.1),
            );
            let call = rec(POS, REF, ALT, "0/1", ".");
            writeln!(f, "{}", block.join("\t")).unwrap();
            writeln!(f, "{}", call.join("\t")).unwrap();
            for i in 1..=250_000 {
                writeln!(f, "chr22\t{}\t.\tA\tT\t.\tPASS\t.", SPAN.1 + i).unwrap();
            }
            f.flush().unwrap();
            let records = window(&path, &crate::collect::scan::FolderIndex::default()).unwrap();
            assert_eq!(records.len(), 2);
            assert_eq!(records, vec![block, call]);
        }

        fn rec(pos: i64, r: &str, a: &str, gt: &str, info: &str) -> Vec<String> {
            [
                CHROM,
                &pos.to_string(),
                ".",
                r,
                a,
                "50",
                "PASS",
                info,
                "GT:GQ",
                &format!("{gt}:40"),
            ]
            .iter()
            .map(|x| (*x).to_owned())
            .collect()
        }

        #[test]
        fn the_marker_is_a_six_base_deletion_of_the_context() {
            let h = haplotype().expect("REF is the GRCh38 bases");
            assert_eq!(CONTEXT.len() - h.len(), 6);
        }

        #[test]
        fn g2_left_aligned_is_one_copy() {
            let g = read_g2(&[rec(POS, REF, ALT, "0/1", ".")], false);
            assert_eq!((g.status, g.copies), ("called", Some(1)));
        }

        #[test]
        fn g2_shifted_is_matched() {
            // The same deletion written three bases to the right: TAATTA>T
            // after AATAATTATAA's repeat gives the same sequence.
            let g = read_g2(&[rec(36_265_998, "ATTATA", "A", "1/1", ".")], false);
            assert_eq!(g.status, "not_read", "{g:?}");
            let shifted = rec(36_265_996, "ATAATTA", "A", "1/1", ".");
            let g = read_g2(&[shifted], false);
            assert_eq!((g.status, g.copies), ("called", Some(2)), "{g:?}");
        }

        #[test]
        fn reference_block_over_span_reads_zero() {
            let g = read_g2(
                &[rec(36_265_990, "A", "<NON_REF>", "0/0", "END=36266010")],
                true,
            );
            assert_eq!((g.status, g.copies), ("called", Some(0)));
        }

        #[test]
        fn vcf_without_record_is_no_call_record() {
            let g = read_g2(&[], false);
            assert_eq!((g.status, g.copies), ("no_call_record", None));
            let g = read_g2(&[], true);
            assert_eq!(g.status, "not_covered");
        }

        #[test]
        fn two_g2_records_are_not_read() {
            let a = rec(POS, REF, ALT, "0/1", ".");
            let b = rec(36_265_996, "ATAATTA", "A", "0/1", ".");
            let g = read_g2(&[a, b], false);
            assert_eq!(g.status, "not_read");
            assert!(g.text.contains("more than one record"));
        }

        /// The GRCh38 bases `a..=b` of the pinned context.
        fn ctx(a: i64, b: i64) -> &'static str {
            &CONTEXT[(a - CONTEXT_START) as usize..=(b - CONTEXT_START) as usize]
        }

        /// The tested record, with its filter and GQ.
        fn call(pos: i64, r: &str, a: &str, gt: &str, filter: &str) -> Vec<String> {
            let mut x = rec(pos, r, a, gt, ".");
            x[6] = filter.to_owned();
            x
        }

        fn block(end: i64) -> Vec<String> {
            let mut x = rec(36_265_900, "A", "<*>", "0/0", &format!("END={end}"));
            x[9] = "0/0:50".into();
            x
        }

        // The checks of tests/test_genotype_rules_indels.py, which tested the
        // Python G2 reader before this port replaced it.
        #[test]
        fn left_aligned_and_right_shifted_count_each_copy() {
            let right = (
                36_265_999,
                ctx(36_265_999, 36_266_005),
                ctx(36_265_999, 36_265_999),
            );
            for (p, r, a) in [(POS, REF, ALT), right] {
                for (gt, n) in [("0/1", 1), ("1|1", 2)] {
                    let g = read_g2(&[rec(p, r, a, gt, ".")], false);
                    assert_eq!((g.status, g.copies), ("called", Some(n)), "{p} {gt}: {g:?}");
                }
            }
            let two = read_g2(
                &[
                    rec(POS, REF, ALT, "0/1", "."),
                    rec(right.0, right.1, right.2, "0/1", "."),
                ],
                false,
            );
            assert_eq!((two.status, two.copies), ("not_read", None));
        }

        #[test]
        fn a_reference_block_keeps_its_gq_and_no_record_is_unresolved() {
            let g = read_g2(&[block(36_266_100)], true);
            assert_eq!(
                (g.status, g.copies, g.gq.as_str()),
                ("called", Some(0), "50")
            );
            let g = read_g2(&[], false);
            assert_eq!((g.status, g.copies), ("no_call_record", None));
            let g = read_g2(&[], true);
            assert_eq!((g.status, g.copies), ("not_covered", None));
            let g = read_g2(&[block(36_266_000)], true);
            assert_eq!(
                g.status, "not_covered",
                "a block that stops inside the span"
            );
        }

        #[test]
        fn anything_else_inside_the_span_is_not_read() {
            let snv = ctx(36_266_001, 36_266_001);
            let other = if snv == "G" { "C" } else { "G" };
            for (what, r) in [
                ("a no-call", call(POS, REF, ALT, "./.", "PASS")),
                ("a filtered G2 call", call(POS, REF, ALT, "0/1", "RefCall")),
                (
                    "an SNV inside the span",
                    call(36_266_001, snv, other, "0/1", "PASS"),
                ),
                (
                    "a 5-base deletion",
                    call(POS, ctx(POS, 36_266_000), "A", "0/1", "PASS"),
                ),
                (
                    "a REF that is not GRCh38",
                    call(POS, "CATAATT", "C", "0/1", "PASS"),
                ),
            ] {
                let g = read_g2(&[block(36_266_100), r], true);
                assert_eq!((g.status, g.copies), ("not_read", None), "{what}: {g:?}");
            }
        }

        /// Decision D10: a call below GQ 20, or a reference call the caller
        /// filtered, is not read, so it gives no G2 count; GQ 20 and a
        /// missing GQ are read.
        #[test]
        fn low_quality_calls_over_the_span_are_not_read() {
            let gq = |mut r: Vec<String>, q: &str| {
                let gt = r[9].split(':').next().unwrap_or(".").to_owned();
                r[9] = format!("{gt}:{q}");
                r
            };
            for q in ["0", "5", "19", "19.5"] {
                let g = read_g2(&[gq(rec(POS, REF, ALT, "1/1", "."), q)], false);
                assert_eq!((g.status, g.copies), ("not_read", None), "G2 1/1 at GQ {q}");
                assert!(g.text.contains("below 20"), "{g:?}");
                let g = read_g2(&[gq(block(36_266_100), q)], true);
                assert_eq!((g.status, g.copies), ("not_read", None), "block at GQ {q}");
            }
            let mut lowqual = block(36_266_100);
            lowqual[6] = "LowQual".into();
            let g = read_g2(&[lowqual], true);
            assert_eq!((g.status, g.copies), ("not_read", None), "{g:?}");
            // Controls: GQ 20, a missing GQ and a RefCall block stay readable.
            for q in ["20", "."] {
                let g = read_g2(&[gq(rec(POS, REF, ALT, "1/1", "."), q)], false);
                assert_eq!(
                    (g.status, g.copies),
                    ("called", Some(2)),
                    "G2 1/1 at GQ {q}"
                );
                let g = read_g2(&[gq(block(36_266_100), q)], true);
                assert_eq!((g.status, g.copies), ("called", Some(0)), "block at GQ {q}");
            }
            let mut refcall = block(36_266_100);
            refcall[6] = "RefCall".into();
            assert_eq!(read_g2(&[refcall], true).copies, Some(0));
            // Two G2 copies at GQ 5 no longer read G2/G2 when G1 is not read.
            let weak = read_g2(&[gq(rec(POS, REF, ALT, "1/1", "."), "5")], false);
            assert_eq!(combine(".", "low_gq", &weak).0, ".");
        }

        /// A record with an explicit depth of 0 holds no read: a reference
        /// block with MIN_DP 0 (or DP 0) covers nothing, even without a GQ,
        /// and a G2 call at DP 0 is not read. A missing depth stays readable.
        #[test]
        fn zero_depth_records_over_the_span_are_not_read() {
            let fmt = |mut r: Vec<String>, keys: &str, vals: &str| {
                r[8] = keys.to_owned();
                r[9] = vals.to_owned();
                r
            };
            for (keys, vals) in [
                ("GT:MIN_DP", "0/0:0"),
                ("GT:GQ:MIN_DP", "0/0:.:0"),
                ("GT:DP:GQ:MIN_DP", "0/0:0:50:0"),
                ("GT:DP", "0/0:0"),
            ] {
                let g = read_g2(&[fmt(block(36_266_100), keys, vals)], true);
                assert_eq!((g.status, g.copies), ("not_covered", None), "{vals}");
            }
            let g = read_g2(
                &[fmt(rec(POS, REF, ALT, "1/1", "."), "GT:DP", "1/1:0")],
                false,
            );
            assert_eq!((g.status, g.copies), ("not_read", None), "{g:?}");
            assert!(g.text.contains("no reads"), "{g:?}");
            // Controls: a covered block, and one with no depth field.
            for (keys, vals) in [
                ("GT:MIN_DP", "0/0:12"),
                ("GT", "0/0"),
                ("GT:MIN_DP", "0/0:."),
            ] {
                let g = read_g2(&[fmt(block(36_266_100), keys, vals)], true);
                assert_eq!((g.status, g.copies), ("called", Some(0)), "{vals}");
            }
            // With one G1 copy, a zero-depth block leaves APOL1 unresolved.
            let g = read_g2(&[fmt(block(36_266_100), "GT:MIN_DP", "0/0:0")], true);
            assert_eq!(combine("G0/G1", "called", &g).0, ".");
        }

        #[test]
        fn records_outside_the_span_are_skipped() {
            let mut chr21 = rec(POS, REF, ALT, "1/1", ".");
            chr21[0] = "chr21".into();
            let g = read_g2(
                &[
                    block(36_266_100),
                    call(36_266_100, "A", "G", "0/1", "PASS"),
                    chr21,
                ],
                true,
            );
            assert_eq!((g.status, g.copies), ("called", Some(0)));
            // Control: a 6-base deletion anchored right after the span is not G2.
            let out = rec(
                36_266_006,
                ctx(36_266_006, 36_266_012),
                ctx(36_266_006, 36_266_006),
                "1/1",
                ".",
            );
            assert_eq!(read_g2(&[block(36_266_100), out], true).copies, Some(0));
        }

        #[test]
        fn combine_reads_every_count_and_refuses_three_copies() {
            let called = |c: i64| G2 {
                status: "called",
                copies: Some(c),
                gq: ".".into(),
                text: "t".into(),
                source: None,
                source_first: false,
            };
            for (g1, c, label) in [
                ("G0/G0", 0, "G0/G0"),
                ("G0/G0", 1, "G0/G2"),
                ("G0/G0", 2, "G2/G2"),
                ("G0/G1", 0, "G0/G1"),
                ("G0/G1", 1, "G1/G2"),
                ("G1/G1", 0, "G1/G1"),
            ] {
                let (got, reading) = combine(g1, "called", &called(c));
                let word = match label.matches("G1").count() + label.matches("G2").count() {
                    0 => "No G1 and no G2",
                    1 => "One APOL1 risk copy",
                    _ => "Two APOL1 risk copies",
                };
                assert_eq!(got, label);
                assert!(reading.contains(word), "{label}: {reading}");
            }
            let (got, reading) = combine("G1/G1", "called", &called(1));
            assert_eq!(got, ".");
            assert!(reading.contains("never share"), "{reading}");
            assert_eq!(combine(".", "not_covered", &called(1)).0, ".");
            let (got, reading) = combine(".", "not_covered", &called(2));
            assert_eq!(got, "G2/G2");
            assert!(reading.contains("Two APOL1 risk copies"));
            let unread = G2 {
                status: "not_read",
                copies: None,
                text: "G2 x.".into(),
                ..called(0)
            };
            let (got, reading) = combine("G0/G1", "called", &unread);
            assert_eq!(got, ".");
            assert!(reading.contains("1 G1 copy detected"));
            assert!(reading.contains("combined APOL1 genotype is unresolved"));
            assert!(!reading.contains("G2 x."));
        }

        #[test]
        fn apol1_withholds_combined_call_until_g2_is_observed() {
            let g2 = read_g2(&[rec(POS, REF, ALT, "0/1", ".")], false);
            assert_eq!(combine("G0/G1", "called", &g2).0, "G1/G2");

            for absent in [read_g2(&[], false), read_g2(&[], true)] {
                for (g1, count) in [("G0/G0", 0), ("G0/G1", 1), ("G1/G1", 2)] {
                    let (label, reading) = combine(g1, "called", &absent);
                    assert_eq!(absent.copies, None);
                    assert_eq!(label, ".");
                    assert!(reading.contains(&g1_label(count)));
                    assert!(reading.contains("combined APOL1 genotype is unresolved"));
                }
            }

            let reference = read_g2(&[block(36_266_100)], true);
            assert_eq!(reference.copies, Some(0));
            assert_eq!(combine("G0/G0", "called", &reference).0, "G0/G0");
            let (label, reading) = combine("G0/G1", "called", &reference);
            assert_eq!(label, "G0/G1");
            assert!(reading.contains("adjusted odds ratio 1.18"));
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::collect::{Group, Input, collect};
    use crate::testutil::Dir;
    use pycompat::json::Value;

    /// A low_gq row (decision D10: a call below GQ 20, or one the caller
    /// filtered) has its own count, so it does not drop out of the totals.
    #[test]
    fn low_gq_rows_are_counted() {
        let d = Dir::new("c-traits-low-gq");
        d.put(
            "S/traits/S_traits.tsv",
            "rsid\tgene\ttrait\tgenotype\tstatus\treading\tancestry\tnote\tpmids\n\
rs1\tX\tx\tA/A\tcalled\tr\ta\tn\tp\n\
rs2\tX\tx\tA/G\tlow_gq\tnot read\ta\tn\tp\n\
rs3\tX\tx\tC/C\tlow_gq\tnot read\ta\tn\tp\n\
rs4\tX\tx\t.\tnot_covered\tnot read\ta\tn\tp\n\
rs429358\tAPOE\tx\tC/C\tlow_gq\tnot read\ta\tn\tp\n",
        );
        let input = Input {
            sample: "S".into(),
            sample_dir: d.path("S"),
            declared_sex: None,
            assets: d.path("assets"),
            group: Group::C,
            tables: concat!(env!("CARGO_MANIFEST_DIR"), "/../../../bin").into(),
        };
        let v = collect(&input).unwrap().to_json();
        let Value::Object(top) = &v else {
            panic!("{v:?}")
        };
        let Some(Value::Object(sections)) = top.get("sections") else {
            panic!("{v:?}")
        };
        let Some(Value::Object(traits)) = sections.get("traits") else {
            panic!("{v:?}")
        };
        let Some(Value::Object(data)) = traits.get("data") else {
            panic!("{traits:?}")
        };
        // The APOE rows are left out of the counts, as for the other statuses.
        for (k, n) in [
            ("called", 1),
            ("not_covered", 1),
            ("other_allele", 0),
            ("low_gq", 2),
        ] {
            assert_eq!(data.get(k), Some(&Value::Int(n.into())), "{k}: {data:?}");
        }
    }
}
