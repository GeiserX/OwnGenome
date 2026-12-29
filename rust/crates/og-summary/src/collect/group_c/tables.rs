//! The sections that read one step table each: the couple screen, the
//! polygenic scores, fine ancestry, telomeres, the haplogroups, the Y-STR
//! panel, the raw-data export, blood groups, archaic and ancient ancestry
//! and Lp(a). The opt-in steps' tables are in `optin`.

use super::util::{
    Obj, at, base, count, get_default, isdigit, kv_dot, kv_get, metric_map, opt_s, or, or_dot,
    ragged, round, s, strs, table,
};
use super::{Ctx, Found, Out};
use crate::collect::sections::{num, py_error};
use indexmap::IndexMap;
use pycompat::json::Value;
use pycompat::text::b64encode as b64;

/// Python's `sorted(need)` of a set, as its list repr.
fn sorted_repr(need: &[&str]) -> String {
    let mut v: Vec<&str> = need.to_vec();
    v.sort_unstable();
    format!(
        "[{}]",
        v.iter()
            .map(|k| crate::repr(k))
            .collect::<Vec<_>>()
            .join(", ")
    )
}

fn int_of(x: &str) -> Result<i128, String> {
    crate::int(x).map_err(|e| py_error("ValueError", &e))
}

fn opt_num(x: Option<&str>) -> Value {
    num(x).map_or(Value::Null, Value::Float)
}

/// The base64 of a picture under `limit` bytes, else `null`.
fn picture(f: Option<Found>, limit: u64) -> Result<Value, String> {
    let Some(f) = f else { return Ok(Value::Null) };
    let size = std::fs::metadata(&f.path)
        .map_err(|e| super::util::os_note(&crate::os_error(&e, &f.path)))?
        .len();
    if size >= limit {
        return Ok(Value::Null);
    }
    let bytes =
        std::fs::read(&f.path).map_err(|e| super::util::os_note(&crate::os_error(&e, &f.path)))?;
    Ok(s(&b64(&bytes)))
}

// --- step 39 --------------------------------------------------------------------

/// The words step 39 adds to a one-partner row's `offspring_risk` when the
/// partner without a finding was not fully assessed for that gene. The
/// summary lists such a row, which the one-partner count alone would hide.
pub const ONE_PARTNER_NOT_ASSESSED: &str = "; the other partner not fully assessed";

pub fn couple(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("couple/{}_couple_carrier.tsv", c.s())) else {
        return c.refused_family("couple", &format!("{}_couple_carrier.tsv", c.s()));
    };
    let t = table(&p.path, true)?;
    let need = [
        "gene",
        "condition",
        "result",
        "offspring_risk",
        "partner_a",
        "findings_a",
        "partner_b",
        "findings_b",
        "explanation",
    ];
    if need.iter().any(|k| !t.has(k)) {
        return Err(format!(
            "{} lacks a column of {}",
            base(&p.path),
            need.join(", ")
        ));
    }
    if t.rows.is_empty() {
        c.partner_not_refused()?;
    }
    let sample = c.sample;
    let cell = |r: &pycompat::csv::DictRow, k: &str| r.get(k).flatten().unwrap_or("").to_owned();
    let mut expected_partner: Option<String> = None;
    for (i, r) in t.rows.iter().enumerate() {
        let pa = cell(r, "partner_a");
        let pb = cell(r, "partner_b");
        let bad_pair = pa.is_empty() || pb.is_empty() || pa == pb || (pa != sample && pb != sample);
        let other = if pa == sample { pb.clone() } else { pa.clone() };
        let partner_drift = match &expected_partner {
            None => {
                if !bad_pair {
                    expected_partner = Some(other);
                }
                false
            }
            Some(prev) => prev != &other,
        };
        let bad = ragged(r, &need)
            || bad_pair
            || partner_drift
            || !matches!(
                cell(r, "result").as_str(),
                "shared" | "x_linked" | "one_partner" | "unresolved"
            );
        if bad {
            return Err(format!(
                "{} line {} is not a row of {sample}'s couple table",
                base(&p.path),
                i + 2
            ));
        }
        c.not_refused(&[pa, pb])?;
    }
    // Step 06's cDNA read check of a partner's hits, as the table gives it.
    // A table from before these columns says nothing of it: null, not clear.
    let check = |r: &pycompat::csv::DictRow, who: &str| {
        opt_s(
            r.get(&format!("cdna_check_{who}"))
                .flatten()
                .filter(|v| !v.is_empty()),
        )
    };
    let side = |r: &pycompat::csv::DictRow| {
        let (own, other) = if cell(r, "partner_a") == sample {
            ("a", "b")
        } else {
            ("b", "a")
        };
        let row = Obj::new()
            .set("gene", s(&cell(r, "gene")))
            .set("condition", s(&cell(r, "condition")))
            .set("risk", s(&cell(r, "offspring_risk")))
            .set("own", s(&cell(r, &format!("findings_{own}"))))
            .set(
                "partner_findings",
                s(&cell(r, &format!("findings_{other}"))),
            )
            .set("explanation", s(&cell(r, "explanation")))
            .set("own_cdna_check", check(r, own))
            .set("partner_cdna_check", check(r, other));
        if t.has("genotype_model") {
            row.set("genotype_model", s(&cell(r, "genotype_model")))
                .val()
        } else {
            row.val()
        }
    };
    let partner = t.rows.first().map(|r| {
        if cell(r, "partner_a") == sample {
            cell(r, "partner_b")
        } else {
            cell(r, "partner_a")
        }
    });
    let show_secondary = c.secondary_findings;
    let visible = |kind| {
        t.rows.iter().filter(move |r| {
            cell(r, "result") == kind
                && (show_secondary || !crate::secondary_findings::hides(&cell(r, "gene")))
        })
    };
    let of = |kind| Value::Array(visible(kind).map(side).collect());
    // The one-partner rows that rest on a hit the cDNA read check flagged or
    // did not check; null for a table that does not say.
    let unconfirmed = if t.has("cdna_check_a") && t.has("cdna_check_b") {
        let sure = |r: &pycompat::csv::DictRow| {
            ["cdna_check_a", "cdna_check_b"]
                .iter()
                .all(|k| matches!(cell(r, k).as_str(), "clear" | "."))
        };
        count(visible("one_partner").filter(|r| !sure(r)).count())
    } else {
        Value::Null
    };
    let unassessed: Vec<Value> = visible("one_partner")
        .filter(|r| cell(r, "offspring_risk").ends_with(ONE_PARTNER_NOT_ASSESSED))
        .map(side)
        .collect();
    // `one_partner` counts every one-partner row, as it did before the
    // list below existed, so a saved summary of any version reads the same:
    // a reader takes the rows listed under `one_partner_not_assessed` from
    // it for the one-partner-only count.
    let mut v = Obj::new()
        .set("partner", opt_s(partner.as_deref()))
        .set("shared", of("shared"))
        .set("x_linked", of("x_linked"))
        .set("one_partner", count(visible("one_partner").count()))
        .set("one_partner_unconfirmed", unconfirmed);
    // Rows a reader must see that the counts would hide, kept only when any.
    if visible("unresolved").next().is_some() {
        v = v.set("unresolved", of("unresolved"));
    }
    if !unassessed.is_empty() {
        v = v.set("one_partner_not_assessed", Value::Array(unassessed));
    }
    let v = v.val();
    Ok(Some((p, v)))
}

// --- step 25 --------------------------------------------------------------------

pub fn prs(c: &Ctx<'_>) -> Out {
    let s_ = c.s();
    let Some(p) = c.find1(format!("prs/{s_}_prs_summary.tsv")) else {
        return Ok(None);
    };
    let t = table(&p.path, false)?;
    let list = c.asset("pgs_scores.tsv");
    let labels = if crate::is_file(&list) {
        Some(og_steps::prs::Labels::read(std::path::Path::new(&list))?)
    } else {
        None
    };
    let mut rows = Vec::new();
    let mut adjusted = false;
    for r in &t.rows {
        let pct = or(r, "Percentile", "");
        let pct = if pct == "NA" { String::new() } else { pct };
        adjusted |= !pct.is_empty();
        let group = match r.get("Ancestry_Group") {
            None => s(""),
            Some(Some("NA")) => s(""),
            Some(v) => opt_s(v),
        };
        let evaluated = match r.get("Evaluated_In") {
            Some(Some(x)) => strs(x.split(';').filter(|x| !x.is_empty())),
            _ => Value::Null,
        };
        let mut row = Obj::new()
            .set("condition", get_default(r, "Condition", ""))
            .set("pgs_id", get_default(r, "PGS_ID", ""))
            .set("score", get_default(r, "Score_SUM", ""))
            .set("matched", get_default(r, "Variants_Matched", ""))
            .set("total", get_default(r, "Variants_Total", ""))
            .set("chrx", get_default(r, "ChrX", ""))
            .set("ambiguous", get_default(r, "Ambiguous", ""))
            .set("applies_to", get_default(r, "Applies_To", ""))
            .set("sex_check", get_default(r, "Sex_Check", ""))
            .set("percentile", s(&pct))
            .set("group", group)
            .set("evaluated_in", evaluated)
            .set("effect", s(&or(r, "Effect", "")));
        // Why a panel run gave no percentile (og prs table --target writes
        // the column): the input listed variants only. Older tables have none.
        if r.get("Percentile_Note").is_some() {
            row.put("percentile_note", s(&or(r, "Percentile_Note", "")));
        }
        // Optional numeric measurements. A zero Z or weight share is valid.
        if !pct.is_empty()
            && let Some(z) = num(r.get("Z_norm2").flatten()).filter(|z| z.is_finite())
            && let Some(rank) =
                num(r.get("Percentile_norm2").flatten()).filter(|p| (0.0..=100.0).contains(p))
        {
            row.put("z_norm2", Value::Float(z));
            row.put("percentile_norm2", Value::Float(rank));
        }
        if let Some(w) =
            num(r.get("Weight_Matched_Pct").flatten()).filter(|p| (0.0..=100.0).contains(p))
        {
            row.put("weight_matched_pct", Value::Float(w));
        }
        // A score pgsc_calc did not compute (Score_SUM NA): its match rate
        // says why (under pgsc_calc's 75% minimum overlap).
        if r.get("Score_SUM") == Some(Some("NA")) {
            row.put("matched_pct", s(&or(r, "Matched_Pct", "")));
        }
        // A score of a measured level (the list's kind column): the reports
        // say a higher score means a higher level, not a higher risk.
        if let Some(l) = &labels
            && l.measurement(&or(r, "PGS_ID", ""))
        {
            row.put("kind", s(og_steps::prs::MEASUREMENT));
        }
        rows.push(row.val());
    }
    let mut out = Obj::new()
        .set("scores", Value::Array(rows))
        .set("adjusted", Value::Bool(adjusted));
    // The academic-only scores this run did not score, by the rule og prs
    // format uses (the list's licence column, or the shipped four): it
    // leaves them out without --academic (PRS_ACADEMIC=true). Only when the
    // list is there to say which they are.
    if let Some(labels) = &labels {
        let scored: Vec<&str> = t
            .rows
            .iter()
            .filter_map(|r| r.get("PGS_ID").flatten())
            .collect();
        let skipped: Vec<Value> = og_steps::prs::academic_ids(labels)
            .iter()
            .filter(|id| !scored.contains(&id.as_str()))
            .map(|id| {
                Obj::new()
                    .set("pgs_id", s(id))
                    .set("condition", s(labels.trait_of(id).unwrap_or("")))
                    .set("reason", s(og_steps::prs::ACADEMIC_REASON))
                    .val()
            })
            .collect();
        if !skipped.is_empty() {
            out.put("skipped", Value::Array(skipped));
        }
    }
    if let Some(a) = c.find(&[
        format!("ancestry/{s_}_ancestry.tsv"),
        format!("prs/{s_}_ancestry.tsv"),
    ]) {
        let mut kv: IndexMap<String, Value> = IndexMap::new();
        for r in table(&a.path, false)?.rows {
            if let Some(Some(k)) = r.get("key")
                && !k.is_empty()
            {
                kv.insert(k.to_owned(), get_default(&r, "value", ""));
            }
        }
        let g = |k: &str| kv.get(k).cloned().unwrap_or_else(|| s(""));
        // A sample whose two most probable groups each reach 0.2 sits
        // between them, so its match to one group is low-confidence too,
        // though pgsc_calc flags only a top probability under 0.5. A table
        // without two probabilities says nothing either way.
        let population = match kv.get("population") {
            Some(Value::Str(p)) => p.as_str(),
            _ => "",
        };
        let probs = crate::prs::probabilities(kv.iter().filter_map(|(k, v)| match v {
            Value::Str(v) => Some((k.as_str(), v.as_str())),
            _ => None,
        }));
        let mixed = crate::prs::mixed(&probs, population);
        let between = matches!(mixed, Some((true, _)));
        let mut anc = Obj::new()
            .set("population", g("population"))
            .set("panel", g("reference_panel"))
            .set(
                "low_confidence",
                if between {
                    s("True")
                } else {
                    g("population_low_confidence")
                },
            );
        if let Some((between, second)) = mixed {
            let flag = if between { "True" } else { "False" };
            anc = anc
                .set("mixed", s(flag))
                .set("second_population", s(&second));
        }
        // How many reference samples each percentile ranks the score among
        // (og prs table counts them); older tables have no such row.
        if let Some(Value::Str(n)) = kv.get("reference_group_size")
            && !n.is_empty()
        {
            anc = anc.set("group_size", s(n));
        }
        out.put("ancestry", anc.val());
    }
    Ok(Some((p, out.val())))
}

// --- step 26b -------------------------------------------------------------------

pub fn ancestry_fine(c: &Ctx<'_>) -> Out {
    let s_ = c.s();
    let Some(p) = c.find1(format!("ancestry_fine/{s_}_ancestry_fine.tsv")) else {
        return Ok(None);
    };
    let t = table(&p.path, false)?;
    let need = ["level", "code", "group", "fraction", "se", "low", "high"];
    if !t.first_has(&need) {
        return Err(format!(
            "{} has no rows or lacks a column of {}",
            base(&p.path),
            sorted_repr(&need)
        ));
    }
    let levels = ["continent", "region", "painting", "left_out", "not_painted"];
    let mut by: IndexMap<&str, Vec<Value>> = levels.iter().map(|l| (*l, Vec::new())).collect();
    // How far the fractions' evidence reaches: the `coverage` rows carry a
    // count in their fraction column (genotyped SNVs, autosomes, blocks).
    let mut coverage = Obj::new();
    let mut covered = false;
    for r in &t.rows {
        let Some(Some(level)) = r.get("level") else {
            continue;
        };
        if level == "coverage" {
            if let Some(Some(code)) = r.get("code")
                && ["snvs", "autosomes", "blocks"].contains(&code)
            {
                let n = at(r, "fraction")?
                    .and_then(|v| v.parse::<i128>().ok())
                    .map_or(Value::Null, Value::Int);
                coverage = coverage.set(code, n);
                if code == "blocks" {
                    // "blocks of 5 cM": the block size the projection used.
                    coverage = coverage.set("blocks_label", opt_s(at(r, "group")?));
                }
                covered = true;
            }
            continue;
        }
        if let Some(list) = by.get_mut(level) {
            list.push(
                Obj::new()
                    .set("code", opt_s(at(r, "code")?))
                    .set("group", opt_s(at(r, "group")?))
                    .set("fraction", opt_num(at(r, "fraction")?))
                    .set("low", opt_num(at(r, "low")?))
                    .set("high", opt_num(at(r, "high")?))
                    .val(),
            );
        }
    }
    let mut out = Obj::new();
    for (k, v) in by {
        out.put(k, Value::Array(v));
    }
    if covered {
        out.put("coverage", coverage.val());
    }
    out.put("min_references", count(og_ancestry::MIN_REFERENCES));
    let png = c.find1(format!("ancestry_fine/{s_}_painting.png"));
    out.put("painting_png", Value::Null);
    out.put(
        "legend",
        Value::Array(
            og_ancestry::COLOURS
                .iter()
                .map(|(code, rgb)| {
                    Obj::new()
                        .set("code", s(code))
                        .set(
                            "group",
                            s(og_ancestry::label(og_ancestry::Level::Continent, code)),
                        )
                        .set(
                            "colour",
                            s(&format!("#{:02x}{:02x}{:02x}", rgb[0], rgb[1], rgb[2])),
                        )
                        .val()
                })
                .collect(),
        ),
    );
    out.put("painting_png", picture(png, 2_000_000)?);
    Ok(Some((p, out.val())))
}

// --- step 44 --------------------------------------------------------------------

pub fn ancient(c: &Ctx<'_>) -> Out {
    let s_ = c.s();
    let Some(p) = c.find1(format!("ancient/{s_}_ancient.tsv")) else {
        return Ok(None);
    };
    let t = table(&p.path, false)?;
    let need = [
        "rank", "group", "n", "distance", "dates", "country", "locality",
    ];
    if !t.first_has(&need) {
        return Err(format!(
            "{} has no rows or lacks a column of {}",
            base(&p.path),
            sorted_repr(&need)
        ));
    }
    let info = match c.find1(format!("ancient/{s_}_ancient_info.tsv")) {
        Some(ip) => metric_map(&table(&ip.path, false)?, "key", "value"),
        None => IndexMap::new(),
    };
    let nearest = t
        .rows
        .iter()
        .map(|r| {
            need.iter()
                .fold(Obj::new(), |o, k| o.set(k, opt_s(r.get(k).flatten())))
                .val()
        })
        .collect();
    let mut out = Obj::new().set("nearest", Value::Array(nearest));
    for k in [
        "release",
        "sites_used",
        "panel_sites",
        "ancient_people",
        "ancient_groups",
        "present_day_people",
    ] {
        out.put(k, s(&kv_dot(&info, k)));
    }
    let svg = c.find1(format!("ancient/{s_}_ancient_pca.svg"));
    out.put("plot_svg", picture(svg, 3_000_000)?);
    Ok(Some((p, out.val())))
}

// --- step 10 --------------------------------------------------------------------

const GENOME_BASES: f64 = 3.1e9;
const TELOMERE_FLOOR_PER_30X: f64 = 2000.0;
/// The floor never drops below this count: on a shallow BAM the
/// depth-scaled floor falls toward zero, while the Poisson noise of a count
/// depends on the count itself (500 reads: about 9% either way at 95%).
const TELOMERE_FLOOR_MIN: f64 = 500.0;

pub fn telomere(c: &Ctx<'_>) -> Out {
    let s_ = c.s();
    let Some(p) = c.find(&[
        format!("telomere/{s_}/{s_}/{s_}_summary.tsv"),
        format!("telomere/{s_}/{s_}_summary.tsv"),
        "telomere/**/*_summary.tsv".to_owned(),
    ]) else {
        return Ok(None);
    };
    let lines: Vec<Vec<String>> = super::util::lines(&p.path)?
        .into_iter()
        .filter(|l| !pycompat::num::py_strip(l).is_empty())
        .map(|l| l.split('\t').map(str::to_owned).collect())
        .collect();
    if lines.len() < 2 {
        return Ok(Some((p, Obj::new().set("tel_content", s(".")).val())));
    }
    let (head, row) = (&lines[0], &lines[1]);
    let i = head.iter().position(|h| h == "tel_content").unwrap_or(10);
    let mut out = Obj::new().set("tel_content", s(row.get(i).map_or(".", String::as_str)));
    let col = |names: &[&str]| -> Option<&str> {
        names.iter().find_map(|n| {
            head.iter()
                .position(|h| h == n)
                .and_then(|i| row.get(i))
                .map(String::as_str)
        })
    };
    // TelomereHunter writes 0 when no read falls in its GC normalization
    // bins: the ratio is undefined then, not zero.
    if num(col(&["total_reads_with_tel_gc"])) == Some(0.0) {
        out.put("tel_content", s("not assessed"));
        out.put(
            "content_check",
            s("no reads in the 48-52% GC normalization bins, so the ratio is undefined"),
        );
    }
    let intratel = num(col(&["intratel_reads", "intratelomeric_reads"]));
    let total = num(col(&["total_reads"]));
    let lengths: Vec<f64> = col(&["read_lengths", "read_length"])
        .unwrap_or("")
        .split([',', ';', '|', ' '])
        .filter_map(|x| num(Some(x)))
        .filter(|x| *x != 0.0)
        .collect();
    let Some(intratel) = intratel else {
        out.put(
            "read_check",
            s("no intratelomeric read count in the summary"),
        );
        return Ok(Some((p, out.val())));
    };
    out.put(
        "intratelomeric_reads",
        Value::Int(crate::trunc(intratel).map_err(|e| py_error("OverflowError", &e))?),
    );
    let total = total.filter(|t| *t != 0.0);
    let (Some(total), false) = (total, lengths.is_empty()) else {
        out.put(
            "read_check",
            s("depth unknown (no total_reads or read_lengths in the summary): not checked"),
        );
        return Ok(Some((p, out.val())));
    };
    let longest = lengths.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let depth = total * longest / GENOME_BASES;
    let scaled = TELOMERE_FLOOR_PER_30X * depth / 30.0;
    // Not f64::max: a depth that is not a number stays one, as before.
    let floor = if scaled < TELOMERE_FLOOR_MIN {
        TELOMERE_FLOOR_MIN
    } else {
        scaled
    };
    out.put("depth", round(depth, 1));
    let fl = pycompat::fmt::round_int(floor)
        .map_err(|e| py_error(e.exception(), "cannot round"))
        .and_then(|x| crate::trunc(x).map_err(|e| py_error("OverflowError", &e)))?;
    out.put("read_floor", Value::Int(fl));
    out.put("low_reads", Value::Bool(intratel < floor));
    Ok(Some((p, out.val())))
}

// --- steps 12 and 37 ------------------------------------------------------------

const EXPLORE_DOCS: &str = "https://github.com/GeiserX/OwnGenome/blob/main/docs/";

/// `urllib.parse.quote(x, safe="")`.
fn quote(x: &str) -> String {
    let mut out = String::new();
    for b in x.bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'_' | b'.' | b'-' | b'~') {
            out.push(b as char);
        } else {
            out.push_str(&format!("%{b:02X}"));
        }
    }
    out
}

/// Whether a haplogroup value of the summary (`haplogroup`, `y_haplogroup`
/// or `y_tree`) names a haplogroup, and not why there is none: the reports'
/// one-line note and the links go with a called haplogroup only.
pub fn haplogroup_called(hg: &str) -> bool {
    !matches!(
        hg,
        "" | "." | "NA" | "insufficient markers" | YLEAF_QC_REJECTED
    ) && !Y_TREE_UNPLACED.iter().any(|(_, why)| *why == hg)
}

fn explore(kind: &str, hg: &str) -> Value {
    let mut hg = pycompat::num::py_strip(hg);
    if kind == "y" {
        hg = hg.split('*').next().unwrap_or("");
    }
    if !haplogroup_called(hg) {
        return Value::Array(Vec::new());
    }
    let q = quote(hg);
    let link = |name: &str, url: String| Obj::new().set("name", s(name)).set("url", s(&url)).val();
    let (ftdna, yfull, doc) = if kind == "y" {
        (
            format!("https://discover.familytreedna.com/y-dna/{q}"),
            ("YFull YTree", format!("https://www.yfull.com/tree/{q}/")),
            "37-y-haplogroup.md#explore-your-branch-further",
        )
    } else {
        (
            format!("https://discover.familytreedna.com/mtdna/{q}"),
            ("YFull MTree", format!("https://www.yfull.com/mtree/{q}/")),
            "12-mito-haplogroup.md#explore-your-branch-further",
        )
    };
    Value::Array(vec![
        link("FamilyTreeDNA Discover (free, no upload)", ftdna),
        link(yfull.0, yfull.1),
        link(
            "More routes, and the files to share",
            format!("{EXPLORE_DOCS}{doc}"),
        ),
    ])
}

pub fn haplogroup(c: &Ctx<'_>) -> Out {
    let s_ = c.s();
    let Some(p) = c.find1(format!("mito/{s_}_haplogroup.txt")) else {
        return Ok(None);
    };
    let t = table(&p.path, false)?;
    let hg = match t.rows.first() {
        None => String::new(),
        Some(r) => {
            let named = r.get("Haplogroup").flatten().filter(|x| !x.is_empty());
            let second = || {
                r.iter()
                    .nth(1)
                    .and_then(|(_, v)| v)
                    .filter(|x| !x.is_empty())
            };
            named
                .or_else(second)
                .unwrap_or("")
                .trim_matches('"')
                .to_owned()
        }
    };
    // HaploGrep's Quality: how well the variants fit the branch (a
    // Kulczynski score from 0 to 1), absent from older or shorter reports.
    let quality = t
        .rows
        .first()
        .and_then(|r| r.get("Quality").flatten())
        .map(|x| x.trim_matches('"'))
        .filter(|x| !x.is_empty());
    let mut out = Obj::new()
        .set("haplogroup", s(if hg.is_empty() { "." } else { &hg }))
        .set("explore", explore("mt", &hg));
    if let Some(q) = quality {
        out.put("quality", s(q));
    }
    if let Some(hc) = c.find1(format!("mito/{s_}_haplocheck.txt")) {
        let (status, level) = haplocheck(&hc.path)?;
        out.put("contamination_status", s(&status));
        out.put("contamination_level", s(&level));
        // The two lineages haplocheck found, when its report names them: with
        // two lineages in the reads the haplogroup above may be neither.
        // haplocheck writes them only in its raw report (--raw); a run
        // without one falls back to the standard report.
        let lineages = c
            .beside(&hc, &format!("{s_}_haplocheck.raw.txt"))
            .map_or_else(|| hc.path.clone(), |r| r.path);
        for (key, col) in [
            ("major_haplogroup", "Major Haplogroup"),
            ("minor_haplogroup", "Minor Haplogroup"),
        ] {
            if let Some(v) = haplocheck_column(&lineages, col)? {
                out.put(key, s(&v));
            }
        }
    }
    Ok(Some((p, out.val())))
}

/// One column of haplocheck's first row, unquoted, or `None` when the
/// report has no such column or leaves it empty.
fn haplocheck_column(path: &str, col: &str) -> Result<Option<String>, String> {
    let t = table(path, false)?;
    Ok(t.rows.first().and_then(|r| {
        r.iter()
            .find(|(k, _)| k.trim_matches('"') == col)
            .and_then(|(_, v)| v)
            .map(|v| v.trim_matches('"').to_owned())
            .filter(|v| !v.is_empty())
    }))
}

/// Haplocheck's status and level for the mitochondrial sample.
pub(super) fn haplocheck(path: &str) -> Result<(String, String), String> {
    let t = table(path, false)?;
    let first: Option<IndexMap<String, String>> = t.rows.first().map(|r| {
        r.iter()
            .filter(|(k, _)| !k.is_empty())
            .map(|(k, v)| {
                (
                    k.trim_matches('"').to_owned(),
                    v.unwrap_or("").trim_matches('"').to_owned(),
                )
            })
            .collect()
    });
    let Some(first) = first.filter(|m| m.contains_key("Contamination Status")) else {
        return Err(format!("{} has no Contamination Status column", base(path)));
    };
    let dot = |k: &str| {
        first
            .get(k)
            .filter(|v| !v.is_empty())
            .map_or(".", String::as_str)
            .to_owned()
    };
    Ok((dot("Contamination Status"), dot("Contamination Level")))
}

/// Yleaf's NA when it read markers but none of its placements passed its
/// quality checks.
const YLEAF_QC_REJECTED: &str = "no placement passed Yleaf's quality checks";

/// The y_tree section's `haplogroup` when `og y tree-place` placed the
/// sample on no branch, by the Placement column; the last one is for a file
/// without that column.
const Y_TREE_UNPLACED: [(&str, &str); 4] = [
    ("no_snps_called", "no SNP called"),
    ("no_derived_call", "no branch has a derived call"),
    (
        "no_supported_path",
        "no supported placement: derived calls, but ancestral calls rule out every branch",
    ),
    ("", "no supported placement"),
];

pub fn y_haplogroup(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("y_haplogroup/{}_y_haplogroup.txt", c.s())) else {
        return Ok(None);
    };
    let t = table(&p.path, false)?;
    let Some(r) = t.rows.first().filter(|_| t.has("Hg")) else {
        return Err(format!(
            "{} has no Hg column or no sample row",
            base(&p.path)
        ));
    };
    let hg = pycompat::num::py_strip(r.get("Hg").flatten().unwrap_or("")).to_owned();
    // Yleaf writes NA both when too few markers had reads and when markers
    // were read but no placement passed its quality checks (QC-1 to QC-3):
    // only a count of valid markers tells them apart.
    let markers = or_dot(r, "Valid_markers");
    let read_some = pycompat::num::py_strip(&markers)
        .parse::<u64>()
        .is_ok_and(|n| n > 0);
    let v = Obj::new()
        .set(
            "haplogroup",
            s(if !(hg.is_empty() || hg == "NA") {
                &hg
            } else if read_some {
                YLEAF_QC_REJECTED
            } else {
                "insufficient markers"
            }),
        )
        .set("valid_markers", s(&or_dot(r, "Valid_markers")))
        .set("qc_score", s(&or_dot(r, "QC-score")))
        .set("explore", explore("y", &hg))
        .val();
    Ok(Some((p, v)))
}

pub fn y_tree(c: &Ctx<'_>) -> Out {
    let s_ = c.s();
    let Some(p) = c.find1(format!("y_haplogroup/{s_}_y_tree.txt")) else {
        return Ok(None);
    };
    let t = table(&p.path, false)?;
    let need = ["Hg", "Level", "Tree"];
    let Some(r) = t.rows.first().filter(|_| need.iter().all(|k| t.has(k))) else {
        return Err(format!(
            "{} lacks a column of {}",
            base(&p.path),
            need.join(", ")
        ));
    };
    let hg = pycompat::num::py_strip(r.get("Hg").flatten().unwrap_or("")).to_owned();
    // Why there is no placement, from step 37's Placement column. A file
    // without it cannot tell blocked derived calls from none.
    let placement = r.get("Placement").flatten().unwrap_or("");
    let unplaced = Y_TREE_UNPLACED
        .iter()
        .find(|(k, _)| *k == placement)
        .map_or(Y_TREE_UNPLACED[3].1, |(_, why)| *why);
    let mut out = Obj::new().set(
        "haplogroup",
        s(if hg.is_empty() || hg == "NA" {
            unplaced
        } else {
            &hg
        }),
    );
    for (k, col) in [
        ("level", "Level"),
        ("tree", "Tree"),
        ("path_derived", "Path_derived"),
        ("path_ancestral", "Path_ancestral"),
        ("path_no_call", "Path_no_call"),
        ("ancestral_in_terminal", "Ancestral_in_terminal"),
        ("outvoted_ancestral", "Outvoted_ancestral"),
        ("snps_called", "SNPs_called"),
        ("min_depth", "Min_depth"),
    ] {
        out.put(k, s(&or_dot(r, col)));
    }
    for (k, col) in [
        ("informative_callable", "Informative_callable"),
        ("path_breadth", "Path_breadth"),
        ("conflict", "Conflict"),
        ("conflict_support", "Conflict_support"),
        ("terminal_support", "Terminal_support"),
        ("yleaf_relation", "Yleaf_relation"),
    ] {
        if t.has(col) {
            out.put(k, s(&or_dot(r, col)));
        }
    }
    out.put("explore", explore("y", &hg));
    if let Some(lvl) = c.find1(format!("y_haplogroup/{s_}_y_tree_path.tsv")) {
        let pt = table(&lvl.path, false)?;
        if !pt.has("Branch") {
            return Err(format!("{} has no Branch column", base(&lvl.path)));
        }
        let keys = [
            "Level",
            "Branch",
            "SNPs",
            "On_tables",
            "Derived",
            "Ancestral",
            "No_call",
            "Ancestral_SNPs",
        ];
        out.put(
            "path",
            Value::Array(
                pt.rows
                    .iter()
                    .map(|row| {
                        keys.iter()
                            .fold(Obj::new(), |o, k| o.set(k, s(&or(row, k, ""))))
                            .val()
                    })
                    .collect(),
            ),
        );
    }
    Ok(Some((p, out.val())))
}

// --- step 45 --------------------------------------------------------------------

pub fn y_str(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("y_str/{}_y_str.tsv", c.s())) else {
        return Ok(None);
    };
    let t = table(&p.path, false)?;
    let need = ["order", "panel", "marker", "count", "confidence"];
    if !t.first_has(&need) {
        return Err(format!(
            "{} has no rows or lacks a column of {}",
            base(&p.path),
            need.join(", ")
        ));
    }
    let keep: Vec<Vec<String>> = t
        .rows
        .iter()
        .map(|r| need.iter().map(|k| or(r, k, "")).collect())
        .collect();
    let kinds = ["high", "low", "no call", "not callable"];
    let counts: Vec<usize> = kinds
        .iter()
        .map(|c| keep.iter().filter(|r| r[4] == *c).count())
        .collect();
    if counts.iter().sum::<usize>() != keep.len() {
        return Err(format!(
            "{} has a confidence other than high, low, no call or not callable",
            base(&p.path)
        ));
    }
    let mut out = Obj::new().set(
        "markers",
        Value::Array(
            keep.iter()
                .map(|r| {
                    need.iter()
                        .zip(r)
                        .fold(Obj::new(), |o, (k, v)| o.set(k, s(v)))
                        .val()
                })
                .collect(),
        ),
    );
    for (k, n) in kinds.iter().zip(counts) {
        out.put(&k.replace(' ', "_"), count(n));
    }
    // Of the not-callable markers, those HipSTR's marker set has no region
    // for: a gap in the marker set, not a limit of short reads.
    let no_region = t
        .rows
        .iter()
        .filter(|r| {
            or(r, "confidence", "") == "not callable" && or(r, "note", "").contains(YSTR_NO_REGION)
        })
        .count();
    out.put("no_region", count(no_region));
    Ok(Some((p, out.val())))
}

/// The note `og y str-report` gives a marker with no region in the HipSTR
/// marker set.
const YSTR_NO_REGION: &str = "no region for it in the HipSTR marker set";

// --- step 40 --------------------------------------------------------------------

pub fn consumer_export(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("consumer_export/{}_consumer_export.tsv", c.s())) else {
        return Ok(None);
    };
    let mut data: IndexMap<String, Option<String>> = IndexMap::new();
    for r in table(&p.path, false)?.rows {
        if let Some(Some(k)) = r.get("key")
            && !k.is_empty()
        {
            let v = match r.get("value") {
                None => Some(String::new()),
                Some(v) => v.map(str::to_owned),
            };
            data.insert(k.to_owned(), v);
        }
    }
    let text = |k: &str| data.get(k).cloned().flatten().unwrap_or_default();
    for k in ["sites", "called", "no_call"] {
        if !isdigit(&text(k)) {
            return Err(format!("{} has no whole-number '{k}' row", base(&p.path)));
        }
    }
    let mut reasons = Obj::new();
    for (k, v) in &data {
        if let Some(why) = k.strip_prefix("no_call: ") {
            let v = v.clone().unwrap_or_default();
            if !isdigit(&v) {
                return Err(format!(
                    "{} has a '{k}' row without a whole-number count",
                    base(&p.path)
                ));
            }
            reasons.put(why, Value::Int(int_of(&v)?));
        }
    }
    let blocks = text("from_reference_blocks");
    let blocks = if blocks.is_empty() {
        0
    } else {
        int_of(&blocks)?
    };
    let dot = |k: &str| {
        let v = text(k);
        s(if v.is_empty() { "." } else { &v })
    };
    let mut v = Obj::new()
        .set("sites", Value::Int(int_of(&text("sites"))?))
        .set("called", Value::Int(int_of(&text("called"))?))
        .set("no_call", Value::Int(int_of(&text("no_call"))?))
        .set("from_reference_blocks", Value::Int(blocks))
        .set("template_sites", dot("template_sites"))
        .set("file_23andme", dot("file_23andme"))
        .set("file_ancestrydna", dot("file_ancestrydna"))
        .set("no_call_reasons", reasons.val());
    if data.contains_key("male_chrx_het_dropped") {
        let raw = text("male_chrx_het_dropped");
        if !isdigit(&raw) {
            return Err(format!(
                "{} has a 'male_chrx_het_dropped' row without a whole-number count",
                base(&p.path)
            ));
        }
        v.put("male_chrx_het_dropped", Value::Int(int_of(&raw)?));
    }
    let v = v.val();
    Ok(Some((p, v)))
}

// --- step 41 --------------------------------------------------------------------

pub fn bloodtype(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("bloodtype/{}_bloodtype.tsv", c.s())) else {
        return Ok(None);
    };
    let t = table(&p.path, false)?;
    if !t.first_has(&["system", "phenotype", "confidence"]) {
        return Err(format!(
            "{} has no system, phenotype and confidence columns, or no row",
            base(&p.path)
        ));
    }
    let mut by: IndexMap<Option<String>, String> = IndexMap::new();
    let mut systems = Vec::new();
    for r in &t.rows {
        let system = r.get("system").flatten();
        let pheno = or_dot(r, "phenotype");
        by.insert(system.map(str::to_owned), pheno.clone());
        let mut row = Obj::new()
            .set("system", opt_s(system))
            .set("phenotype", s(&pheno))
            .set("genotype", s(&or_dot(r, "genotype")))
            .set("confidence", s(&or_dot(r, "confidence")));
        if let Some(note) = r.get("note").flatten()
            && !matches!(note.trim(), "" | ".")
        {
            row.put("note", s(note));
        }
        systems.push(row.val());
    }
    let get = |k: &str| s(by.get(&Some(k.to_owned())).map_or(".", String::as_str));
    let v = Obj::new()
        .set("systems", Value::Array(systems))
        .set("abo", get("ABO"))
        .set("rhd", get("RhD"))
        .val();
    Ok(Some((p, v)))
}

/// Whether step 41's table has an RhD type.
pub fn rhd_determined(path: &str) -> Result<bool, String> {
    let t = table(path, false)?;
    if !t.first_has(&["system", "phenotype"]) {
        return Err(format!(
            "{} has no system and phenotype columns, or no row",
            base(path)
        ));
    }
    Ok(t.rows
        .iter()
        .filter(|r| r.get("system").flatten() == Some("RhD"))
        .any(|r| {
            !matches!(
                or_dot(r, "phenotype").as_str(),
                "." | "not determined" | "not assessed"
            )
        }))
}

// --- step 43 --------------------------------------------------------------------

fn all_digits(x: &str) -> bool {
    !x.is_empty() && x.bytes().all(|b| b.is_ascii_digit())
}

pub fn archaic(c: &Ctx<'_>) -> Out {
    let Some(p) = c.find1(format!("archaic/{}_archaic.tsv", c.s())) else {
        return Ok(None);
    };
    let mut data: IndexMap<String, String> = IndexMap::new();
    for r in table(&p.path, false)?.rows {
        if let Some(Some(k)) = r.get("key")
            && !k.is_empty()
        {
            data.insert(k.to_owned(), or(&r, "value", ""));
        }
    }
    let mut longest: Vec<(i128, &String)> = data
        .iter()
        .filter_map(|(k, v)| {
            let n = k.strip_prefix("longest_").filter(|n| all_digits(n))?;
            Some((crate::int(n).ok()?, v))
        })
        .collect();
    longest.sort_by_key(|x| x.0);
    let mut out = Obj::new()
        .set(
            "population",
            s(data.get("population").map_or(".", String::as_str)),
        )
        .set("longest", strs(longest.iter().map(|x| x.1.as_str())));
    for k in [
        "neanderthal_segments",
        "neanderthal_bp",
        "denisovan_segments",
        "denisovan_bp",
        "analysed_bp",
    ] {
        let v = data.get(k).map_or("", String::as_str);
        if !all_digits(v) {
            return Err(format!("{} has no whole number for {k}", base(&p.path)));
        }
        out.put(k, Value::Int(int_of(v)?));
    }
    // The sites the scan read: the span alone cannot tell a dense scan from
    // a sparse one. Absent from tables older than the column.
    if let Some(v) = data.get("analysed_sites").filter(|v| all_digits(v)) {
        out.put("analysed_sites", Value::Int(int_of(v)?));
    }
    for k in ["neanderthal_percent", "denisovan_percent"] {
        let v = data.get(k).map_or("", String::as_str);
        let ok = v
            .split_once('.')
            .is_some_and(|(a, b)| all_digits(a) && all_digits(b));
        if !ok {
            return Err(format!("{} has no percentage for {k}", base(&p.path)));
        }
        out.put(k, s(v));
    }
    Ok(Some((p, out.val())))
}

// --- step 46 --------------------------------------------------------------------

/// The status row of step 46's table.
fn kiv2_status<'a>(
    kv: &'a IndexMap<Option<String>, Option<String>>,
    path: &str,
) -> Result<&'a str, String> {
    kv_get(kv, "status")
        .filter(|s| matches!(*s, "estimated" | "too little depth" | "not assessed"))
        .ok_or_else(|| {
            format!(
                "{} has no status row (estimated, too little depth or not assessed)",
                base(path)
            )
        })
}

/// Whether step 46's table holds a KIV-2 count.
pub fn kiv2_estimated(path: &str) -> Result<bool, String> {
    let kv = metric_map(&table(path, false)?, "metric", "value");
    Ok(kiv2_status(&kv, path)? == "estimated")
}

pub fn lpa(c: &Ctx<'_>) -> Out {
    let s_ = c.s();
    let Some(p) = c.find1(format!("lpa/{s_}_lpa_kiv2.tsv")) else {
        return Ok(None);
    };
    let kv = metric_map(&table(&p.path, false)?, "metric", "value");
    kiv2_status(&kv, &p.path)?;
    let mut data = Obj::new();
    for k in [
        "status",
        "kiv2_copies",
        "ci95_low",
        "ci95_high",
        "class",
        "kiv2_depth",
        "flank_depth",
        "mapq0_share",
        "message",
        "advice",
    ] {
        data.put(k, s(&kv_dot(&kv, k)));
    }
    let dir = p.path.rsplit_once('/').map_or("", |x| x.0);
    data.put(
        "null_allele",
        super::cn::read_marker_table(
            &crate::join(dir, &format!("{}_lpa_kiv2_4925.tsv", c.sample)),
            "46",
            "LPA_KIV2_4925",
            c.index,
        ),
    );
    let mut variants = Vec::new();
    if let Some(t) = c.find1(format!("traits/{s_}_traits.tsv")) {
        for r in table(&t.path, false)?.rows {
            let rsid = r.get("rsid").flatten();
            if !matches!(rsid, Some(crate::lpa::G_MARKER | crate::lpa::C_MARKER)) {
                continue;
            }
            let status = or_dot(&r, "status");
            let gt = or_dot(&r, "genotype");
            let risk = (rsid == Some(crate::lpa::G_MARKER))
                .then(|| crate::lpa::allele_copies(&status, &gt, "G"))
                .flatten();
            variants.push(
                Obj::new()
                    .set("rsid", opt_s(rsid))
                    .set("genotype", s(&gt))
                    .set("status", s(&status))
                    .set("risk_alleles", risk.map_or(Value::Null, Value::Int))
                    .val(),
            );
        }
    }
    data.put("variants", Value::Array(variants));
    let mut data = data.val();
    let evidence = crate::lpa::evidence(&data);
    if let Value::Object(fields) = &mut data {
        // Null when rs10455872 was not read: 0 is a called genotype with no G.
        fields.insert(
            "risk_alleles".into(),
            evidence.g_copies.map_or(Value::Null, Value::Int),
        );
        fields.insert(
            "flag".into(),
            s(if evidence.has_signal() { "high" } else { "." }),
        );
        fields.insert("flag_text".into(), s(&evidence.message()));
    }
    Ok(Some((p, data)))
}

#[cfg(test)]
mod tests {
    use super::super::optin::text_at;
    use super::*;

    /// The table is still in its place after the check refused the family.
    #[test]
    fn a_couple_of_a_refused_family_has_no_chance_until_a_check_accepts_it() {
        let d = crate::testutil::Dir::new("couple-refused");
        d.put(
            "A/couple/A_couple_carrier.tsv",
            "gene\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\n\
             G\tC\tshared\t1 in 4\tA\tx\tB\ty\tz\n",
        );
        let family = |name: &str, people: [&str; 2], verdict: &str| {
            let [a, b] = people;
            let m = d.put(
                &format!("{name}/members.tsv"),
                format!("sample\tsequenced\trun\n{a}\tyes\t{name}\n{b}\tyes\t{name}\n"),
            );
            let mark = og_pedigree::run_mark::of_members(m).unwrap();
            d.put(
                &format!("{name}/relationships.tsv"),
                format!("sample_a\tsample_b\tverdict\trun\n{a}\t{b}\t{verdict}\t{mark}\n"),
            );
        };
        let root = d.path("A");
        let chance = || {
            let index = crate::collect::scan::FolderIndex::walk_within(std::path::Path::new(&root))
                .unwrap();
            let c = Ctx {
                sample: "A",
                dir: &root,
                assets: "",
                tables: "",
                index: &index,
                secondary_findings: true,
            };
            couple(&c).map(|x| pycompat::json::dumps(&x.unwrap().1, &Default::default()).unwrap())
        };
        let shown = chance().unwrap();
        assert!(shown.contains("1 in 4"), "no family folder: {shown}");
        let refused = Err(crate::collect::REFUSED_FAMILY.to_owned());
        family("fam1", ["A", "B"], "mismatch");
        assert_eq!(chance(), refused);
        family("fam2", ["A", "B"], "ok");
        assert_eq!(chance(), refused, "one of two families is refused");
        family("fam1", ["A", "B"], "ok");
        assert_eq!(chance().unwrap(), shown, "a new check accepts it");
        family("fam1", ["A", "C"], "mismatch");
        assert_eq!(chance().unwrap(), shown, "a family without the partner");
    }

    /// A screen with no finding is a header only: the pedigree of the refused
    /// family names the partner, on either one's row.
    #[test]
    fn a_couple_table_with_no_finding_is_refused_with_its_family() {
        let d = crate::testutil::Dir::new("couple-refused-empty");
        d.put(
            "A/couple/A_couple_carrier.tsv",
            "gene\tcondition\tresult\toffspring_risk\tpartner_a\tfindings_a\tpartner_b\tfindings_b\texplanation\n",
        );
        let root = d.path("A");
        let result = |partner_of_a: &str, partner_of_b: &str, verdict: &str| {
            let m = d.put(
                "fam/members.tsv",
                format!(
                    "sample\tpartner\tsequenced\nA\t{partner_of_a}\tyes\nB\t{partner_of_b}\tyes\n"
                ),
            );
            let mark = og_pedigree::run_mark::of_members(m).unwrap();
            d.put(
                "fam/relationships.tsv",
                format!("sample_a\tsample_b\tverdict\trun\nA\tB\t{verdict}\t{mark}\n"),
            );
            let index = crate::collect::scan::FolderIndex::walk_within(std::path::Path::new(&root))
                .unwrap();
            let c = Ctx {
                sample: "A",
                dir: &root,
                assets: "",
                tables: "",
                index: &index,
                secondary_findings: true,
            };
            couple(&c).map(|x| x.is_some())
        };
        let refused = Err(crate::collect::REFUSED_FAMILY.to_owned());
        assert_eq!(result("B", ".", "mismatch"), refused);
        assert_eq!(result(".", "A", "mismatch"), refused, "named by the other");
        assert_eq!(result("B", "A", "ok"), Ok(true), "the check accepts them");
        assert_eq!(result(".", ".", "mismatch"), Ok(true), "no partner there");
    }

    #[test]
    fn bloodtype_keeps_limits_and_phase_notes() {
        let d = crate::testutil::Dir::new("bloodtype-notes");
        d.put(
            "S/bloodtype/S_bloodtype.tsv",
            concat!(
                "system\tphenotype\tgenotype\tconfidence\tnote\n",
                "ABO\t.\t.\tlow\tABO limit\n",
                "RhD\t.\t.\tlow\tRhD limit\n",
                "Duffy\t.\t.\tlow\tDuffy phase\n",
                "Kell\t.\t.\tlow\t.\n",
                "MNS\t.\t.\tlow\t\n",
            ),
        );
        std::fs::create_dir_all(d.0.join("assets")).unwrap();
        let input = crate::collect::Input {
            sample: "S".into(),
            sample_dir: d.0.join("S").to_string_lossy().into_owned(),
            declared_sex: None,
            assets: d.0.join("assets").to_string_lossy().into_owned(),
            group: crate::collect::Group::C,
            tables: String::new(),
        };
        let summary = crate::collect::collect(&input).unwrap().to_json();
        let at = |v: &Value, k: &str| text_at(v, k).unwrap().clone();
        let data = at(&at(&at(&summary, "sections"), "bloodtype"), "data");
        let Value::Array(systems) = at(&data, "systems") else {
            panic!("missing blood groups");
        };
        let notes: Vec<_> = systems.iter().map(|row| text_at(row, "note")).collect();
        let expected = ["ABO limit", "RhD limit", "Duffy phase"].map(s);
        assert_eq!(
            notes,
            [
                Some(&expected[0]),
                Some(&expected[1]),
                Some(&expected[2]),
                None,
                None
            ]
        );
    }

    #[test]
    fn y_tree_collects_breadth_and_conflict_columns_when_present() {
        let d = crate::testutil::Dir::new("ytree-cols");
        d.put(
            "y_haplogroup/S_y_tree.txt",
            "Sample_name\tHg\tLevel\tPath_derived\tPath_ancestral\tPath_no_call\tAncestral_in_terminal\tSNPs_called\tMin_depth\tTree\tPositions\tOutvoted_ancestral\tInformative_callable\tPath_breadth\tConflict\tConflict_support\tTerminal_support\n\
S\tN150-115\t9\t18\t0\t5\t.\t6108\t10\tsynthetic\ttables\t.\t6376\t0.783\tN668-51\t1\t10\n",
        );
        let index = crate::collect::scan::FolderIndex::walk(&d.0);
        let dir = d.0.display().to_string();
        let c = Ctx {
            sample: "S",
            dir: &dir,
            assets: "",
            tables: "",
            index: &index,
            secondary_findings: true,
        };
        let (_, v) = y_tree(&c).unwrap().unwrap();
        let Value::Object(m) = v else { panic!() };
        assert_eq!(
            m.get("informative_callable"),
            Some(&Value::Str("6376".into()))
        );
        assert_eq!(m.get("path_breadth"), Some(&Value::Str("0.783".into())));
        assert_eq!(m.get("conflict"), Some(&Value::Str("N668-51".into())));
        assert_eq!(m.get("conflict_support"), Some(&Value::Str("1".into())));
        assert_eq!(m.get("terminal_support"), Some(&Value::Str("10".into())));
        assert!(!m.contains_key("yleaf_relation"));
        // Red first: where Yleaf's branch sits on the current tree was dropped.
        d.put(
            "y_haplogroup/S_y_tree.txt",
            "Sample_name\tHg\tLevel\tPath_derived\tPath_ancestral\tPath_no_call\tAncestral_in_terminal\tSNPs_called\tMin_depth\tTree\tPositions\tOutvoted_ancestral\tInformative_callable\tPath_breadth\tConflict\tConflict_support\tTerminal_support\tYleaf_relation\n\
S\tN150-115\t9\t18\t0\t5\t.\t6108\t10\tsynthetic\ttables\t.\t6376\t0.783\t.\t.\t.\tother lineage\n",
        );
        let (_, v) = y_tree(&c).unwrap().unwrap();
        let Value::Object(m) = v else { panic!() };
        assert_eq!(
            m.get("yleaf_relation"),
            Some(&Value::Str("other lineage".into()))
        );
        // Legacy file without the 5 columns omits those keys for compatibility.
        d.put(
            "y_haplogroup/S_y_tree.txt",
            "Sample_name\tHg\tLevel\tPath_derived\tPath_ancestral\tPath_no_call\tAncestral_in_terminal\tSNPs_called\tMin_depth\tTree\tPositions\tOutvoted_ancestral\n\
S\tN150-115\t9\t18\t0\t5\t.\t6108\t10\tsynthetic\ttables\t.\n",
        );
        let (_, v2) = y_tree(&c).unwrap().unwrap();
        let Value::Object(m2) = v2 else { panic!() };
        assert!(!m2.contains_key("path_breadth"));
        assert!(!m2.contains_key("conflict"));
    }

    #[test]
    fn quote_keeps_unreserved_only() {
        assert_eq!(quote("R-M269"), "R-M269");
        assert_eq!(quote("H5a7 x/y"), "H5a7%20x%2Fy");
        assert_eq!(quote("é"), "%C3%A9");
    }
}
