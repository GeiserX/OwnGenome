//! The one rule that reads SMN1's copy number at exon 7 from step 35's SMN
//! table (Parascopy's `res.samples.bed`, as `chrom start end locus
//! agCN_filter agCN agCN_qual psCN_filter psCN psCN_qual
//! homologous_regions`).
//!
//! Each row covers its own region and its homologous regions. Every row
//! with a region that holds exon 7 gives a psCN for that region, and every
//! row with a region that holds a copy of the SMN1 g.27134T>G site gives an
//! agCN. A copy number counts only with filter PASS, quality 20 or more and
//! a whole number. Rows that give one position different readings resolve
//! nothing ([`agreed`]): the answer never depends on the order of the rows.
//! The summary's SMN section and its Paraphase comparison read the table by
//! the same rule, so the marker table and they give one answer.

use crate::Error;

/// SMN1 exon 7 (c.840, chr5:70,951,946).
pub const SMN1_EXON7: (&str, i64) = ("chr5", 70_951_946);

/// What the SMN table says at SMN1 exon 7 and at the marker site.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SmnRead {
    /// SMN1 psCN at exon 7, when resolved.
    pub pscn: Option<i64>,
    /// How the psCN reads, for the table.
    pub text: String,
    /// The aggregate SMN1 + SMN2 copies at the marker site, when resolved.
    pub agcn: Option<i64>,
}

/// How a position reads when the rows over it do not agree.
pub const DISAGREE: &str = "not resolved: the rows of the SMN table over this position disagree";

/// The one reading of a position from every row that covers it: (copy
/// number, quality, text) per row, in any order. `None` without a row. One
/// row, or rows with one text, read as that row. Rows that all resolve to
/// the same number give it, with the text of the lowest quality. Any other
/// set (two numbers, or a resolved row beside one that is not) resolves
/// nothing, and the text lists what the rows say.
pub fn agreed<N: Copy + PartialEq>(
    rows: &[(Option<N>, f64, String)],
) -> Option<(Option<N>, String)> {
    let (first, rest) = rows.split_first()?;
    if rest.iter().all(|r| r.2 == first.2) {
        return Some((first.0, first.2.clone()));
    }
    if first.0.is_some() && rest.iter().all(|r| r.0 == first.0) {
        let low = rows
            .iter()
            .min_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.2.cmp(&b.2)))
            .expect("at least one row");
        return Some((low.0, low.2.clone()));
    }
    let mut said: Vec<&str> = rows
        .iter()
        .map(|r| r.2.strip_suffix(", not resolved").unwrap_or(&r.2))
        .collect();
    said.sort_unstable();
    said.dedup();
    Some((None, format!("{DISAGREE} ({})", said.join("; "))))
}

/// One value of a `psCN`/`agCN` column (comma separated, one per region),
/// with its quality (not a number when the cell is none).
fn value(row: &[(&str, &str)], kind: &str, idx: usize) -> (Option<i64>, f64, String) {
    let get = |k: &str| {
        row.iter()
            .rev()
            .find(|(h, _)| *h == k)
            .map(|(_, v)| *v)
            .unwrap_or("")
    };
    let vals: Vec<&str> = get(kind).split(',').collect();
    let quals: Vec<&str> = get(&format!("{kind}_qual")).split(',').collect();
    let filt = match get(&format!("{kind}_filter")) {
        "" => ".",
        f => f,
    };
    let v = vals.get(idx).copied().unwrap_or("?");
    let q = quals.get(idx).copied().unwrap_or("*");
    let quality = pycompat::num::parse_float(q).unwrap_or(f64::NAN);
    let ok =
        filt == "PASS" && quality >= 20.0 && !v.is_empty() && v.bytes().all(|c| c.is_ascii_digit());
    let n = if ok { v.parse().ok() } else { None };
    let text = format!(
        "{v} (quality {q}, filter {filt}){}",
        if n.is_some() { "" } else { ", not resolved" }
    );
    (n, quality, text)
}

/// The resolved psCN in a psCN text that [`value`] wrote (`2 (quality 40,
/// filter PASS)`), or `None` for one that is not resolved or not a count.
pub fn pscn_of_text(text: &str) -> Option<i64> {
    let (v, rest) = text.split_once(' ')?;
    if !rest.starts_with("(quality ") || rest.ends_with(", not resolved") {
        return None;
    }
    if v.is_empty() || !v.bytes().all(|c| c.is_ascii_digit()) {
        return None;
    }
    v.parse().ok()
}

/// The row's region and its homologous regions, 1-based closed.
fn regions(row: &[(&str, &str)]) -> Option<Vec<(String, i64, i64)>> {
    let get = |k: &str| row.iter().rev().find(|(h, _)| *h == k).map(|(_, v)| *v);
    let start = pycompat::num::parse_int(get("start")?).ok()?;
    let end = pycompat::num::parse_int(get("end")?).ok()?;
    let mut out = vec![(
        get("chrom")?.to_owned(),
        i64::try_from(start).ok()? + 1,
        i64::try_from(end).ok()?,
    )];
    for h in get("homologous_regions").unwrap_or("").split(',') {
        if let Some(r) = homologous(crate::strip(h)) {
            out.push(r);
        }
    }
    Some(out)
}

/// `^([^:]+):(\d+)-(\d+)` at the start of `h`.
fn homologous(h: &str) -> Option<(String, i64, i64)> {
    let (chrom, rest) = h.split_once(':')?;
    if chrom.is_empty() {
        return None;
    }
    let digits = |s: &str| s.bytes().take_while(u8::is_ascii_digit).count();
    let n = digits(rest);
    let (s, rest) = rest.split_at(n);
    let rest = rest.strip_prefix('-')?;
    let e = &rest[..digits(rest)];
    if s.is_empty() || e.is_empty() {
        return None;
    }
    Some((chrom.to_owned(), s.parse().ok()?, e.parse().ok()?))
}

/// Reads step 35's SMN table at `path` (`None`, or a path that does not
/// exist: no table). `marker_copies` are the marker's sites on `chrom`.
pub fn read(path: Option<&str>, chrom: &str, marker_copies: &[i64]) -> Result<SmnRead, Error> {
    let mut out = SmnRead {
        pscn: None,
        text: "not read (no SMN table from step 35)".to_owned(),
        agcn: None,
    };
    let Some(path) = path.filter(|p| !p.is_empty() && std::path::Path::new(p).exists()) else {
        return Ok(out);
    };
    out.text = "not read (no row of the SMN table covers SMN1 exon 7)".to_owned();
    let (mut ps, mut ag) = (Vec::new(), Vec::new());
    let mut header: Option<Vec<String>> = None;
    crate::each_line(path, |line| {
        let Some(h) = &header else {
            header = Some(line.split('\t').map(str::to_owned).collect());
            return Ok(());
        };
        let row: Vec<(&str, &str)> = h.iter().map(String::as_str).zip(line.split('\t')).collect();
        let Some(regs) = regions(&row) else {
            return Ok(());
        };
        if let Some(i) = regs
            .iter()
            .position(|(c, s, e)| c == SMN1_EXON7.0 && *s <= SMN1_EXON7.1 && SMN1_EXON7.1 <= *e)
        {
            ps.push(value(&row, "psCN", i));
        }
        if regs
            .iter()
            .any(|(c, s, e)| c == chrom && marker_copies.iter().any(|p| s <= p && p <= e))
        {
            ag.push(value(&row, "agCN", 0));
        }
        Ok(())
    })?;
    if let Some((n, text)) = agreed(&ps) {
        (out.pscn, out.text) = (n, text);
    }
    out.agcn = agreed(&ag).and_then(|(n, _)| n);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    const HEAD: &str = "chrom\tstart\tend\tlocus\tagCN_filter\tagCN\tagCN_qual\tpsCN_filter\tpsCN\tpsCN_qual\thomologous_regions\n";

    /// A table file in a folder of its own, removed with the folder when the
    /// test ends. The tests run in parallel threads of one process, so the
    /// folder name carries a counter: a folder shared by two tests was
    /// removed by one test's drop while the other was still writing to it.
    struct Table(String);

    impl Drop for Table {
        fn drop(&mut self) {
            let p = std::path::Path::new(&self.0);
            let _ = std::fs::remove_file(p);
            if let Some(dir) = p.parent() {
                let _ = std::fs::remove_dir(dir);
            }
        }
    }

    fn table(rows: &[&str]) -> Table {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let n = NEXT.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!("og-cn-smn-{}-{n}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("table.tsv");
        std::fs::write(&p, format!("{HEAD}{}", rows.join(""))).unwrap();
        Table(p.to_string_lossy().into_owned())
    }

    const SITES: [i64; 2] = [70_952_074, 70_076_654];

    #[test]
    fn two_tables_of_the_same_size_never_share_a_folder() {
        let row =
            "chr5\t70925000\t70955000\tSMN1\tPASS\t4\t30\tPASS\t2\t40\tchr5:70049000-70080000\n";
        let a = table(&[row]);
        let b = table(&[row]);
        let parent = |t: &Table| std::path::Path::new(&t.0).parent().unwrap().to_path_buf();
        assert_ne!(parent(&a), parent(&b));
        // Dropping one table leaves the other readable.
        drop(a);
        let r = read(Some(&b.0), "chr5", &SITES).unwrap();
        assert_eq!(r.pscn, Some(2));
    }

    #[test]
    fn a_row_that_is_not_resolved_beside_one_that_is_gives_no_count() {
        // Two rows over exon 7: one is unresolved, the other says 2. Neither
        // row stands for the other, whichever comes first.
        let low = "chr5\t70951000\t70953000\tSMN1\tPASS\t4\t30\tLowQual\t1,3\t12,40\tchr5:70075000-70078000\n";
        let pass = "chr5\t70951900\t70952000\tSMN1\tPASS\t4\t30\tPASS\t2,2\t40,40\tchr5:70076000-70076100\n";
        for rows in [[low, pass], [pass, low]] {
            let p = table(&rows);
            let r = read(Some(&p.0), "chr5", &SITES).unwrap();
            assert_eq!(r.pscn, None);
            assert_eq!(
                r.text,
                "not resolved: the rows of the SMN table over this position disagree (1 (quality 12, filter LowQual); 2 (quality 40, filter PASS))"
            );
            // Only the first of the two rows holds the marker site.
            assert_eq!(r.agcn, Some(4));
        }
    }

    #[test]
    fn rows_that_disagree_over_exon_7_are_not_resolved_in_either_order() {
        let one = "chr5\t70951000\t70953000\tSMN1\tPASS\t4\t30\tPASS\t1,3\t40,40\tchr5:70075000-70078000\n";
        let two = "chr5\t70951900\t70953000\tSMN1\tPASS\t3\t30\tPASS\t2,2\t40,40\tchr5:70076000-70078000\n";
        for rows in [[one, two], [two, one]] {
            let p = table(&rows);
            let r = read(Some(&p.0), "chr5", &SITES).unwrap();
            assert_eq!(r.pscn, None, "{r:?}");
            assert_eq!(
                r.text,
                "not resolved: the rows of the SMN table over this position disagree (1 (quality 40, filter PASS); 2 (quality 40, filter PASS))"
            );
            // The two rows give 4 and 3 copies in all at the marker site.
            assert_eq!(r.agcn, None, "{r:?}");
        }
    }

    #[test]
    fn rows_that_agree_over_exon_7_give_their_count_in_either_order() {
        let a = "chr5\t70951000\t70953000\tSMN1\tPASS\t4\t30\tPASS\t2,2\t40,40\tchr5:70075000-70078000\n";
        let b = "chr5\t70951900\t70953000\tSMN1\tPASS\t4\t25\tPASS\t2,2\t25,40\tchr5:70076000-70078000\n";
        for rows in [[a, b], [b, a], [a, a]] {
            let p = table(&rows);
            let r = read(Some(&p.0), "chr5", &SITES).unwrap();
            assert_eq!((r.pscn, r.agcn), (Some(2), Some(4)), "{r:?}");
            // The lower quality is the one shown.
            let q = if rows == [a, a] { 40 } else { 25 };
            assert_eq!(r.text, format!("2 (quality {q}, filter PASS)"));
        }
    }

    #[test]
    fn a_resolved_row_and_the_placeholders() {
        let p = table(&[
            "chr5\t70925000\t70955000\tSMN1\tPASS\t4\t30\tPASS\t2\t40\tchr5:70049000-70080000\n",
        ]);
        let r = read(Some(&p.0), "chr5", &SITES).unwrap();
        assert_eq!(
            (r.pscn, r.text.as_str()),
            (Some(2), "2 (quality 40, filter PASS)")
        );
        // The homologous copy holds exon 7 too, but psCN has one value.
        let p = table(&[
            "chr5\t70049000\t70050000\tSMN2\tPASS\t4\t30\tPASS\t2\t40\tchr5:70951000-70952000\n",
        ]);
        let r = read(Some(&p.0), "chr5", &SITES).unwrap();
        assert_eq!(r.text, "? (quality *, filter PASS), not resolved");
    }

    #[test]
    fn no_table_and_no_row() {
        assert_eq!(
            read(None, "chr5", &SITES).unwrap().text,
            "not read (no SMN table from step 35)"
        );
        let p = table(&["chr1\t1\t2\tX\tPASS\t2\t30\tPASS\t2\t40\t.\n"]);
        assert_eq!(
            read(Some(&p.0), "chr5", &SITES).unwrap().text,
            "not read (no row of the SMN table covers SMN1 exon 7)"
        );
    }
}
