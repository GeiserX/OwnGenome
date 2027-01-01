//! Strict subset of the AlphaFold DB v6 mmCIF writer. Optional annotation.
//! A different layout, numbering, chain or structure leaves a plain trace.
use super::{Trace, amino};
use std::io::Read;
use std::path::Path;

fn table<'a>(text: &'a str, category: &str) -> Option<(Vec<&'a str>, Vec<&'a str>)> {
    let mut loops = text.split("\nloop_\n").filter(|v| v.starts_with(category));
    let block = loops.next()?.split_once("\n#")?.0;
    if loops.next().is_some() {
        return None;
    }
    let mut lines = block.lines().peekable();
    let mut header = Vec::new();
    while let Some(name) = lines.peek()?.strip_prefix(category) {
        if header.contains(&name) {
            return None;
        }
        header.push(name);
        lines.next();
    }
    Some((header, lines.collect()))
}

fn parse(text: &str, accession: &str, trace: &Trace) -> Option<String> {
    if text.lines().next()? != format!("data_AF-{accession}-F1") {
        return None;
    }
    let (headers, atoms) = table(text, "_atom_site.")?;
    let col = |name: &str| headers.iter().position(|s| *s == name);
    let atom = col("label_atom_id")?;
    let seq = col("label_seq_id")?;
    let chain = col("label_asym_id")?;
    let residue = col("label_comp_id")?;
    let id = col("pdbx_sifts_xref_db_acc")?;
    let xyz = [col("Cartn_x")?, col("Cartn_y")?, col("Cartn_z")?];
    let mut index = 0;
    for line in atoms {
        let fields: Vec<_> = line.split_ascii_whitespace().collect();
        if fields.len() != headers.len() {
            return None;
        }
        if fields[atom] != "CA" {
            continue;
        }
        if fields[chain] != "A"
            || fields[id] != accession
            || fields[seq].parse::<usize>().ok()? != index + 1
            || *trace.sequence.as_bytes().get(index)? != amino(fields[residue])? as u8
        {
            return None;
        }
        for (i, c) in xyz.into_iter().enumerate() {
            if fields[c].parse::<f64>().ok()? != trace.coords.get(index)?[i] {
                return None;
            }
        }
        index += 1;
    }
    if index != trace.sequence.len() {
        return None;
    }
    let (headers, rows) = table(text, "_struct_conf.")?;
    let mut codes = vec![b'C'; index];
    let mut used = vec![false; index];
    for line in rows {
        let fields: Vec<_> = line.split_ascii_whitespace().collect();
        if fields.len() != headers.len() {
            return None;
        }
        let get = |name: &str| {
            fields
                .get(headers.iter().position(|x| *x == name)?)
                .copied()
        };
        let endpoint = |side: &str| -> Option<usize> {
            if get(&format!("{side}_label_asym_id"))? != "A" {
                return None;
            }
            let n = get(&format!("{side}_label_seq_id"))?
                .parse::<usize>()
                .ok()?
                .checked_sub(1)?;
            let aa = amino(get(&format!("{side}_label_comp_id"))?)? as u8;
            (*trace.sequence.as_bytes().get(n)? == aa).then_some(n)
        };
        let a = endpoint("beg")?;
        let b = endpoint("end")?;
        if a > b {
            return None;
        }
        let code = match get("conf_type_id")? {
            "HELX_RH_AL_P" | "HELX_RH_PI_P" | "HELX_RH_3T_P" => b'H',
            "STRN" => b'E',
            _ => b'C',
        };
        for k in a..=b {
            if used[k] {
                return None;
            }
            used[k] = true;
            codes[k] = code;
        }
    }
    String::from_utf8(codes).ok()
}

pub(super) fn read(pdb: &Path, accession: &str, trace: &Trace) -> Option<String> {
    let base = format!("AF-{accession}-F1-model_v6.cif");
    let dir = pdb.parent()?;
    let path = [dir.join(format!("{base}.gz")), dir.join(base)]
        .into_iter()
        .find(|p| p.symlink_metadata().is_ok_and(|m| m.is_file()))?;
    let mut text = String::new();
    const CAP: u64 = 16 * 1024 * 1024;
    let size = og_io::open(&path)
        .ok()?
        .take(CAP)
        .read_to_string(&mut text)
        .ok()?;
    if size as u64 == CAP {
        return None;
    }
    parse(&text, accession, trace)
}
