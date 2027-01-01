//! Strict projection of VEP CSQ for single-nucleotide substitutions.
//! Only the matching allele on a MANE Select transcript is eligible.

#[derive(Debug)]
pub(super) struct Change {
    pub transcript: String,
    pub protein: String,
    pub hgvs: String,
    pub coding: String,
    pub codons: String,
    at: usize,
    from: u8,
}

impl Change {
    pub fn agrees(&self, transcript: &str, protein: &str, sequence: &str) -> bool {
        self.transcript == transcript
            && self.protein == protein
            && sequence.as_bytes().get(self.at) == Some(&self.from)
    }
}

// Standard nuclear code, NCBI translation table 1. The caller rejects MT.
fn translate(codon: &[u8]) -> Option<(u8, &'static str)> {
    if codon.len() != 3 {
        return None;
    }
    let mut k = 0;
    for &b in codon {
        k = k * 4 + b"TCAG".iter().position(|&v| v == b)?;
    }
    let aa = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[k];
    let i = b"ACDEFGHIKLMNPQRSTVWY".iter().position(|&v| v == aa)?;
    Some((
        aa,
        [
            "Ala", "Cys", "Asp", "Glu", "Phe", "Gly", "His", "Ile", "Lys", "Leu", "Met", "Asn",
            "Pro", "Gln", "Arg", "Ser", "Thr", "Val", "Trp", "Tyr",
        ][i],
    ))
}

fn complement(b: u8) -> Option<u8> {
    Some(b"TGCA"[b"ACGT".iter().position(|&v| v == b)?])
}

fn versioned(value: &str, prefix: &str, field: &str) -> bool {
    let Some((id, v)) = value.split_once('.') else {
        return false;
    };
    let Some(n) = id.strip_prefix(prefix) else {
        return false;
    };
    (field == id || field == value)
        && n.len() == 11
        && (1..=5).contains(&v.len())
        && !v.starts_with('0')
        && n.bytes().chain(v.bytes()).all(|b| b.is_ascii_digit())
}

pub(super) struct Fields(Vec<String>);
impl Fields {
    pub fn new(header: &str) -> Option<Self> {
        let fields: Vec<_> = header.split('|').map(String::from).collect();
        let unique: std::collections::HashSet<_> = fields.iter().collect();
        (unique.len() == fields.len() && fields.len() <= 512).then_some(Self(fields))
    }
    fn get<'a>(&self, row: &'a str, name: &str) -> Option<&'a str> {
        row.split('|').nth(self.0.iter().position(|k| k == name)?)
    }
    pub fn unique(&self, csq: &str, gene: &str, reference: u8, alt: u8) -> Option<Change> {
        let reference = reference.to_ascii_uppercase();
        let alt = alt.to_ascii_uppercase();
        let mut hits = csq.split(',').filter(|r| {
            self.get(r, "SYMBOL") == Some(gene)
                && self
                    .get(r, "Allele")
                    .is_some_and(|a| a.as_bytes().eq_ignore_ascii_case(&[alt]))
                && self.get(r, "MANE_SELECT").is_some_and(|s| !s.is_empty())
        });
        let first = hits.next()?;
        if hits.next().is_some() {
            return None;
        }
        self.change(first, gene, reference, alt)
    }
    fn change(&self, row: &str, gene: &str, reference: u8, alt: u8) -> Option<Change> {
        let reference = reference.to_ascii_uppercase();
        let alt = alt.to_ascii_uppercase();
        let get = |name| self.get(row, name);
        if !get("Allele")?.as_bytes().eq_ignore_ascii_case(&[alt])
            || get("SYMBOL")? != gene
            || !get("MANE_SELECT")?.starts_with("NM_")
            || get("Consequence")? != "missense_variant"
        {
            return None;
        }
        let coding = get("HGVSc")?;
        let (tx, cdna) = coding.split_once(":c.")?;
        let hgvs = get("HGVSp")?;
        let (peptide, change) = hgvs.split_once(":p.")?;
        if !versioned(tx, "ENST", get("Feature")?) || !versioned(peptide, "ENSP", get("ENSP")?) {
            return None;
        }
        let pos = get("Protein_position")?.parse::<usize>().ok()?;
        if !(1..=2700).contains(&pos) {
            return None;
        }
        let (a, b) = match get("STRAND")? {
            "1" => (reference, alt),
            "-1" => (complement(reference)?, complement(alt)?),
            _ => return None,
        };
        let codons = get("Codons")?.to_ascii_uppercase();
        let (before, after) = codons.split_once('/')?;
        let (from, left) = translate(before.as_bytes())?;
        let (to, right) = translate(after.as_bytes())?;
        let mut diff = before
            .bytes()
            .zip(after.bytes())
            .enumerate()
            .filter(|(_, (x, y))| x != y);
        let (offset, bases) = diff.next()?;
        let base = (pos - 1) * 3 + offset + 1;
        if diff.next().is_some()
            || bases != (a, b)
            || from == to
            || cdna != format!("{base}{}>{}", a as char, b as char)
            || change != format!("{left}{pos}{right}")
            || get("Amino_acids")?.as_bytes() != [from, b'/', to]
        {
            return None;
        }
        Some(Change {
            transcript: tx.into(),
            protein: peptide.into(),
            hgvs: hgvs.into(),
            coding: coding.into(),
            codons,
            at: pos - 1,
            from,
        })
    }
}
#[cfg(test)]
mod tests {
    use super::*;

    const HEADER: &str = "Allele|Consequence|SYMBOL|Feature|MANE_SELECT|HGVSc|HGVSp|ENSP|Protein_position|Amino_acids|Codons|STRAND";
    const ROW: &str = "A|missense_variant|EXAMPLE|ENST00000000001|NM_000001.2|ENST00000000001.3:c.5G>A|ENSP00000000001.4:p.Cys2Tyr|ENSP00000000001|2|C/Y|tGt/tAt|1";
    fn accepted(row: &str) -> bool {
        let fields = Fields::new(HEADER).unwrap();
        fields.change(row, "EXAMPLE", b'G', b'A').is_some()
    }

    #[test]
    fn only_concordant_mane_missense_codons() {
        assert!(accepted(ROW));
        assert!(!accepted(&ROW.replace(
            "missense_variant",
            "missense_variant&splice_region_variant"
        )));
        for (old, new) in [
            ("missense_variant", "synonymous_variant"),
            ("missense_variant", "intron_variant"),
            ("NM_000001.2", ""),
            ("ENST00000000001.3", "ENST00000000002.3"),
            ("ENSP00000000001.4", "ENSP00000000002.4"),
            ("ENSP00000000001.4", "ENSP00000000001"),
            ("tGt/tAt", "cGt/cAt"),
            ("tGt/tAt", "tGt/tAc"),
            ("c.5G>A", "c.4G>A"),
            ("Cys2Tyr", "Cys3Tyr"),
            ("C/Y", "C/H"),
            ("|1", "|-1"),
        ] {
            assert!(!accepted(&ROW.replace(old, new)), "{new}");
        }
        let reverse = ROW.replace("A|missense", "T|missense").replace("|1", "|-1");
        assert!(
            Fields::new(HEADER)
                .unwrap()
                .change(&reverse, "EXAMPLE", b'C', b'T')
                .is_some()
        );
    }

    #[test]
    fn a_second_mane_call_or_conflicting_version_does_not_choose_a_winner() {
        let annotation = Fields::new(HEADER)
            .unwrap()
            .change(ROW, "EXAMPLE", b'G', b'A')
            .unwrap();
        assert!(annotation.agrees("ENST00000000001.3", "ENSP00000000001.4", "AC"));
        assert!(!annotation.agrees("ENST00000000001.4", "ENSP00000000001.4", "AC"));
        assert!(!annotation.agrees("ENST00000000001.3", "ENSP00000000001.5", "AC"));
        assert!(!annotation.agrees("ENST00000000001.3", "ENSP00000000001.4", "AG"));
        let csq = format!("{ROW},{ROW}");
        assert!(
            Fields::new(HEADER)
                .unwrap()
                .unique(&csq, "EXAMPLE", b'G', b'A')
                .is_none()
        );
    }

    #[test]
    fn unique_matches_lowercase_alleles_and_reverse_complement() {
        let fields = Fields::new(HEADER).unwrap();
        assert!(fields.unique(ROW, "EXAMPLE", b'g', b'a').is_some());
        let lower_allele = ROW.replacen("A|", "a|", 1);
        assert!(
            fields
                .unique(&lower_allele, "EXAMPLE", b'g', b'a')
                .is_some()
        );
        let reverse = ROW.replace("A|missense", "t|missense").replace("|1", "|-1");
        assert!(fields.unique(&reverse, "EXAMPLE", b'c', b't').is_some());
    }
}
