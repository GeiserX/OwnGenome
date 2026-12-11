//! The status of a pair of inputs: the one place a comparison becomes
//! same, different, not checked or unsure. [`pair_status`] is its only
//! producer: `bind` (an input against its own anchor or another sample's),
//! the cohort (two rows, with a shared label or none) and `og identity
//! compare` all read a pair's status from it, and the status files are
//! written from what they read. It applies the thin rule
//! ([`genotype::thin`]) before any verdict, so a pair with a variants-only
//! VCF on too few called sites is not checked on every path, whatever its
//! labels and whatever the override says. A pair kept as not checked
//! carries its [`Caveat`], and every consumer prints the caveat's message:
//! why the pair was not checked and how to get a full check.
//!
//! The test `every_pair_status_comes_from_pair_status` holds the rule: no
//! other file of the crate reads a pairs table into a verdict, applies the
//! thin rule or matches a verdict, and each consumer calls
//! [`pair_status`].

use crate::genotype::{self, Kind, Pairing, Verdict};
use crate::{IdentityError, MIN_IDENTITY_SITES, Unsure, thousands};

/// What a pair's status rests on.
#[derive(Debug, Clone, Copy)]
pub struct Evidence<'a> {
    /// The pair is an input and its own sample's anchor.
    pub own: bool,
    /// The kinds of the two sides.
    pub kinds: (Kind, Kind),
    /// Whether the pair can be related ([`genotype::pairing`]).
    pub pairing: Pairing,
    /// The `somalier relate` pairs table of the pair, when the pairing is
    /// [`Pairing::Relate`]. The caller has checked it names the pair's two
    /// sketches.
    pub table: Option<&'a str>,
}

/// Why a pair was kept as not checked.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Caveat {
    /// The run has no somalier sites file: nothing was compared.
    NoSites,
    /// A variants-only VCF on one side, and the two inputs share only this
    /// many called sites, under [`MIN_IDENTITY_SITES`].
    Thin(i128),
}

impl Caveat {
    /// Why the pair was not checked, and how to get a full check. Every
    /// consumer prints it.
    pub fn message(self) -> String {
        match self {
            Caveat::NoSites => "the run has no somalier sites file, so the genotypes were not compared. To turn the check on, install the sites file (./scripts/setup.sh --sample-qc-data) and pass it with --somalier_sites (SOMALIER_SITES for the scripts).".to_owned(),
            Caveat::Thin(n) => format!(
                "a VCF lists only its variant calls, so og compares it only at the sites both inputs called, and they share {} of the {} a check needs. Give the gVCF, BAM or CRAM for a full check.",
                thousands(n),
                thousands(MIN_IDENTITY_SITES)
            ),
        }
    }
}

/// The status of a pair.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PairStatus {
    /// Two samples' chips: no genotype check can compare them
    /// ([`genotype::chips_share`]).
    Chips,
    /// Not checked: no sites file, or too few called sites with a
    /// variants-only VCF. Never verified and never refused for it.
    NotChecked(Caveat),
    /// The comparison could not decide (`sites`: the sites both inputs
    /// called), or could not run (`sites` is `None`).
    Unsure { why: Unsure, sites: Option<i128> },
    /// One person.
    Same { relatedness: f64, sites: i128 },
    /// Two people.
    Different { relatedness: f64, sites: i128 },
}

/// The status of the pair `e` describes. The thin rule comes first: a pair
/// it applies to is not checked, whatever its verdict would say.
pub fn pair_status(e: Evidence) -> Result<PairStatus, IdentityError> {
    let (a, b) = e.kinds;
    if genotype::chips_share(e.own, a, b) {
        return Ok(PairStatus::Chips);
    }
    let table = match e.pairing {
        Pairing::NoSites => return Ok(PairStatus::NotChecked(Caveat::NoSites)),
        Pairing::Cannot(why) => return Ok(PairStatus::Unsure { why, sites: None }),
        Pairing::Relate => e.table.ok_or_else(|| {
            IdentityError::Io(
                "no somalier pairs table was given for a pair the run compares".to_owned(),
            )
        })?,
    };
    let v = genotype::from_pairs(table)?;
    if let Some(n) = genotype::thin(&v, a, b) {
        return Ok(PairStatus::NotChecked(Caveat::Thin(n)));
    }
    Ok(match v {
        Verdict::Same { relatedness, sites } => PairStatus::Same { relatedness, sites },
        Verdict::Different { relatedness, sites } => PairStatus::Different { relatedness, sites },
        Verdict::Inconclusive { why, sites } => PairStatus::Unsure {
            why,
            sites: Some(sites),
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    const HEAD: &str = "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\thom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness\n";

    /// A pairs table of one pair whose `n` called sites all agree.
    fn table(rel: f64, n: i64) -> String {
        format!("{HEAD}a\tb\t{rel}\t0\t{n}\t1\t2000\t2000\t1\t1\t1\t1\t1\t{n}\t0\t0\t-1\n")
    }

    fn of(kinds: (Kind, Kind), t: &str) -> PairStatus {
        pair_status(Evidence {
            own: false,
            kinds,
            pairing: Pairing::Relate,
            table: Some(t),
        })
        .unwrap()
    }

    #[test]
    fn the_thin_rule_comes_before_any_verdict() {
        use Kind::{Dense, Vcf};
        // A variants-only VCF on either side at 999 called sites: not
        // checked, with the count in its caveat.
        for kinds in [(Vcf, Vcf), (Vcf, Dense), (Dense, Vcf)] {
            assert_eq!(
                of(kinds, &table(1.0, 999)),
                PairStatus::NotChecked(Caveat::Thin(999))
            );
            assert!(matches!(
                of(kinds, &table(1.0, 1000)),
                PairStatus::Same { sites: 1000, .. }
            ));
        }
        // Two dense inputs at 999: unsure, never not checked.
        assert_eq!(
            of((Dense, Dense), &table(1.0, 999)),
            PairStatus::Unsure {
                why: Unsure::Sites(999),
                sites: Some(999)
            }
        );
        let m = Caveat::Thin(412).message();
        assert!(m.contains("they share 412 of the 1,000") && m.contains("for a full check"));
        assert!(Caveat::NoSites.message().contains("--somalier_sites"));
    }

    #[test]
    fn chips_no_sites_and_unsure_pairings_need_no_table() {
        let e = |own, kinds, pairing| {
            pair_status(Evidence {
                own,
                kinds,
                pairing,
                table: None,
            })
            .unwrap()
        };
        assert_eq!(
            e(false, (Kind::Chip, Kind::Chip), Pairing::Relate),
            PairStatus::Chips
        );
        assert_eq!(
            e(true, (Kind::Vcf, Kind::Dense), Pairing::NoSites),
            PairStatus::NotChecked(Caveat::NoSites)
        );
        assert_eq!(
            e(
                true,
                (Kind::Vcf, Kind::Dense),
                Pairing::Cannot(Unsure::NoAnchor)
            ),
            PairStatus::Unsure {
                why: Unsure::NoAnchor,
                sites: None
            }
        );
        assert!(
            pair_status(Evidence {
                own: true,
                kinds: (Kind::Vcf, Kind::Dense),
                pairing: Pairing::Relate,
                table: None,
            })
            .is_err()
        );
    }

    /// The source of a function: from its `fn NAME(` line to the next line
    /// that closes it at the same indent.
    fn body<'a>(src: &'a str, name: &str) -> &'a str {
        let open = format!("fn {name}(");
        let at = src
            .find(&open)
            .unwrap_or_else(|| panic!("no fn {name} in the source"));
        let line_start = src[..at].rfind('\n').map_or(0, |i| i + 1);
        let indent = &src[line_start..at];
        let indent = &indent[..indent.len() - indent.trim_start().len()];
        let close = format!("\n{indent}}}\n");
        let end = src[at..].find(&close).map_or(src.len(), |i| at + i);
        &src[at..end]
    }

    /// What only this file (and `genotype.rs`, which defines them) may
    /// do: read a pairs table into a verdict, apply the thin rule, or
    /// match a verdict. `chips_share` keys a decision too, so evidence.rs
    /// may call it for the key, never for a status.
    const ONLY_HERE: [&str; 9] = [
        "from_pairs(",
        "genotype::thin(",
        "from_values(",
        "Gt::Same",
        "Gt::Different",
        "Gt::Inconclusive",
        "Verdict::Same",
        "Verdict::Different",
        "Verdict::Inconclusive",
    ];

    /// The code paths that write a pair status, and what each must hold:
    /// a call of [`pair_status`], or (`unshared`, the cohort's path for two
    /// rows with no shared label) the status `decide_one` read from it, as
    /// its parameter, or (`run_cohort`, which marks the status files) the
    /// caveats of `cohort::decide`, with one `cohort::mark` call fed by
    /// them.
    const CONSUMERS: [(&str, &str, &str); 5] = [
        ("bind.rs", "bind", "pair_status("),
        ("cohort.rs", "decide_one", "pair_status("),
        ("cohort.rs", "unshared", "status: PairStatus"),
        ("cli.rs", "compare", "pair_status("),
        ("cli.rs", "run_cohort", "cohort::decide("),
    ];

    /// Code lines only: comment lines and each `#[cfg(test)] mod` block
    /// are blanked, so a finding keeps its line number and code after a
    /// test module is still read. A `#[cfg(test)]` on anything but a
    /// module stays in: the guard reads it as code.
    fn code(text: &str) -> String {
        const TEST: &str = "#[cfg(test)]";
        let mut kept = String::new();
        let mut rest = text;
        while let Some(at) = rest.find(TEST) {
            let after = &rest[at..];
            let item = after[TEST.len()..].trim_start();
            let open = after.find('{');
            if !item.starts_with("mod ") || open.is_none() {
                kept.push_str(&rest[..at + TEST.len()]);
                rest = &rest[at + TEST.len()..];
                continue;
            }
            let open = open.unwrap_or(0);
            let mut depth = 0usize;
            let mut end = after.len();
            for (i, c) in after[open..].char_indices() {
                match c {
                    '{' => depth += 1,
                    '}' => {
                        depth -= 1;
                        if depth == 0 {
                            end = open + i + 1;
                            break;
                        }
                    }
                    _ => {}
                }
            }
            kept.push_str(&rest[..at]);
            kept.push_str(&"\n".repeat(after[..end].matches('\n').count()));
            rest = &after[end..];
        }
        kept.push_str(rest);
        kept.lines()
            .map(|l| {
                if l.trim_start().starts_with("//") {
                    ""
                } else {
                    l
                }
            })
            .collect::<Vec<_>>()
            .join("\n")
    }

    /// Every finding of the guard over `dir`: a line outside this file and
    /// genotype.rs that does what only this file may, and a consumer that
    /// does not call [`pair_status`].
    fn guard(dir: &Path) -> Vec<String> {
        let mut found = Vec::new();
        let mut files: Vec<_> = std::fs::read_dir(dir)
            .unwrap()
            .flatten()
            .map(|e| e.path())
            .filter(|p| p.extension().is_some_and(|x| x == "rs"))
            .collect();
        files.sort();
        for p in &files {
            let name = p.file_name().unwrap().to_string_lossy().into_owned();
            if name == "pair.rs" || name == "genotype.rs" {
                continue;
            }
            let text = code(&std::fs::read_to_string(p).unwrap());
            for (n, line) in text.lines().enumerate() {
                for t in ONLY_HERE {
                    if line.contains(t) {
                        found.push(format!("{name}:{}: {t} outside pair_status", n + 1));
                    }
                }
                // A status file is written from a pair's status only by
                // the cohort's decide branch, from the caveat
                // cohort::decide read from pair_status.
                if line.contains("cohort::mark(") && name != "cli.rs" {
                    found.push(format!(
                        "{name}:{}: cohort::mark( outside the cohort decide branch",
                        n + 1
                    ));
                }
                if line.contains("chips_share(") && name != "evidence.rs" {
                    found.push(format!(
                        "{name}:{}: chips_share( outside pair_status",
                        n + 1
                    ));
                }
            }
        }
        for (file, f, needle) in CONSUMERS {
            let text = code(&std::fs::read_to_string(dir.join(file)).unwrap());
            let part = if f == "compare" {
                // The verb's branch in `run`.
                let at = text.find("verb == \"compare\"").expect("the compare verb");
                let end = text[at..]
                    .find("return Ok(());")
                    .map_or(text.len(), |i| at + i);
                &text[at..end]
            } else if f == "run_cohort" {
                // The decide part: what it writes into the status files
                // must come from cohort::decide, and nothing else marks.
                let part = body(&text, f);
                let at = part
                    .find("if mode == \"plan\"")
                    .expect("the cohort plan branch");
                let decide = &part[at..];
                if decide.matches("cohort::mark(").count() != 1 || !decide.contains("kept.caveat") {
                    found.push(format!(
                        "{file}: run_cohort marks a status file from something other than cohort::decide's caveat"
                    ));
                }
                part
            } else {
                body(&text, f)
            };
            if !part.contains(needle) {
                found.push(format!(
                    "{file}: {f} does not read its status from pair_status"
                ));
            }
        }
        found
    }

    #[test]
    fn the_guard_skips_test_modules_only() {
        let t = "fn a() {}\n#[cfg(test)]\nmod tests {\n    fn b() { from_pairs(x) }\n}\nfn c() { from_pairs(y) }\n// from_pairs(z)\n";
        let c = code(t);
        assert!(!c.contains("from_pairs(x)") && !c.contains("from_pairs(z)"));
        // Line 6 is still line 6: findings keep the file's numbers.
        assert_eq!(c.lines().nth(5), Some("fn c() { from_pairs(y) }"));
        // A test attribute on anything but a module is read as code.
        assert!(code("#[cfg(test)]\nfn d() { from_pairs(w) }\n").contains("from_pairs(w)"));
    }

    #[test]
    fn every_pair_status_comes_from_pair_status() {
        let found = guard(&Path::new(env!("CARGO_MANIFEST_DIR")).join("src"));
        assert!(
            found.is_empty(),
            "a pair status written without pair_status:\n{}",
            found.join("\n")
        );
    }
}
