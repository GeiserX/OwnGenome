#!/usr/bin/env bash
# docs/results/ancestry-and-lineage.md tells a reader how the report shows
# chrM heteroplasmy. Two of its claims depend on how the chrM collector
# (rust/crates/og-summary/src/collect/group_c/chrm.rs) treats a site with
# several ALT alleles:
#
#   1. a site takes the highest allele fraction of its passing alleles, so a
#      site with alleles at 0.06 and 0.20 is not flagged low_af and not
#      counted as low-level, while the 0.06 allele's own annotated row is;
#      the low-level band row must say so;
#   2. an allele whose own filter is unresolved (AS_FilterStatus gives it no
#      status) is left out of the listing unless ClinVar classes it P/LP; the
#      listing caveat must say so.
#
# Each check runs only while the collector still does what the claim
# describes, and each has a planted copy of the old wording that must fail.
#
# Run: bash tests/test_mito_heteroplasmy_doc_claims.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
DOC="${REPO}/docs/results/ancestry-and-lineage.md"
CHRM="${REPO}/rust/crates/og-summary/src/collect/group_c/chrm.rs"
FAILS=0
pass() { echo "ok:   $1"; }
fail() { echo "FAIL: $1"; FAILS=$((FAILS + 1)); }

# site_note TEXT: prints what the low-level band row lacks.
site_note() {
  [[ "$1" == *"highest allele fraction"* && "$1" == *"own row"* ]] || { echo "lacks: a site takes its highest allele fraction"; return 1; }
}
# filter_note TEXT: prints what the listing caveat lacks.
filter_note() {
  [[ "$1" == *"unresolved"* && "$1" == *"VUS"* ]] || { echo "lacks: an unresolved allele filter leaves a VUS out"; return 1; }
}

LOW_ROW=$(grep -F '| 0.05 to under 0.10 |' "$DOC" || true)
LISTING=$(grep -F 'anything but benign, whatever its AF' "$DOC" || true)
[ -n "$LOW_ROW" ] || fail "${DOC#"${REPO}"/}: no low-level band row (| 0.05 to under 0.10 |)"
[ -n "$LISTING" ] || fail "${DOC#"${REPO}"/}: no listing caveat (anything but benign, whatever its AF)"

if grep -qF 'py_max(&a)' "$CHRM"; then
  if out=$(site_note "$LOW_ROW"); then
    pass "the low-level band row says a site takes its highest allele fraction"
  else
    fail "the low-level band row: ${out}"
  fi
  # shellcheck disable=SC2016 # the backticks are the doc's own Markdown
  planted='| 0.05 to under 0.10 | Low-level heteroplasmy: often age-related somatic. The report flags these calls (`low_af`) |'
  if out=$(site_note "$planted"); then
    fail "control: a band row without the highest-fraction rule passed"
  else
    pass "control: a band row without the highest-fraction rule fails: ${out}"
  fi
else
  pass "the collector no longer takes the highest allele fraction: no rule to name"
fi

if grep -qF 'if filter_unresolved {' "$CHRM" && grep -qF 'if !is_plp {' "$CHRM"; then
  if out=$(filter_note "$LISTING"); then
    pass "the listing caveat names the unresolved allele filter"
  else
    fail "the listing caveat: ${out}"
  fi
  planted='the report lists each call ClinVar classes as anything but benign, whatever its AF. It leaves out an allele that fails its own filter at a multiallelic site, even when the site passes'
  if out=$(filter_note "$planted"); then
    fail "control: a caveat without the unresolved filter passed"
  else
    pass "control: a caveat without the unresolved filter fails: ${out}"
  fi
else
  pass "the collector no longer drops unresolved non-P/LP alleles: no exclusion to name"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "RESULT: ${FAILS} FAILED"
  exit 1
fi
echo "RESULT: ALL PASS"
