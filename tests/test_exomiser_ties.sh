#!/usr/bin/env bash
# Only DOCK8's two equal-score diagnoses in the Pfeiffer quartet may swap.
set -euo pipefail
cd "$(dirname "$0")/.."
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

orpha='Combined immunodeficiency due to DOCK8 deficiency (ORPHA:217390)'
omim='Hyper-IgE syndrome 2, autosomal recessive, with recurrent infections (OMIM:243700)'
other='Other diagnosis (OMIM:999999)'

report() {
  local gene=$1 score=$2 disease=$3
  printf 'rank\tgene\tmoi\texomiser_score\tphenotype_score\tvariant_score\tdisease\n'
  printf '5\t%s\tAR\t%s\t0.539\t0.550\t%s\n' "$gene" "$score" "$disease"
  printf '5. %s (autosomal recessive): Exomiser score %s (symptom match 0.539, variant 0.550). A, linked disease %s, ClinVar benign; B, linked disease %s, highest population frequency not seen.\n' \
    "$gene" "$score" "$disease" "$disease"
}

compare() {
  local expected=$1 gene=$2 score=$3 left=$4 right=$5 label=$6
  report "$gene" "$score" "$left" > "$work/left"
  report "$gene" "$score" "$right" > "$work/right"
  for side in left right; do
    awk -f tests/e2e/exomiser-ties.awk "$work/$side" > "$work/$side.out"
  done
  for line in 2 3; do
    a=$(sed -n "${line}p" "$work/left.out")
    b=$(sed -n "${line}p" "$work/right.out")
    result=different
    if [[ "$a" == "$b" ]]; then result=equal; fi
    if [[ -z "$a" || -z "$b" || "$expected" != "$result" ]]; then
      echo "FAIL: $label (line $line, expected $expected, got $result)"
      exit 1
    fi
  done
  echo "ok: $label (table and text)"
}

compare equal DOCK8 0.005 "$orpha" "$omim" 'known tie'
compare different DOCK8 0.005 "$orpha" "$other" 'unrelated disease at the same score'
compare different OTHER 0.005 "$orpha" "$omim" 'another gene'
compare different DOCK8 0.006 "$orpha" "$omim" 'another score'
compare different DOCK8 0.005 "$orpha" 'Other diagnosis (ORPHA:217390)' 'wrong name for a known ID'
