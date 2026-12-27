#!/usr/bin/env bash
# Stop at the first container call, emitting the exact bytes the reader chose.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export GENOME_DIR=$work/data
dir=$GENOME_DIR/synthetic/vep
mkdir -p "$dir" "$work/lib"
cp "$repo/scripts/"{23-clinical-filter,31-slivar}.sh "$work/"
cp "$repo/scripts/lib/clinical-input.sh" "$work/lib/"
cat > "$work/lib/common.sh" <<'HOOK'
validate_sample() { :; }
BCFTOOLS_IMAGE=placeholder
PGP_ROOT=placeholder
cpath() { echo "$1"; }
run_in() {
  printf '%s\n' "$INPUT" > "$GENOME_DIR/choice"
  cat "$INPUT" > "$GENOME_DIR/output"
  exit 0
}
HOOK
sed -n '/^_digest()/,/^}/p; /^_calls()/,/^)/p; /^same_calls()/,/^}/p; /^withdraw_results()/,/^}/p; /^hits_of_other_calls()/,/^}/p' "$repo/scripts/lib/common.sh" >> "$work/lib/common.sh"
vcf() { printf '##fileformat=VCFv4.2\nchr1\t%s\t.\tA\tG\t50\tPASS\t%sCSQ=G|HIGH\tGT\t0/1\n' "$1" "${2:-}"; }
plain=$dir/synthetic_vep.vcf
compressed=$plain.gz
annotated=$dir/synthetic_annotated.vcf.gz
vcf 100 > "$plain"
vcf 100 'X=1;' | gzip -c > "$work/compressed.saved"
touch -t 202302010000 "$work/compressed.saved"
for reader in "$work/"*.sh; do
  vcf 100 > "$plain"
  vcf 100 'CADD_PHRED=30;' | gzip -c > "$annotated"
  touch -t 202303010000 "$annotated"
  for stamp in 202304010000 202301010000; do
    # Both readers remove the gzip before compressing a selected plain file.
    cp -p "$work/compressed.saved" "$compressed"
    touch -t "$stamp" "$plain"
    rm -f "$GENOME_DIR/choice" "$GENOME_DIR/output"
    OG_CLINICAL_INPUT=annotated bash "$reader" synthetic > "$work/run.log" 2>&1
    [[ $(cat "$GENOME_DIR/choice") == "$annotated" ]] || {
      echo "FAIL: $(basename "$reader") picked a different input at $stamp" >&2
      exit 1
    }
    cmp "$annotated" "$GENOME_DIR/output"
    OG_CLINICAL_INPUT=vep bash "$reader" synthetic > "$work/run.log" 2>&1
    cmp "$plain" "$GENOME_DIR/output"
  done
  OG_CLINICAL_INPUT=auto bash "$reader" synthetic > "$work/run.log" 2>&1
  cmp "$annotated" "$GENOME_DIR/output"
  # The calls decide, not the times: a newer source with the same calls keeps the
  # annotation, an older source with other calls does not.
  touch -t 202304010000 "$plain"
  OG_CLINICAL_INPUT=auto bash "$reader" synthetic > "$work/run.log" 2>&1
  cmp "$annotated" "$GENOME_DIR/output"
  vcf 900 > "$plain"
  touch -t 202304010000 "$plain"
  touch -t 202305010000 "$annotated"
  OG_CLINICAL_INPUT=auto bash "$reader" synthetic > "$work/run.log" 2>&1
  cmp "$plain" "$GENOME_DIR/output"
  # An explicit VEP source never selects the competing annotation.
  (
    mv "$plain" "$work/plain.saved"
    trap 'mv "$work/plain.saved" "$plain"; rm -f "$compressed"' EXIT
    cp "$work/compressed.saved" "$compressed"
    for stamp in 202301010000 202304010000; do
      touch -t "$stamp" "$compressed"
      rm -f "$GENOME_DIR/choice" "$GENOME_DIR/output"
      OG_CLINICAL_INPUT=vep bash "$reader" synthetic > "$work/run.log" 2>&1 || {
        cat "$work/run.log" >&2
        exit 1
      }
      [[ $(cat "$GENOME_DIR/choice") == "$compressed" ]]
      cmp "$compressed" "$GENOME_DIR/output"
    done
    for condition in empty-plain empty-gzip missing; do
      case "$condition" in
        empty-plain) : > "$plain" ;;
        empty-gzip) rm -f "$plain"; : > "$compressed" ;;
        missing) rm -f "$compressed" ;;
      esac
      rm -f "$GENOME_DIR/choice"
      if OG_CLINICAL_INPUT=vep bash "$reader" synthetic > "$work/run.log" 2>&1; then
        echo "FAIL: $(basename "$reader") accepted $condition VEP input" >&2
        exit 1
      fi
      [[ ! -e $GENOME_DIR/choice ]]
      grep -Fq 'required vep input' "$work/run.log"
    done
  )
  for condition in empty missing; do
    if [[ $condition == empty ]]; then : > "$annotated"; else rm -f "$annotated"; fi
    summary=$GENOME_DIR/synthetic/slivar/synthetic_slivar_summary.tsv
    if [[ $reader == */31-slivar.sh ]]; then
      mkdir -p "$(dirname "$summary")"
      printf 'stale\n' > "$summary"
    fi
    if OG_CLINICAL_INPUT=annotated bash "$reader" synthetic > "$work/run.log" 2>&1; then exit 1; fi
    grep -Fq 'required annotated input' "$work/run.log"
    if [[ $reader == */31-slivar.sh && -e $summary ]]; then
      echo "FAIL: slivar left a stale summary after $condition input" >&2
      exit 1
    fi
  done
done
echo "Both readers kept their declared input and rejected missing and empty inputs."

# Every direct harness call must name its input, even when new cases are added.
if grep -hE 'run_step (23-clinical-filter|31-slivar)\.sh ' "$repo"/tests/e2e/*.sh |
    grep -Ev 'OG_CLINICAL_INPUT=(vep|annotated) run_step '; then
  echo "Missing declared clinical input" >&2
  exit 1
fi
