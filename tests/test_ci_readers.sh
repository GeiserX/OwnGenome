#!/usr/bin/env bash
# The migrated callers run on small public/synthetic inputs without Docker.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
OG=${OG:-${REPO}/bin/og}
t=$(mktemp -d)
trap 'rm -rf "$t"' EXIT
export REPO OG
GENOME_DIR=$t SAMPLE=synthetic FIXTURE_DIR=$t E2E_WORK=$t E2E_NOTES=$t/notes \
  bash "$REPO/tests/e2e/rust-z2e-readers.sh"
bash "$REPO/scripts/ci/image-smoke.sh" --self-test
mkdir -p "$t/bash/vcf"
printf '{"genes":{"CYP2C19":{"sourceDiplotypes":[{"allele1":{"name":"*1"}}]}}}\n' > "$t/bash/vcf/s.report.json"
PARITY_ITEMS=pharmcat bash "$REPO/scripts/ci/parity-diff.sh" --self-test "$t/bash" s

# The full copy must compare equal, then only the mutated item is read.
# Record the calls without their arguments. Two reads per comparison,
# one baseline and one mutation should reach the first reader.
export OG_REAL=$OG CALL_LOG="$t/calls"
cat > "$t/reader" <<'SH'
#!/usr/bin/env bash
echo called >> "$CALL_LOG"
exec "$OG_REAL" "$@"
SH
chmod +x "$t/reader"
mkdir -p "$t/bash/clinvar"
printf 'header\nprivate-row-marker\n' > "$t/bash/clinvar/s_clinvar_hits.tsv"
OG="$t/reader" PARITY_ITEMS='pharmcat clinvar' bash "$REPO/scripts/ci/parity-diff.sh" --self-test "$t/bash" s
[ "$(wc -l < "$CALL_LOG")" -eq 4 ]

# A real comparison still checks both items and reports no private rows.
mkdir -p "$t/nf/clinvar" "$t/nf/pharmcat"
cp "$t/bash/vcf/s.report.json" "$t/nf/pharmcat/s.report.json"
printf 'header\ndifferent-row-marker\n' > "$t/nf/clinvar/s_clinvar_hits.tsv"
rc=0
GITHUB_STEP_SUMMARY="$t/summary" PARITY_ITEMS='pharmcat clinvar' \
  bash "$REPO/scripts/ci/parity-diff.sh" "$t/bash" "$t/nf" s > "$t/log" 2>&1 || rc=$?
[ "$rc" -eq 1 ]
grep -qF '| pharmcat | equal |' "$t/summary"
grep -qF '| clinvar | FAIL: differs |' "$t/summary"
if grep -qF 'row-marker' "$t/log" "$t/summary"; then exit 1; fi
