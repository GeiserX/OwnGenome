#!/usr/bin/env bash
# CLINVAR_NORM (modules/local/clinvar_norm/main.nf) under -resume: Nextflow
# keys a staged file on its path, size and modification time, so a ClinVar
# file replaced by another release at the same path, with the same size and
# time, would reuse the old release's normalised copy. Each input carries its
# digest (content_id in workflows/pgx.nf, docs/design/cache-keys.md), so:
#
#   1. a second run with -resume and the same files reuses the task (the
#      control: -resume works here);
#   2. ClinVar replaced at the same path, size and time runs it again;
#   3. so does the reference's .fai;
#   4. a byte-identical copy put back with its time keeps the task cached.
#
# It runs CLINVAR_NORM's stub in a small workflow, with the real Nextflow and
# og (og cache digest) on the host. Without nextflow it skips, unless
# NF_RESUME_REQUIRE=1 (the Nextflow CI job sets it).
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v nextflow > /dev/null 2>&1; then
  if [ "${NF_RESUME_REQUIRE:-}" = 1 ]; then
    echo "FAIL: nextflow is not on PATH, and NF_RESUME_REQUIRE=1"
    exit 1
  fi
  echo "SKIP: nextflow is not on PATH"
  exit 0
fi
export OG=${OG:-${REPO}/bin/og}
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

cd "$WORK"
ln -s "$REPO" repo
mkdir data
printf 'clinvar release A\n' > data/clinvar.vcf.gz
printf 'index A\n' > data/clinvar.vcf.gz.tbi
printf '>chr1\nACGT\n' > data/ref.fa
printf 'chr1\t4\t6\t4\t5\n' > data/ref.fa.fai
cat > wrapper.nf <<'NF'
include { CLINVAR_NORM } from './repo/modules/local/clinvar_norm/main'
include { content_id   } from './repo/workflows/pgx'

workflow {
    CLINVAR_NORM(
        Channel.value(file(params.clinvar)).map { f -> content_id(f) },
        Channel.value(file("${params.clinvar}.tbi")).map { f -> content_id(f) },
        Channel.value(file(params.reference)).map { f -> content_id(f) },
        Channel.value(file("${params.reference}.fai")).map { f -> content_id(f) }
    )
}
NF
# The stub writes task.container into versions.yml; no engine runs it.
printf "process.container = 'stub/bcftools:1'\n" > stub.config

# status NAME [-resume]: run the workflow and print CLINVAR_NORM's status
# (COMPLETED or CACHED) from this run's trace.
status() {
  local name=$1
  shift
  nextflow -q run wrapper.nf -stub -c stub.config "$@" --clinvar data/clinvar.vcf.gz \
    --reference data/ref.fa -with-trace "trace-${name}.txt" > "run-${name}.log" 2>&1 \
    || { cat "run-${name}.log"; echo "FAIL: the ${name} run failed"; exit 1; }
  awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
    $c["name"] ~ /^CLINVAR_NORM/ { print $c["status"] }' "trace-${name}.txt"
}
# same_time FILE TEXT: write TEXT into FILE, keeping its size and time.
same_time() {
  local f=$1 text=$2
  [ "${#text}" -eq "$(($(wc -c < "$f") - 1))" ] || { echo "FAIL: '${text}' does not keep ${f}'s size"; exit 1; }
  touch -r "$f" time.ref
  printf '%s\n' "$text" > "$f"
  touch -r time.ref "$f"
}

s=$(status first)
[ "$s" = COMPLETED ] || fail "the first run did not run CLINVAR_NORM (status '${s}')"

s=$(status resume -resume)
if [ "$s" = CACHED ]; then
  pass "-resume with the same files reuses CLINVAR_NORM"
else
  fail "-resume with the same files ran CLINVAR_NORM again (status '${s}'), so the cases below prove nothing"
fi

cp -p data/clinvar.vcf.gz release-a.vcf.gz
same_time data/clinvar.vcf.gz 'clinvar release B'
s=$(status new-release -resume)
if [ "$s" = COMPLETED ]; then
  pass "ClinVar replaced at the same path, size and time runs CLINVAR_NORM again"
else
  fail "ClinVar replaced at the same path, size and time reused the old release's normalised copy (status '${s}')"
fi

same_time data/ref.fa.fai $'chr1\t4\t6\t4\t9'
s=$(status new-fai -resume)
if [ "$s" = COMPLETED ]; then
  pass "a reference .fai replaced at the same path, size and time runs CLINVAR_NORM again"
else
  fail "a reference .fai replaced at the same path, size and time kept the task (status '${s}')"
fi

s=$(status settled -resume)
[ "$s" = CACHED ] || fail "an unchanged second resume ran CLINVAR_NORM again (status '${s}')"
cp -p data/clinvar.vcf.gz copy.vcf.gz
rm data/clinvar.vcf.gz
cp -p copy.vcf.gz data/clinvar.vcf.gz
s=$(status same-bytes -resume)
if [ "$s" = CACHED ]; then
  pass "a byte-identical copy put back with its time keeps CLINVAR_NORM cached"
else
  fail "a byte-identical copy put back with its time ran CLINVAR_NORM again (status '${s}')"
fi

echo ""
if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
