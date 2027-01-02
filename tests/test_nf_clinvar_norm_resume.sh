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
# Cases 1-4 run CLINVAR_NORM's stub in a small workflow, with the real
# Nextflow and og (og cache digest) on the host. Cases 5-7 run the real
# scripts of CLINVAR_NORM and CLINVAR_SCREEN, with no container, a fake
# bcftools and og's clinvar tools in the workflow's bin/ (Nextflow puts it on
# the task PATH) and the real og cache. A screen's hits then carry the text
# of the ClinVar release the tasks read:
#
#   5. ClinVar replaced after the launch digest, before the task starts,
#      fails CLINVAR_NORM (og cache verify), and the next -resume with the
#      launch's release back in place runs it and publishes that release's
#      hits, never the replacement's cached under the launch's digest;
#   6. the same for a replacement while the task runs (og cache verify
#      --unchanged);
#   7. A, then B, then A again under -resume publishes A's hits again
#      (publishDir overwrite: true), not B's;
#   8. the GENCODE gene file of CLINVAR_SCREEN replaced at the same path, size
#      and time runs that task again, and only that one.
#
# Without nextflow it skips, unless NF_RESUME_REQUIRE=1 (the Nextflow CI job
# sets it).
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
        Channel.value(file("${params.reference}.fai")).map { f -> content_id(f) },
        Channel.value(['', [], '', []])
    )
}
NF
# Use a slash-free stub label in versions.yml so the image check ignores it. No engine runs.
printf "process.container = 'stub-bcftools:1'\n" > stub.config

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

# --- og that does not answer ----------------------------------------------------
# A stub run reads no file, so a checkout without a built og (bin/og exits 127)
# still runs the stubs. Any other failure of og stops it, and so does a missing
# og in a real run.
no_og() {  # no_og NAME EXIT [nextflow options]: the exit code of a run whose og exits EXIT
  local name=$1 code=$2 rc=0
  shift 2
  printf '#!/bin/sh\necho "og gives no digest" >&2\nexit %s\n' "$code" > "og-${code}"
  chmod +x "og-${code}"
  OG="${PWD}/og-${code}" nextflow -q run wrapper.nf -c stub.config "$@" --clinvar data/clinvar.vcf.gz \
    --reference data/ref.fa > "run-${name}.log" 2>&1 || rc=$?
  echo "$rc"
}
rc=$(no_og stub-no-og 127 -stub)
if [ "$rc" = 0 ]; then
  pass "a stub run goes on where og is not built"
else
  cat run-stub-no-og.log
  fail "a stub run stopped where og is not built (exit ${rc})"
fi
for c in "stub-og-fails 1 -stub" "real-no-og 127"; do
  read -r name code opt <<<"$c"
  rc=$(no_og "$name" "$code" ${opt:+"$opt"})
  if [ "$rc" != 0 ] && grep -qF "failed (exit ${code})" "run-${name}.log"; then
    pass "${name}: the run stops and gives og's exit ${code}"
  else
    cat "run-${name}.log"
    fail "${name}: the run did not stop with og's exit ${code} (exit ${rc})"
  fi
done

# --- 5-7: the real scripts ------------------------------------------------------
REAL="${WORK}/real"
mkdir -p "${REAL}/bin" "${REAL}/data"
ln -s "$REPO" "${REAL}/repo"
# bin/og finds its build beside its own path, so it runs from there.
printf '#!/usr/bin/env bash\nexec %q "$@"\n' "$OG" > "${REAL}/bin/og-real"
chmod +x "${REAL}/bin/og-real"
ln -s "${REPO}/bin/filter-ledger" "${REAL}/bin/filter-ledger"
# bcftools over plain text: a command with -o writes, and one without prints,
# the text of every file it names (option values aside) and of stdin when it
# names none, so a hits file carries the release text its inputs held.
# query %CHROM names chr1, index -n counts 1, -t and -c write an index. The first
# query of ClinVar's contigs replaces it with swap-during when that file exists.
cat > "${REAL}/bin/bcftools" <<FAKE
#!/usr/bin/env bash
set -euo pipefail
SWAP="${REAL}/swap-during"
FAKE
cat >> "${REAL}/bin/bcftools" <<'FAKE'
sub=$1; shift
out='' files=() h=false H=false n=false q=false t=false c=false
while [ $# -gt 0 ]; do
  case "$1" in
    -o) out=$2; shift 2; continue ;;
    '-f') [ "$sub $2" != 'query %CHROM\n' ] || q=true; shift 2; continue ;;
    -T|-R|-i|-c|-a|-m|-d|-s|-x|--pair-logic|--multi-overlaps|--old-rec-tag)
      [ "$sub $1" = "index -c" ] && c=true && { shift; continue; }
      shift 2; continue ;;
    -h) h=true ;; -H) H=true ;; -n) n=true ;; -t) t=true ;;
    -*) ;;
    *) files+=("$1") ;;
  esac
  shift
done
case "$sub" in
  index)
    f=${files[0]}
    if $n; then echo 1
    elif $c; then : > "${f}.csi"
    else : > "${f}.tbi"
    fi
    exit 0 ;;
esac
if $q; then
  echo chr1
  case "${files[0]}" in *clinvar.vcf.gz) if [ -f "$SWAP" ]; then cp "$SWAP" "${files[0]}"; rm -f "$SWAP"; fi ;; esac
  exit 0
fi
if $h; then printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'; exit 0; fi
if $H; then printf 'chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n'; exit 0; fi
body() { if [ ${#files[@]} -eq 0 ] || [ "${files[0]}" = - ]; then cat; else cat "${files[@]}"; fi; }
if [ -n "$out" ]; then body > "$out"; else body; fi
FAKE
# og: the real og cache; og clinvar's tools pass their text through.
cat > "${REAL}/bin/og" <<'FAKE'
#!/usr/bin/env bash
here=$(cd "$(dirname "$0")" && pwd)
case "$1 ${2:-}" in
  "cache "*) exec "${here}/og-real" "$@" ;;
  "clinvar ref-check") ;;
  "clinvar join-adjacent") if [ "$4" = tag ]; then cat "${@: -1}"; else cat; fi ;;
  "clinvar conflicting-hits") case " $* " in *" --skip "*) ;; *) cat > /dev/null ;; esac; printf 'chrom\tpos\n' ;;
  "clinvar deep-intronic") printf 'chrom\tpos\tref\talt\tgenotype\tid\tgene\tcall\n' ;;
  "clinvar hits") : ;;
  *) echo "fake og: unexpected call: $*" >&2; exit 2 ;;
esac
FAKE
chmod +x "${REAL}/bin/bcftools" "${REAL}/bin/og"
cat > "${REAL}/main.nf" <<'NF'
include { CLINVAR_NORM   } from './repo/modules/local/clinvar_norm/main'
include { CLINVAR_SCREEN } from './repo/modules/local/clinvar_screen/main'
include { content_id     } from './repo/workflows/pgx'

workflow {
    def cv = file(params.clinvar)
    CLINVAR_NORM(
        Channel.value(cv).map { f -> content_id(f) },
        Channel.value(file("${params.clinvar}.tbi")).map { f -> content_id(f) },
        Channel.value(file(params.reference)).map { f -> content_id(f) },
        Channel.value(file("${params.reference}.fai")).map { f -> content_id(f) },
        Channel.value(['', [], '', []])
    )
    CLINVAR_SCREEN(
        Channel.of(tuple([id: 'S1'], file(params.vcf), file("${params.vcf}.tbi"), [], [])),
        Channel.value(cv),
        Channel.value(file("${params.clinvar}.tbi")),
        CLINVAR_NORM.out.norm,
        Channel.value([[], []]),
        Channel.value(file(params.reference)),
        Channel.value(file("${params.reference}.fai")),
        Channel.value(file(params.sites)),
        Channel.value(file(params.genes)).map { f -> content_id(f) }
    )
}
NF
# Keep the local label slash-free for the image check. The engine is off.
cat > "${REAL}/real.config" <<CONF
process.container = 'stub-bcftools:1'
params.publish_dir_mode = 'copy'
params.outdir = '${REAL}/out'
process.beforeScript = 'if [ -f ${REAL}/swap-before ]; then cp ${REAL}/swap-before ${REAL}/data/clinvar.vcf.gz; rm -f ${REAL}/swap-before; fi'
CONF
cd "$REAL"
printf 'clinvar release A\n' > data/clinvar.vcf.gz
: > data/clinvar.vcf.gz.tbi
printf '>chr1\nACGT\n' > data/ref.fa
printf 'chr1\t4\t6\t4\t5\n' > data/ref.fa.fai
printf 'chr1\t1\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n' > data/s1.vcf.gz
: > data/s1.vcf.gz.tbi
printf 'chrom\tpos\tref\talt\tgene\tid\tnote\n' > data/sites.tsv
printf 'gene spans A\n' > data/genes.gtf
cp -p data/clinvar.vcf.gz release-a.vcf.gz
printf 'clinvar release B\n' > release-b.vcf.gz
HITS="${REAL}/out/S1/clinvar/S1_clinvar_hits.vcf"

# real NAME [ARGS]: run the workflow; RC is its exit code, ST the status of
# CLINVAR_NORM and CLINVAR_SCREEN in this run's trace.
real() {
  local name=$1
  shift
  RC=0
  nextflow -q run main.nf -c real.config "$@" --clinvar data/clinvar.vcf.gz --reference data/ref.fa \
    --vcf data/s1.vcf.gz --sites data/sites.tsv --genes data/genes.gtf -with-trace "trace-${name}.txt" > "run-${name}.log" 2>&1 || RC=$?
  ST=$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
    $c["name"] ~ /^CLINVAR_(NORM|SCREEN)/ { sub(/ .*/, "", $c["name"]); print $c["name"] "=" $c["status"] }' \
    "trace-${name}.txt" 2>/dev/null | sort | paste -sd' ' -)
}
# hits_of RELEASE CASE: the published hits carry RELEASE's text and no other.
hits_of() {
  local other=B
  [ "$1" = A ] || other=A
  if grep -q "clinvar release $1" "$HITS" 2>/dev/null && ! grep -q "clinvar release ${other}" "$HITS"; then
    pass "$2"
  else
    fail "$2: the published hits hold: $(tr '\n' '|' < "$HITS" 2>/dev/null)"
  fi
}

real a-first
[ "$RC" -eq 0 ] || { cat run-a-first.log; fail "the first real run failed"; }
hits_of A "the first run with release A publishes A's hits (the control)"

# 5. B lands after the launch digest, before CLINVAR_NORM starts.
cp release-b.vcf.gz swap-before
rm -rf work .nextflow* out
cp -p release-a.vcf.gz data/clinvar.vcf.gz
real swap-before
if [ "$RC" -ne 0 ] && grep -q 'is not the file the run digested' "run-swap-before.log"; then
  pass "ClinVar replaced after the launch digest fails CLINVAR_NORM"
else
  fail "ClinVar replaced after the launch digest: exit ${RC}, ${ST}"
fi
cp -p release-a.vcf.gz data/clinvar.vcf.gz
real swap-before-resume -resume
if [ "$RC" -eq 0 ] && [[ " $ST " == *" CLINVAR_NORM=COMPLETED "* ]]; then
  pass "the -resume after it runs CLINVAR_NORM again"
else
  fail "the -resume after a replacement before the task: exit ${RC}, ${ST}"
fi
hits_of A "the -resume with A back publishes A's hits, not B's cached under A's digest"

# 6. B lands while CLINVAR_NORM runs.
cp release-b.vcf.gz swap-during
rm -rf work .nextflow* out
cp -p release-a.vcf.gz data/clinvar.vcf.gz
real swap-during
if [ "$RC" -ne 0 ] && grep -q 'changed while this task ran' "run-swap-during.log"; then
  pass "ClinVar replaced while CLINVAR_NORM runs fails it"
else
  fail "ClinVar replaced while CLINVAR_NORM runs: exit ${RC}, ${ST}"
fi
cp -p release-a.vcf.gz data/clinvar.vcf.gz
real swap-during-resume -resume
if [ "$RC" -eq 0 ] && [[ " $ST " == *" CLINVAR_NORM=COMPLETED "* ]]; then
  pass "the -resume after it runs CLINVAR_NORM again"
else
  fail "the -resume after a replacement during the task: exit ${RC}, ${ST}"
fi
hits_of A "the -resume with A back publishes A's hits"

# 7. A, then B, then A again: the cached tasks of A publish again.
cp -p release-b.vcf.gz data/clinvar.vcf.gz
real b -resume
[ "$RC" -eq 0 ] || fail "the run with release B failed: ${ST}"
hits_of B "a -resume with release B publishes B's hits"
cp -p release-a.vcf.gz data/clinvar.vcf.gz
real a-again -resume
if [ "$RC" -eq 0 ] && [ "$ST" = "CLINVAR_NORM=CACHED CLINVAR_SCREEN=CACHED" ]; then
  pass "A again under -resume reuses A's tasks"
else
  fail "A again under -resume: exit ${RC}, ${ST} (want both CACHED, or the case below proves nothing)"
fi
hits_of A "A, then B, then A again publishes A's hits, not B's"

# 8. The gene file decides which called neighbours a hit's tag names.
same_time data/genes.gtf 'gene spans B'
real new-genes -resume
if [ "$RC" -eq 0 ] && [ "$ST" = "CLINVAR_NORM=CACHED CLINVAR_SCREEN=COMPLETED" ]; then
  pass "a gene file replaced at the same path, size and time runs CLINVAR_SCREEN again"
else
  fail "a gene file replaced at the same path, size and time: exit ${RC}, ${ST}"
fi
real same-genes -resume
[ "$ST" = "CLINVAR_NORM=CACHED CLINVAR_SCREEN=CACHED" ] \
  || fail "an unchanged resume after it ran a task again: ${ST}"
cd "$WORK"

echo ""
if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
