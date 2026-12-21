#!/usr/bin/env bash
# Step 32: when `pypgx compute-control-statistics` fails, pypgx cannot call
# copy number (run-ngs-pipeline with --depth-of-coverage and no
# --control-statistics stops with "SV detection requires
# SampleTable[Statistics]"). The step must say so, run none of the BAM-based
# genes, list them as failed, and still call the VCF-based genes. It used to
# say "SV calling proceeds without normalization" and run each BAM gene into
# that error.
#
# A fake `docker` on PATH stands in for the containers: the in-container
# `bash -c` script of step 32 runs on the host with /genome rewritten to the
# test's genome folder, the PyPGx writer patch skipped, and a fake `pypgx` on
# PATH that behaves like pypgx 0.26.0 on a missing control-statistics file. Every other container call
# succeeds; the summary call writes an empty summary.
#
# Control: with compute-control-statistics working, the BAM genes are called
# with --control-statistics and none fails, so the checks can fail.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

mkdir -p "${WORK}/bin" "${WORK}/tools"
cat > "${WORK}/bin/docker" <<'FAKE'
#!/usr/bin/env bash
printf '%s\n' "$*" >> "$FAKE_DOCKER_LOG"
host() { printf '%s' "${GENOME_DIR}${1#/genome}"; }
args=("$@")
for ((i = 0; i < ${#args[@]}; i++)); do
  case "${args[i]}" in
    -c)
      if [ "${args[i - 1]}" = bash ]; then
        script=${args[i + 1]//\/genome\//${GENOME_DIR}/}
        # The real PyPGx writer patch needs an installed PyPGx; the fake has none.
        script=${script/. \/pypgx-writer.sh/:}
        tail=()
        for ((j = i + 2; j < ${#args[@]}; j++)); do
          a=${args[j]}
          case "$a" in
            /genome/*) a=$(host "$a") ;;
          esac
          tail+=("$a")
        done
        PATH="${FAKE_TOOLS}:${PATH}" exec "$BASH" -c "$script" "${tail[@]}"
      fi ;;
    --out) out=$(host "${args[i + 1]}"); mkdir -p "$(dirname "$out")"; : > "$out" ;;
  esac
done
exit 0
FAKE
cat > "${WORK}/tools/pypgx" <<'FAKE'
#!/usr/bin/env bash
printf '%s\n' "$*" >> "$PYPGX_LOG"
case "$1" in
  prepare-depth-of-coverage) : > "$2" ;;
  compute-control-statistics)
    [ "$FAKE_CTRL" = works ] || { echo "planted failure" >&2; exit 1; }
    : > "$3" ;;
  run-ngs-pipeline)
    variants=""
    prev=""
    for a in "$@"; do
      if [ "$prev" = "--variants" ]; then
        variants=$a
        break
      fi
      prev=$a
    done
    [ -n "$variants" ] && [[ "$variants" != -* ]] || { echo "ERROR: --variants missing or empty: '${variants}'" >&2; exit 1; }
    case " $* " in
      *" --depth-of-coverage "*)
        case " $* " in
          *" --control-statistics "*) ;;
          *) echo "ValueError: SV detection requires SampleTable[Statistics]" >&2; exit 1 ;;
        esac ;;
    esac
    mkdir -p "$3" ;;
esac
exit 0
FAKE
chmod +x "${WORK}/bin/docker" "${WORK}/tools/pypgx"

GD="${WORK}/genome"
mkdir -p "${GD}/S1/aligned" "${GD}/S1/vcf" "${GD}/reference"
for f in aligned/S1_sorted.bam aligned/S1_sorted.bam.bai vcf/S1.vcf.gz vcf/S1.vcf.gz.tbi; do : > "${GD}/S1/${f}"; done
: > "${GD}/reference/GRCh38_no_alt_analysis_set.fasta"
: > "${GD}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
# shellcheck source=../versions.env
. "${REPO}/versions.env"
BUNDLE="${GD}/reference/pypgx-bundle"
git init -q "$BUNDLE"
git -C "$BUNDLE" -c user.name=t -c user.email=t@example.invalid commit -q --allow-empty -m bundle
git -C "$BUNDLE" tag "$PYPGX_BUNDLE_VERSION"
LOG="${WORK}/docker.log"
PLOG="${WORK}/pypgx.log"

# run_step <control statistics: works|fails>; sets OUT and RC
run_step() {
  : > "$LOG"
  : > "$PLOG"
  set +e
  OUT=$(PATH="${WORK}/bin:${PATH}" GENOME_DIR="$GD" FAKE_DOCKER_LOG="$LOG" FAKE_TOOLS="${WORK}/tools" \
    PYPGX_LOG="$PLOG" FAKE_CTRL="$1" "$BASH" "${REPO}/scripts/32-pypgx.sh" S1 2>&1)
  RC=$?
  set -e
}

# --- control: control statistics computed ---------------------------------
run_step works
if [ "$RC" -eq 0 ] && grep -q '^run-ngs-pipeline CYP2D6 .*--control-statistics' "$PLOG" \
  && ! grep -q '^Failed genes:' <<<"$OUT"; then
  pass "with control statistics the BAM genes are called with them"
else
  fail "control run: rc=${RC}; $(cat "$PLOG"); ${OUT}"
fi

# --- control statistics fail -------------------------------------------------
run_step fails
if grep -q 'compute-control-statistics failed: pypgx cannot call copy number without it' <<<"$OUT" \
  && ! grep -q 'proceeds without normalization' <<<"$OUT"; then
  pass "the step says pypgx cannot call copy number without control statistics"
else
  fail "the step's message on failed control statistics: ${OUT}"
fi
if grep '^run-ngs-pipeline' "$PLOG" | grep -- '--depth-of-coverage' > /dev/null; then
  fail "a BAM gene was run without control statistics: $(grep '^run-ngs-pipeline' "$PLOG")"
else
  pass "no BAM gene is run without control statistics"
fi
if grep -q '^Failed genes:.* CYP2D6' <<<"$OUT" && grep -q '^Failed genes:.* UGT2B17' <<<"$OUT"; then
  pass "the BAM genes are listed as failed"
else
  fail "the BAM genes are not listed as failed: ${OUT}"
fi
if grep -q '^run-ngs-pipeline CYP2C19 ' "$PLOG" && [ "$RC" -eq 0 ]; then
  pass "the VCF genes are still called"
else
  fail "the VCF genes were not called (rc=${RC}): $(cat "$PLOG")"
fi

# The Nextflow module takes the same path.
NF="${REPO}/modules/local/pypgx/main.nf"
if grep -q 'compute-control-statistics failed: pypgx cannot call copy number without it' "$NF"; then
  pass "the PYPGX module gives the same message"
else
  fail "the PYPGX module does not say that copy number cannot be called"
fi

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "all checks passed"
