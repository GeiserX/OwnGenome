#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# scripts/lib/cache.sh as a step uses it (docs/design/cache-keys.md). A
# small step reads one input and an optional panel and writes one output
# with a timestamp in it, so a rerun is visible. Each case runs it:
#
# - a second run skips; a new setting, a new panel, a raised CACHE_RECIPE
#   and a same-size, same-mtime edit of the input each run it again, a new
#   time alone does not;
# - a byte-identical copy of the input, a moved GENOME_DIR and a read-only
#   GENOME_DIR each skip, and the read-only skip writes nothing there;
# - an output made before receipts, which the step's old check would skip,
#   is adopted once with no rerun, and a changed input after that reruns;
# - a step that requires another step's output made before receipts
#   passes while the sample's alignment is unchanged, and after it changed
#   stops with exit 2 and names the step to run again;
# - common.sh sources cache.sh, and cache.sh parses under bash 3.2.

set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'chmod -R u+w "$WORK" 2>/dev/null || true; rm -rf "$WORK"' EXIT
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

OG=${OG:-${REPO}/bin/og}
export OG
# Without og the test is skipped with a note; with OG_REQUIRED set (the og
# leg of guard.yml), the skip is a failure.
if ! "$OG" cache --help > /dev/null 2>&1; then
  if [ -n "${OG_REQUIRED:-}" ]; then echo "FAIL: og with og cache is not built (OG, or bin/og: scripts/setup.sh --og)"; exit 1; fi
  echo "skip: og with og cache is not built for this machine (scripts/setup.sh --og)"
  exit 0
fi
export OG_CACHE_DIR="${WORK}/cache"
export CACHE_LIB="${REPO}/scripts/lib/cache.sh"

STEP="${WORK}/step.sh"
cat > "$STEP" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
og_bin() { printf '%s' "$OG"; }
# shellcheck source=/dev/null
. "$CACHE_LIB"
CACHE_RECIPE=${RECIPE:-1}
OUT="${GENOME_DIR}/S1/out.txt"
cache_step 99
cache_param mode "${MODE:-a}"
cache_in reads "${GENOME_DIR}/S1/reads.txt"
cache_res_opt panel "${GENOME_DIR}/panel.txt"
cache_out result "$OUT"
if cache_hit 2>/dev/null; then echo SKIP; exit 0; fi
if [ -s "$OUT" ] && [ "${OLD_CHECK_SKIPS:-no}" = yes ] && cache_adopt 2>/dev/null; then echo ADOPTED; exit 0; fi
echo RUN
{ cat "${GENOME_DIR}/S1/reads.txt"; date +%s.%N; } > "$OUT"
cache_seal
EOF

# expect WHAT WANT [VAR=VALUE...]: the step prints WANT.
expect() {
  local what=$1 want=$2 got
  shift 2
  got=$(env "$@" bash "$STEP") || { fail "${what}: the step failed"; return; }
  if [ "$got" = "$want" ]; then pass "${what}: ${want}"; else fail "${what}: wanted ${want}, got ${got}"; fi
}

G="${WORK}/g"
mkdir -p "${G}/S1"
printf 'ACGT\n' > "${G}/S1/reads.txt"
export GENOME_DIR=$G

expect "first run" RUN
expect "second run" SKIP
expect "another setting" RUN MODE=b
expect "back to the first setting" RUN
printf 'panel\n' > "${G}/panel.txt"
expect "a panel where there was none" RUN
expect "the panel unchanged" SKIP
expect "CACHE_RECIPE raised" RUN RECIPE=2
expect "CACHE_RECIPE back" RUN

cp "${G}/S1/reads.txt" "${WORK}/copy" && rm "${G}/S1/reads.txt" && mv "${WORK}/copy" "${G}/S1/reads.txt"
expect "a byte-identical copy of the input" SKIP

# Same size, same mtime, other bytes, after the memo has settled on the old ones.
touch -t 202001010000 "${G}/S1/reads.txt"
sleep 2.2
expect "a new time alone (no new content)" SKIP
expect "the same, again (memoised now)" SKIP
printf 'TGCA\n' > "${G}/S1/reads.txt"
touch -t 202001010000 "${G}/S1/reads.txt"
expect "a same-size, same-mtime edit" RUN

mv "$G" "${WORK}/moved"
G="${WORK}/moved"
expect "GENOME_DIR moved" SKIP GENOME_DIR="$G"

if [ "$(id -u)" -eq 0 ]; then
  # root writes through a read-only mode; the Rust test plants an unwritable cache folder instead.
  echo "skip: a read-only GENOME_DIR (root ignores the mode)"
else
  chmod -R a-w "$G"
  before=$(ls -AlR "$G")
  expect "GENOME_DIR read-only, no OG_CACHE_DIR" SKIP GENOME_DIR="$G" OG_CACHE_DIR= XDG_CACHE_HOME="${WORK}/xdg"
  after=$(ls -AlR "$G")
  chmod -R u+w "$G"
  if [ "$after" = "$before" ]; then pass "a skip wrote nothing in GENOME_DIR"; else fail "a skip changed GENOME_DIR"; fi
fi

# Results from before receipts existed.
A="${WORK}/adopt"
mkdir -p "${A}/S1"
printf 'ACGT\n' > "${A}/S1/reads.txt"
printf 'made before the upgrade\n' > "${A}/S1/out.txt"
expect "an old output the old check skips" ADOPTED GENOME_DIR="$A" OLD_CHECK_SKIPS=yes
expect "the adopted output, again" SKIP GENOME_DIR="$A" OLD_CHECK_SKIPS=yes
if [ "$(cat "${A}/S1/out.txt")" = 'made before the upgrade' ]; then pass "adoption kept the old output"; else fail "adoption rewrote the output"; fi
printf 'TTTT\n' > "${A}/S1/reads.txt"
expect "a changed input after adoption" RUN GENOME_DIR="$A" OLD_CHECK_SKIPS=yes

# A required input made before receipts existed: the upgrade snapshot
# vouches for it while the sample's alignment is unchanged, and refuses it
# once the alignment changed.
CONSUMER="${WORK}/consumer.sh"
cat > "$CONSUMER" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
og_bin() { printf '%s' "$OG"; }
# shellcheck source=/dev/null
. "$CACHE_LIB"
CACHE_RECIPE=1
cache_step 98
cache_in alignment "${GENOME_DIR}/S1/a.bam"
cache_require result "${GENOME_DIR}/S1/out.txt" "scripts/99-step.sh S1"
cache_out report "${GENOME_DIR}/S1/report.txt"
cache_hit || true
echo REACHED
EOF
R="${WORK}/req"
mkdir -p "${R}/S1"
printf 'bam A\n' > "${R}/S1/a.bam"
printf 'made before the upgrade\n' > "${R}/S1/out.txt"
if [ "$(GENOME_DIR=$R bash "$CONSUMER" 2>/dev/null)" = REACHED ]; then
  pass "a prerequisite from before receipts passes while its sample's alignment is unchanged"
else
  fail "a prerequisite from before receipts was refused with nothing changed"
fi
printf 'bam B\n' > "${R}/S1/a.bam"
rc=0
msg=$(GENOME_DIR=$R bash "$CONSUMER" 2>&1) || rc=$?
if [ "$rc" -eq 2 ] && grep -q 'S1/out.txt' <<< "$msg" && grep -q 'Run scripts/99-step.sh S1 again' <<< "$msg" \
   && ! grep -q 'REACHED' <<< "$msg"; then
  pass "after the alignment changed it stops with exit 2 and the step to run"
else
  fail "a prerequisite from before receipts with a new alignment: exit ${rc}: ${msg}"
fi

# common.sh sources cache.sh; cache.sh parses under the oldest bash scripts must.
if (GENOME_DIR="${WORK}/moved" . "${REPO}/scripts/lib/common.sh" && type cache_hit > /dev/null); then
  pass "common.sh sources cache.sh"
else
  fail "common.sh does not give cache_hit"
fi
if [ -x /bin/bash ] && /bin/bash -n "${REPO}/scripts/lib/cache.sh"; then pass "cache.sh parses under /bin/bash"; else fail "cache.sh does not parse under /bin/bash"; fi

if [ "$FAILS" -gt 0 ]; then echo "${FAILS} case(s) failed"; exit 1; fi
echo "All cache.sh cases passed."
