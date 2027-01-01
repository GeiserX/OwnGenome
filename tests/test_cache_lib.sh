#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# scripts/lib/cache.sh as step 06 uses it for its normalised ClinVar
# (docs/design/cache-keys.md). A small step reads one resource with one
# image and writes one output with a timestamp in it, so a rerun is
# visible; a table beside a copy of cache.sh declares its run, as
# assets/cache_inputs.tsv does step 06's. Each case runs it:
#
# - a second run skips; another image, a raised CACHE_RECIPE and a
#   same-size, same-mtime edit of the resource each run it again, a new time
#   alone does not;
# - a byte-identical copy of the resource, a moved GENOME_DIR and a
#   read-only GENOME_DIR each skip, and the read-only skip writes nothing
#   there;
# - a step that sets no CACHE_RECIPE, or names an image after cache_hit, stops
#   with exit 2;
# - a resource replaced while the tool runs stops the seal with exit 2, and
#   the next run runs again;
# - a resource replaced between cache_step and cache_hit, or between two
#   cache_hit calls (step 06 checks again under its lock), stops the step
#   with exit 2 before the tool runs, and one replaced after the seal stops
#   cache_unchanged before the step writes a result it does not seal;
# - a run the table lacks, or a required path whose variable is empty,
#   stops the step with exit 2 before og runs;
# - cache_has answers what the token saw of an optional resource and of the
#   index beside the input: an empty variable is declared absent, a file
#   that appears after cache_step stays absent for the step and stops
#   cache_hit with exit 2, and a role the run does not declare stops the
#   step;
# - a variable the run declares is unset until cache_step sets it: a read
#   planted before cache_step aborts the step under set -u, also when the
#   environment held a value, and a step without set -u stops at cache_step
#   with exit 2;
# - the tool writes into a staging folder (the output variable names it
#   there), cache_seal publishes from it and removes it, a hit leaves none,
#   and a run that writes no required output withdraws the old one and its
#   receipt and stops with exit 2;
# - a run keeps its notes in a private folder (mode 700) of its own and removes
#   it at the end, also when it fails; a killed run's folder is removed by the
#   next run and never read, and with no folder to write in the step runs as
#   before;
# - a step with settings and its check from before receipts: another setting
#   runs it, one named after the answer is refused, a missing required file is
#   named; an old output that fits stays without a receipt where og keeps no
#   memo and is adopted where it does, and is never called verified; a changed
#   input or output and a damaged receipt run it whatever that check says;
# - a step in two parts configures a workspace, goes on in it, and stops when it
#   changed since its receipt; an empty file is told from one with content; and
#   og's version counts where og makes the output; and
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
export OG_CACHE_DIR="${WORK}/cache" TMPDIR="${WORK}/tmp"
mkdir "$TMPDIR"
# cache.sh reads the table two folders above it.
mkdir -p "${WORK}/root/scripts/lib" "${WORK}/root/assets"
cp "${REPO}/scripts/lib/cache.sh" "${WORK}/root/scripts/lib/cache.sh"
# shellcheck disable=SC2016  # the paths in the table are literal
printf 'step\trun\tkind\trole\tpath\n99\ttool\tres\treads\t$READS\n99\ttool\tout\tresult\t$OUT\n%s\n%s\n%s\n' \
  '99	opt	in	reads	$READS' '99	opt	res-opt	panel	${PANEL}.bed' '99	opt	out	result	$OUT
99	bam	in	alignment	$READS
99	bam	res	table	$PANEL
99	bam	out	result	$OUT
99	configure	res	table	$PANEL
99	configure	res-opt	list	$LIST
99	call	res	table	$PANEL
99	call	res-opt	list	$LIST
99	configure	out	workflow	$FLOW
99	call	out	calls	$OUT
99	call	out	calls_index	${OUT}.idx' \
  > "${WORK}/root/assets/cache_inputs.tsv"
export CACHE_LIB="${WORK}/root/scripts/lib/cache.sh"
# The lock's functions, which say whose a staging folder is. A step has them from
# common.sh.
awk '
  BEGIN { print "LOCK_HOST=" }
  /^(lock_host|lock_place|lock_stale|lock_sign|lock_owner|lock_empty|lock_unreadable|older_than_a_minute|process_start|process_runs|process_reused)\(\) \{/ { on = 1; n++ }
  on { print }
  /^}/ || /^[a-z_]+\(\) \{.*}$/ { on = 0 }
  END { exit n != 11 }
' "${REPO}/scripts/lib/common.sh" >> "$CACHE_LIB" || { echo "FAIL: common.sh does not have the eleven lock functions cache.sh needs"; exit 1; }

# The step's name starts with its number, as every step's does: cache.sh
# unsets the variables of step 99's rows when it is sourced.
STEP="${WORK}/99-step.sh"
cat > "$STEP" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
og_bin() { printf '%s' "$OG"; }
# As common.sh: the step's temporary folders go when it ends.
input_validation_dirs=()
[ -n "${NO_TRAP:-}" ] || trap 'for d in ${input_validation_dirs[@]+"${input_validation_dirs[@]}"}; do rm -rf "$d"; done' EXIT
[ -z "${OWN_TRAP:-}" ] || trap 'echo "own trap"; cache_end' EXIT
# shellcheck source=/dev/null
. "$CACHE_LIB"
# A run on another computer that shares GENOME_DIR.
[ -z "${ELSEWHERE:-}" ] || lock_host() { echo "other-boot pid:[1] 0123456789ab other-computer"; }
[ "${NO_RECIPE:-}" = yes ] || CACHE_RECIPE=${RECIPE:-1}
cache_at OUT "${GENOME_DIR}/S1/out.txt"
cache_at READS "${EMPTY_READS-"${GENOME_DIR}/S1/reads.txt"}"
# A read of a declared variable before cache_step: set -u stops the step.
[ -z "${PRE_TOKEN_READ:-}" ] || echo "early read: ${READS}"
[ -z "${NO_SET_U:-}" ] || set +u
cache_step 99 "${RUN:-tool}"
cache_image "${IMAGE:-example/tool:1@sha256:00}"
[ -z "${REPLACE_AFTER_STEP:-}" ] || printf '%s\n' "$REPLACE_AFTER_STEP" > "$READS"
if cache_hit 2> >(grep -v '^og cache: run:' >&2); then echo SKIP; exit 0; fi
[ -z "${REPLACE_BEFORE_RECHECK:-}" ] || printf '%s\n' "$REPLACE_BEFORE_RECHECK" > "${GENOME_DIR}/S1/reads.txt"
# The check again, as step 06 makes it under its lock; its stop message shows.
if cache_hit 2> >(grep -v '^og cache: run:' >&2); then echo SKIP; exit 0; fi
echo RUN
if [ -n "${SHOW_NOTES:-}" ]; then ls -ld "${TMPDIR}"/owngenome-notes.* | cut -c1-10; ls "${TMPDIR}"/owngenome-notes.*/ | grep -vcx 'host\|start\|pid'; fi
[ -z "${KILL:-}" ] || kill -9 "$$"
if [ -n "${STOP_HALF:-}" ]; then
  echo half > "$OUT"
  # The next run gets this one's process ID, as a run in another container can.
  [ "$STOP_HALF" != same-pid ] || STOP_HALF='' ELSEWHERE='' exec bash "$0"
  kill -9 "$$"
fi
[ -z "${LATE_IMAGE:-}" ] || cache_image "$LATE_IMAGE"
case "$OUT" in
  "${GENOME_DIR}/S1/.owngenome-stage-99-${RUN:-tool}-"*/out.txt) [ -d "$(dirname "$OUT")" ] || echo "no staging folder" >&2 ;;
  *) echo "OUT is not in the staging folder: ${OUT}" >&2 ;;
esac
[ "$READS" = "${GENOME_DIR}/S1/reads.txt" ] || echo "READS is not its file: ${READS}" >&2
[ -n "${WRITE_NOTHING:-}" ] || { cat "${GENOME_DIR}/S1/reads.txt"; date +%s.%N; } > "$OUT"
[ -z "${REPLACE_DURING:-}" ] || printf '%s\n' "$REPLACE_DURING" > "${GENOME_DIR}/S1/reads.txt"
if [ -n "${SWAP_STAGE:-}" ]; then
  mv "$(dirname "$OUT")" "$SWAP_STAGE"
  mkdir "$(dirname "$OUT")"
  if [ "${MARKER_MODE:-}" = copied ]; then
    cp "$SWAP_STAGE/.owngenome-stage-id" "$(dirname "$OUT")/.owngenome-stage-id"
  fi
  printf 'leftover\n' > "$OUT"
fi
cache_seal
[ -z "${REPLACE_AFTER_SEAL:-}" ] || printf '%s\n' "$REPLACE_AFTER_SEAL" > "${GENOME_DIR}/S1/reads.txt"
cache_unchanged
cp "$OUT" "${GENOME_DIR}/S1/unsealed.txt"
EOF

# The run with an optional panel: it prints what cache_has says of the panel
# and of the input's index, then checks.
OPT="${WORK}/99-opt.sh"
cat > "$OPT" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
og_bin() { printf '%s' "$OG"; }
# shellcheck source=/dev/null
. "$CACHE_LIB"
CACHE_RECIPE=1
cache_at OUT "${GENOME_DIR}/S1/opt.txt"
input_validation_dirs=()
trap 'for d in ${input_validation_dirs[@]+"${input_validation_dirs[@]}"}; do rm -rf "$d"; done' EXIT
cache_at READS "${GENOME_DIR}/S1/reads.txt"
cache_at PANEL "${EMPTY_PANEL-"${GENOME_DIR}/panel"}"
cache_step 99 opt
[ -z "${PLANT_AFTER_STEP:-}" ] || printf 'chr1\t0\t9\n' > "${GENOME_DIR}/panel.bed"
if cache_has res/panel; then printf 'panel '; else printf 'no-panel '; fi
if cache_has 'reads#.tbi'; then echo index; else echo no-index; fi
[ -z "${ASK:-}" ] || cache_has "$ASK"
cache_hit 2> >(grep -v '^og cache: ' >&2) || [ "$?" -eq 1 ]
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
expect "another image" RUN IMAGE=example/tool:2@sha256:11
expect "back to the first image" RUN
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
  # An interrupted writer left a staging folder. Sweeping it must wait
  # until the parent is writable again, even when this run is a hit.
  stale="${G}/S1/.owngenome-stage-99-tool-999999.0"
  mkdir -p "$stale" "${stale}.run"
  printf 'unpublished\n' > "$stale/out.txt"
  printf '999999\n' > "${stale}.run/pid"
  chmod -R a-w "$G"
  before=$(ls -AlR "$G")
  expect "GENOME_DIR read-only, no OG_CACHE_DIR" SKIP GENOME_DIR="$G" OG_CACHE_DIR= XDG_CACHE_HOME="${WORK}/xdg"
  after=$(ls -AlR "$G")
  chmod -R u+w "$G"
  grep -qx unpublished "$stale/out.txt" || fail "a read-only hit touched an abandoned output"
  if [ "$after" = "$before" ]; then pass "a skip wrote nothing in GENOME_DIR"; else fail "a skip changed GENOME_DIR"; fi
fi

# A resource replaced while the tool runs: the seal refuses, and the output
# it left is not taken as current.
rc=0
msg=$(GENOME_DIR="$G" RECIPE=3 REPLACE_DURING=GGGG bash "$STEP" 2>&1) || rc=$?
if [ "$rc" -eq 2 ] && grep -q 'changed while the step ran' <<< "$msg"; then
  pass "a resource replaced while the tool ran stops the seal with exit 2"
else
  fail "a resource replaced while the tool ran: exit ${rc}: ${msg}"
fi
expect "the run after it" RUN GENOME_DIR="$G" RECIPE=3

# The same between two checks, and after the seal: the step stops before the
# tool, and before a result it does not seal.
# expect_stop WHAT VAR=VALUE: the step exits 2, says an input changed, and
# writes no unsealed result.
expect_stop() {
  local rc=0 msg
  rm -f "${G}/S1/unsealed.txt"
  msg=$(env GENOME_DIR="$G" RECIPE=4 "$2" bash "$STEP" 2>&1) || rc=$?
  if [ "$rc" -eq 2 ] && grep -q 'changed while it ran' <<< "$msg" && [ ! -e "${G}/S1/unsealed.txt" ] \
    && ! grep -q '^RUN$' <<< "$msg"; then
    pass "$1 stops the step with exit 2"
  else
    fail "$1: exit ${rc}, unsealed result $([ -e "${G}/S1/unsealed.txt" ] && echo written || echo absent): ${msg}"
  fi
}
expect_stop "a resource replaced between two checks" REPLACE_BEFORE_RECHECK=CCCC
expect_stop "a resource replaced between cache_step and cache_hit" REPLACE_AFTER_STEP=TTTT
rc=0
msg=$(GENOME_DIR="$G" RECIPE=5 REPLACE_AFTER_SEAL=AAAA bash "$STEP" 2>&1) || rc=$?
if [ "$rc" -eq 2 ] && grep -q 'changed while it ran' <<< "$msg" && [ ! -e "${G}/S1/unsealed.txt" ]; then
  pass "a resource replaced after the seal stops cache_unchanged with exit 2"
else
  fail "a resource replaced after the seal: exit ${rc}, unsealed result $([ -e "${G}/S1/unsealed.txt" ] && echo written || echo absent): ${msg}"
fi
expect "the run after them" RUN GENOME_DIR="$G" RECIPE=5
if [ -e "${G}/S1/unsealed.txt" ]; then pass "a clean run writes its unsealed result"; else fail "a clean run wrote no unsealed result"; fi

# A run the table lacks, and a required path whose variable is empty.
for c in "RUN=other:names no run of assets/cache_inputs.tsv" "EMPTY_READS=:which is empty"; do
  rc=0
  msg=$(env GENOME_DIR="$G" "${c%%:*}" bash "$STEP" 2>&1) || rc=$?
  if [ "$rc" -eq 2 ] && grep -q "${c#*:}" <<< "$msg"; then
    pass "${c%%:*} stops the step with exit 2"
  else
    fail "${c%%:*}: exit ${rc}: ${msg}"
  fi
done

# cache_has: what the token saw, never the disk after it.
expect_opt() {
  local what=$1 want=$2 got rc=0
  shift 2
  got=$(env GENOME_DIR="$G" "$@" bash "$OPT" 2>&1) || rc=$?
  if [ "$rc" -eq 0 ] && [ "$got" = "$want" ]; then pass "${what}: ${want}"; else fail "${what}: wanted ${want}, got ${got} (exit ${rc})"; fi
}
rm -f "${G}/panel.bed" "${G}/S1/reads.txt.tbi"
expect_opt "no panel and no index" "no-panel no-index"
expect_opt "an empty panel variable is declared absent" "no-panel no-index" EMPTY_PANEL=
printf 'chr1\t0\t9\n' > "${G}/panel.bed"
printf 'index\n' > "${G}/S1/reads.txt.tbi"
expect_opt "a panel and an index" "panel index"
rm -f "${G}/panel.bed"
rc=0
msg=$(GENOME_DIR="$G" PLANT_AFTER_STEP=yes bash "$OPT" 2>&1) || rc=$?
if [ "$rc" -eq 2 ] && grep -q '^no-panel index$' <<< "$msg" && grep -q 'changed while it ran' <<< "$msg"; then
  pass "a panel planted after cache_step stays absent and stops cache_hit with exit 2"
else
  fail "a panel planted after cache_step: exit ${rc}: ${msg}"
fi
rm -f "${G}/panel.bed" "${G}/S1/reads.txt.tbi"
rc=0
msg=$(GENOME_DIR="$G" ASK=res/other bash "$OPT" 2>&1) || rc=$?
if [ "$rc" -eq 2 ] && grep -q 'calls cache_has res/other, which step 99 does not declare' <<< "$msg"; then
  pass "cache_has of a role the run does not declare stops the step with exit 2"
else
  fail "cache_has of an undeclared role: exit ${rc}: ${msg}"
fi

# A declared variable read before cache_step: the plant aborts the step under
# set -u, with a value in the environment too; without the plant the same
# step runs.
for env in "" "READS=${G}/elsewhere.txt"; do
  rc=0
  msg=$(env GENOME_DIR="$G" RECIPE=6 PRE_TOKEN_READ=yes ${env:+"$env"} bash "$STEP" 2>&1) || rc=$?
  if [ "$rc" -ne 0 ] && grep -q 'READS: unbound variable' <<< "$msg" && ! grep -q 'early read' <<< "$msg"; then
    pass "a read before cache_step aborts the step${env:+ (with ${env%%=*} in the environment)}"
  else
    fail "a read before cache_step${env:+ with ${env%%=*} set}: exit ${rc}: ${msg}"
  fi
done
expect "the same step without the planted read" RUN GENOME_DIR="$G" RECIPE=6
rc=0
msg=$(GENOME_DIR="$G" RECIPE=6 NO_SET_U=yes bash "$STEP" 2>&1) || rc=$?
if [ "$rc" -eq 2 ] && grep -q 'runs without set -u' <<< "$msg"; then
  pass "a step without set -u stops at cache_step with exit 2"
else
  fail "a step without set -u: exit ${rc}: ${msg}"
fi

# Staging: the run above published its output and left no staging folder,
# and neither does a hit; one a killed run left behind is swept.
staged() { (cd "${G}/S1" && find . -name '.owngenome-stage-99-tool-*' | sort | tr '\n' ' '); }
rc=0
GENOME_DIR="$G" RECIPE=61 STOP_HALF=yes bash "$STEP" > /dev/null 2>&1 || rc=$?
if [ "$rc" -ne 137 ] || ! grep -qx half "${G}/S1"/.owngenome-stage-99-tool-*/out.txt; then
  fail "the killed run left no staging folder (the control): exit ${rc}"
fi
expect "a hit after it" SKIP GENOME_DIR="$G" RECIPE=6
if [ -n "$(staged)" ]; then
  fail "a staging folder was left: $(staged)"
else
  pass "no staging folder is left after a seal or a hit, and a killed run's is swept"
fi
# A run on another computer, or in another container: nothing here shows whether
# it still runs, so its folder stays with what it wrote, whether this run's
# process ID is another one or the same. This run does not write there either.
recipe=64
for how in yes same-pid; do
  rc=0 recipe=$((recipe + 1))
  got=$(GENOME_DIR="$G" RECIPE="$recipe" ELSEWHERE=yes STOP_HALF="$how" bash "$STEP" 2>&1) || rc=$?
  if [ "$how" = yes ]; then
    [ "$rc" -eq 137 ] || fail "the run elsewhere was not killed: exit ${rc}: ${got}"
    expect "a run beside one elsewhere" RUN GENOME_DIR="$G" RECIPE="$recipe"
  elif [ "$rc" -ne 0 ] || [ "$got" != $'RUN\nRUN' ]; then
    fail "a run with the process ID of one elsewhere: exit ${rc}: ${got}"
  fi
  left=$(cat "${G}/S1"/.owngenome-stage-99-tool-*/out.txt 2>&1) || true
  if [ "$left" = half ] && ! grep -qx half "${G}/S1/out.txt"; then
    pass "the staging folder of a run elsewhere stays as it was (${how})"
  else
    fail "the staging folder of a run elsewhere (${how}) holds: ${left}"
  fi
  if [ -f "$(echo "$TMPDIR"/owngenome-notes.*/pid)" ]; then
    pass "its notes stay too, and only its own (${how})"
  else
    fail "beside a run elsewhere (${how}) TMPDIR holds: $(ls -A "$TMPDIR")"
  fi
  rm -rf "${G}/S1"/.owngenome-stage-99-tool-* "$TMPDIR"/owngenome-notes.*
done
# setup.sh takes the copy away and leaves its receipt: the receipt says nothing of
# a file that is gone.
expect "a run before the output goes" RUN GENOME_DIR="$G" RECIPE=63
rm -f "${G}/S1/out.txt"
[ -f "${G}/S1/out.txt.ogkey" ] || fail "no receipt is left (the control)"
expect "a receipt without its output" RUN GENOME_DIR="$G" RECIPE=63
expect "the hit after it" SKIP GENOME_DIR="$G" RECIPE=63
expect "the recipe of the cases below" RUN GENOME_DIR="$G" RECIPE=6
# A run that writes no required output: the old output and its receipt are
# withdrawn, and the step stops with exit 2.
rc=0
msg=$(GENOME_DIR="$G" RECIPE=7 WRITE_NOTHING=yes bash "$STEP" 2>&1) || rc=$?
if [ "$rc" -eq 2 ] && grep -q 'wrote no' <<< "$msg" && [ ! -e "${G}/S1/out.txt" ] \
  && [ ! -e "${G}/S1/out.txt.ogkey" ] && ! grep -q 'is not' <<< "$msg"; then
  pass "a run that writes no required output withdraws the old one and stops with exit 2"
else
  fail "a run that writes no output: exit ${rc}, out $([ -e "${G}/S1/out.txt" ] && echo kept || echo gone): ${msg}"
fi
expect "the run after it" RUN GENOME_DIR="$G" RECIPE=7

# Swapping the folder after the tool writes must leave the previous
# publication and its receipt intact, including through the real CLI.
cp "${G}/S1/out.txt" "${WORK}/before"
cp "${G}/S1/out.txt.ogkey" "${WORK}/before.ogkey"
# A copied marker reaches the directory proof comparison. A missing one
# is refused earlier, before that comparison can run.
for mode in missing copied; do
  rc=0
  msg=$(GENOME_DIR="$G" RECIPE=8 MARKER_MODE="$mode" SWAP_STAGE="${WORK}/saved-$mode" bash "$STEP" 2>&1) || rc=$?
  if [ "$rc" -eq 2 ] && [ -f "${WORK}/saved-$mode/out.txt" ] \
    && grep -Fxq 'ERROR: a fresh seal needs staging prepared by the token. Run the step again.' <<< "$msg" \
    && cmp -s "${WORK}/before" "${G}/S1/out.txt" && cmp -s "${WORK}/before.ogkey" "${G}/S1/out.txt.ogkey"; then
    pass "substituted staging ($mode marker) preserves the previous output and receipt"
  else
    fail "a substituted stage ($mode marker) was accepted or disturbed the previous publication"
  fi
done
expect "the previous publication still hits" SKIP GENOME_DIR="$G" RECIPE=7

# The run's notes: every run above removed its own, failed ones too.
if [ -z "$(ls -A "$TMPDIR")" ]; then pass "no run left its notes"; else fail "left in TMPDIR: $(ls -A "$TMPDIR")"; fi
# A step without an EXIT trap, as most steps are: cache.sh sets one. A step's own
# trap stays, and calls cache_end.
for how in NO_TRAP OWN_TRAP; do
  run=RUN skip=SKIP
  [ "$how" = NO_TRAP ] || { run+=$'\nown trap'; skip+=$'\nown trap'; }
  RECIPE=8${#how}
  expect "a step with ${how}, which runs" "$run" GENOME_DIR="$G" RECIPE="$RECIPE" "$how=yes"
  [ -z "$(ls -A "$TMPDIR")" ] || fail "a step with ${how} left its notes after a run"
  expect "a step with ${how}, which skips" "$skip" GENOME_DIR="$G" RECIPE="$RECIPE" "$how=yes"
  [ -z "$(ls -A "$TMPDIR")" ] || fail "a step with ${how} left its notes after a skip"
  if GENOME_DIR="$G" RECIPE="$RECIPE" WRITE_NOTHING=yes IMAGE=example/other:1 env "$how=yes" bash "$STEP" > /dev/null 2>&1; then fail "a step with ${how} that writes nothing did not fail"; fi
  [ -z "$(ls -A "$TMPDIR")" ] || fail "a step with ${how} left its notes after a failure"
done
touch -t 202001010000 "${G}/S1/reads.txt"
sleep 2.2
got=$(GENOME_DIR="$G" OG_CACHE_MEMO=off RECIPE=9 SHOW_NOTES=yes bash "$STEP")
if [ "$got" = $'RUN\ndrwx------\n1' ]; then pass "a run keeps one note, of its input, in a folder only its user can read"; else fail "the run's notes: ${got}"; fi
rc=0
GENOME_DIR="$G" OG_CACHE_MEMO=off RECIPE=10 KILL=yes bash "$STEP" > /dev/null 2>&1 || rc=$?
left=$(ls -A "$TMPDIR")
if [ "$rc" -eq 137 ] && [ -n "$left" ]; then pass "a killed run leaves its notes (the control)"; else fail "the killed run: exit ${rc}, left '${left}'"; fi
got=$(GENOME_DIR="$G" OG_CACHE_MEMO=off RECIPE=10 SHOW_NOTES=yes bash "$STEP")
if [ "$got" = $'RUN\ndrwx------\n1' ] && [ -z "$(ls -A "$TMPDIR")" ]; then
  pass "the next run removes a killed run's notes and keeps its own"
else
  fail "the run after a killed one: ${got}, left $(ls -A "$TMPDIR")"
fi
expect "a TMPDIR that is not there" SKIP GENOME_DIR="$G" RECIPE=10 TMPDIR="${WORK}/no-such-folder"
# A notes folder that cannot be signed, as on a full disk: a folder in the place of
# one of the signature's files makes that write fail. The notes only save time, so
# the step runs without them (og gets no --notes) and leaves no folder.
mkdir "${WORK}/unsignable"
cat > "${WORK}/unsignable/mktemp" <<EOF
#!/usr/bin/env bash
d=\$("$(command -v mktemp)" "\$@") || exit
case "\$d" in */owngenome-notes.*) mkdir "\$d/\$BLOCK"; echo "\$BLOCK" >> "${WORK}/blocked" ;; esac
printf '%s\n' "\$d"
EOF
cat > "${WORK}/unsignable/og" <<EOF
#!/usr/bin/env bash
case " \$* " in *" --notes "*) echo notes ;; *) echo none ;; esac >> "${WORK}/asked"
exec "${OG}" "\$@"
EOF
chmod +x "${WORK}/unsignable/mktemp" "${WORK}/unsignable/og"
GENOME_DIR="$G" OG="${WORK}/unsignable/og" RECIPE=10 bash "$STEP" > /dev/null 2>&1 || true
grep -qx notes "${WORK}/asked" || fail "a run that can sign its notes gave og none (the control)"
recipe=10
for block in pid host start; do
  rc=0 recipe=$((recipe + 1))
  : > "${WORK}/blocked"
  : > "${WORK}/asked"
  got=$(GENOME_DIR="$G" OG_CACHE_MEMO=off RECIPE="$recipe" BLOCK="$block" OG="${WORK}/unsignable/og" PATH="${WORK}/unsignable:${PATH}" bash "$STEP" 2>&1) || rc=$?
  [ "$(cat "${WORK}/blocked")" = "$block" ] || fail "the ${block} of the notes was not blocked, so this case proves nothing"
  if [ "$rc" -eq 0 ] && [ "$got" = RUN ] && [ "$(head -n 1 "${G}/S1/out.txt")" = "$(cat "${G}/S1/reads.txt")" ] && [ -z "$(ls -A "$TMPDIR")" ] \
    && [ "$(sort -u "${WORK}/asked")" = none ]; then
    pass "a run whose notes cannot be signed (${block}) goes on without them"
  else
    fail "a run whose notes cannot be signed (${block}): exit ${rc}: ${got}, og got $(sort -u "${WORK}/asked" | paste -sd' ' -), left $(ls -A "$TMPDIR")"
  fi
  rm -rf "$TMPDIR"/owngenome-notes.*
  expect "the hit after it" SKIP GENOME_DIR="$G" RECIPE="$recipe"
done

# An image named after cache_hit would be in the receipt but not in the answer.
rc=0
msg=$(GENOME_DIR="$G" RECIPE=8 LATE_IMAGE=example/tool:2@sha256:11 bash "$STEP" 2>&1) || rc=$?
if [ "$rc" -eq 2 ] && grep -q 'calls cache_image after cache_hit' <<< "$msg"; then
  pass "an image named after cache_hit stops the step with exit 2"
else
  fail "an image named after cache_hit: exit ${rc}: ${msg}"
fi

# A step that sets no CACHE_RECIPE cannot declare a run.
rc=0
msg=$(NO_RECIPE=yes bash "$STEP" 2>&1) || rc=$?
if [ "$rc" -eq 2 ] && grep -q 'sets no CACHE_RECIPE' <<< "$msg"; then
  pass "a step without CACHE_RECIPE stops with exit 2"
else
  fail "a step without CACHE_RECIPE: exit ${rc}: ${msg}"
fi

# An old output that read a file OwnGenome ships, the same as in 1.0: og answers
# unknown (exit 3), and cache_verified says no before and after that answer.
cat > "${WORK}/99-shipped.sh" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
og_bin() { printf '%s' "$OG"; }
input_validation_dirs=()
trap 'for d in ${input_validation_dirs[@]+"${input_validation_dirs[@]}"}; do rm -rf "$d"; done' EXIT
# shellcheck source=/dev/null
. "$CACHE_LIB"
CACHE_RECIPE=1
_CACHE_NOSTAGE=yes
cache_at OUT "${GENOME_DIR}/S1/opt.txt"
cache_at READS "${GENOME_DIR}/S1/reads.txt"
cache_at PANEL "${PGP_ROOT}/assets/panel"
verified() { if cache_verified 99 opt 2> /dev/null; then echo verified; else echo no; fi; }
verified
cache_step 99 opt
rc=0; _cache_og seal --token "$CACHE_TOKEN" --adopted 2> /dev/null || rc=$?
echo "$rc"
verified
[ -n "${RUN_IT:-}" ] || exit 0
_CACHE_NOSTAGE=
cache_step 99 opt
cache_hit 2> /dev/null || { echo new > "$OUT"; cache_seal; }
verified
EOF
shipped() {  # shipped DESC WANT PANEL [VAR=VALUE]: the answers for an old output with PANEL as the shipped file
  local g="${WORK}/shipped" got
  rm -rf "${WORK}/shipped" && mkdir -p "$g/S1"
  echo ACGT > "$g/S1/reads.txt"
  echo old > "$g/S1/opt.txt"
  printf '%s\n' "$3" > "${WORK}/root/assets/panel.bed"
  got=$(env GENOME_DIR="$g" PGP_ROOT="${WORK}/root" "${@:4}" bash "${WORK}/99-shipped.sh" 2>&1 | paste -sd' ' -) || true
  if [ "$got" = "$2" ]; then pass "$1: ${got}"; else fail "$1: ${got}, not ${2}"; fi
}
echo 'of 1.0' > "${WORK}/root/assets/panel.bed"
printf 'asset\tsha256\treleases\npanel.bed\t%s\tv1.0.0\n' "$("$OG" cache digest "${WORK}/root/assets/panel.bed" | cut -f 1)" > "${WORK}/root/assets/released_assets.tsv"
shipped "an old output with a shipped file of 1.0 is unknown, never verified" 'no 3 no' 'of 1.0'
shipped "an old output with a shipped file of this release must run" 'no 1 no' 'of today'
shipped "the same output, sealed by a run, is verified" 'no 3 no verified' 'of 1.0' RUN_IT=1

# A step whose skip may rest on the BAM's mark, where og keeps no memo.
cat > "${WORK}/99-bam.sh" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
og_bin() { printf '%s' "$OG"; }
input_validation_dirs=()
trap 'for d in ${input_validation_dirs[@]+"${input_validation_dirs[@]}"}; do rm -rf "$d"; done' EXIT
# shellcheck source=/dev/null
. "$CACHE_LIB"
CACHE_RECIPE=${RECIPE:-1}
cache_at OUT "${GENOME_DIR}/S1/bam.txt"
cache_at READS "${GENOME_DIR}/S1/a.bam"
cache_at PANEL "${GENOME_DIR}/table"
[ -n "${NO_MARK:-}" ] || CACHE_MARK=alignment
if [ -n "${VERIFY:-}" ]; then
  if cache_verified 99 bam 2> /dev/null; then echo verified; else echo no; fi
  exit 0
fi
cache_step 99 bam
[ -z "${REPLACE_TABLE:-}" ] || echo "$REPLACE_TABLE" > "${GENOME_DIR}/table"
if cache_hit 2> "${GENOME_DIR}/why"; then
  echo "SKIP $(basename "$(dirname "$OUT")")"
  [ -z "${THEN_UNCHANGED:-}" ] || cache_unchanged
  exit 0
fi
echo made > "$OUT"
cache_seal
echo RUN
EOF
B="${WORK}/bam"
mkdir -p "$B/S1"
{ head -c 1500000 /dev/zero; echo middle; head -c 1500000 /dev/zero; } > "$B/S1/a.bam"
echo table > "$B/table"
# Counts, on Linux, how often each og call reads the BAM whole. PLANT_AT is the
# og call, by its number, during which the table is replaced.
cat > "${WORK}/og-count" <<'EOF'
#!/usr/bin/env bash
bytes_read() { n=0; [ ! -r "/proc/$$/io" ] || while read -r k v; do [ "$k" != rchar: ] || n=$v; done < "/proc/$$/io"; }
bytes_read; before=$n
rc=0
"$REAL_OG" "$@" || rc=$?
bytes_read
echo "$2 $(((n - before) / 3000000))" >> "$READS_LOG"
[ -z "${PLANT_AT:-}" ] || [ "$(grep -c . "$READS_LOG")" != "$PLANT_AT" ] || echo planted > "${GENOME_DIR}/table"
exit "$rc"
EOF
chmod +x "${WORK}/og-count"
NOT_READ='BAM not read again: same size, time, first and last MiB as when this result was made.'
bam() {  # bam DESC WANT READS [VAR=VALUE]: what the step prints, and how often it reads the BAM whole
  local got n counted rc=0
  : > "${WORK}/reads.log"
  got=$(env GENOME_DIR="$B" OG_CACHE_MEMO=off OG="${WORK}/og-count" REAL_OG="$OG" READS_LOG="${WORK}/reads.log" "${@:4}" bash "${WORK}/99-bam.sh" 2>&1) || rc=$?
  [ "$rc" -eq 0 ] || got="${got} $(cat "$B/why")"
  got=$(paste -sd' ' - <<< "$got")
  n=$(awk '{ n += $2 } END { print n + 0 }' "${WORK}/reads.log")
  counted="${n} whole reads"
  [ -r /proc/self/io ] || { n=$3; counted="reads not counted here"; }
  # shellcheck disable=SC2053  # WANT is a pattern
  if [[ "$got" == $2 ]] && [ "$n" -eq "$3" ]; then pass "$1: ${counted}"; else fail "$1: exit ${rc}, ${counted} (want $3): ${got}"; fi
}
sleep 2.2
bam "the first run reads the BAM for its token and its seal" RUN 2
bam "a skip does not read it, and says so" "${NOT_READ} SKIP S1" 0
bam "a step that does not ask for the mark reads it" 'SKIP S1' 1 NO_MARK=1
bam "the caller's environment does not ask for it" 'SKIP S1' 1 NO_MARK=1 CACHE_MARK=alignment
bam "cache_verified reads it" verified 1 VERIFY=1
bam "a run with other code reads it for its token and its seal" RUN 2 RECIPE=2
bam "a table replaced after cache_step stops the step" '*changed while it ran*' 0 RECIPE=2 REPLACE_TABLE=x
echo table > "$B/table"
touch -t 202001010000 "$B/S1/a.bam"
sleep 2.2
bam "the same bytes with a new time are read, and still skip" 'SKIP S1' 1 RECIPE=2
bam "a run after a new time records the new mark" RUN 2 RECIPE=3
bam "a skip rests on it" "${NOT_READ} SKIP S1" 0 RECIPE=3
bam "cache_unchanged after such a skip stops the step" '*calls cache_unchanged after a skip that did not read alignment*' 0 RECIPE=3 THEN_UNCHANGED=1
# og's third call is the whole look a run takes after its two quick ones. A table
# replaced before it is not the one the step may have read since cache_step.
for at in 2 3; do
  bam "a table replaced after og's call ${at} stops the step" '*changed while it ran*' 1 RECIPE=4 PLANT_AT="$at"
  echo table > "$B/table"
done
# The limit of the mark: an edit between the ends, with size and time put back.
printf 'MIDDLE' | dd of="$B/S1/a.bam" bs=1 seek=1500000 conv=notrunc 2> /dev/null
touch -t 202001010000 "$B/S1/a.bam"
sleep 2.2
bam "an edit between the ends is not seen by a skip" "${NOT_READ} SKIP S1" 0 RECIPE=3
bam "cache_verified sees it" no 1 RECIPE=3 VERIFY=1
bam "a run reads the file as it is" RUN 2 RECIPE=5
bam "and what it recorded is verified" verified 1 RECIPE=5 VERIFY=1

# A step with settings and the check it made before receipts, asked twice, as
# 03a, 03b, 03d and 29 do: cache_old for a disk without a memo, cache_current
# for every disk.
cat > "${WORK}/99-gate.sh" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
og_bin() { printf '%s' "$OG"; }
input_validation_dirs=()
trap 'for d in ${input_validation_dirs[@]+"${input_validation_dirs[@]}"}; do rm -rf "$d"; done' EXIT
# shellcheck source=/dev/null
. "$CACHE_LIB"
CACHE_RECIPE=1
CACHE_MARK=alignment
cache_at OUT "${GENOME_DIR}/S1/gate.txt"
cache_at READS "${GENOME_DIR}/S1/a.bam"
cache_at PANEL "${GENOME_DIR}/table"
fits() {
  echo gate >> "${GENOME_DIR}/asked"
  [ "$OUT" = "${GENOME_DIR}/S1/gate.txt" ] && [ -f "$READS" ] && [ "$1" = arg ] || { echo "the gate sees other paths: ${OUT} ${READS} $*" >&2; exit 9; }
  [ -s "$OUT" ] && [ "$(cat "${GENOME_DIR}/record")" = fits ]
}
note() { echo "note $1"; }
if cache_old READS OUT fits arg; then echo OLD; cache_kept note "$CACHE_KEPT"; exit 0; fi
cache_step 99 bam
cache_need alignment "$(cache_path READS)" res/table "$(cache_path PANEL)"
cache_param mode "${MODE:-a}"
if cache_current fits arg; then echo "SKIP ${OUT##*/S1/}"; cache_kept note "$CACHE_KEPT"; exit 0; fi
[ -z "${LATE:-}" ] || cache_param late x
case "$OUT" in "${GENOME_DIR}/S1/.owngenome-stage-"*) ;; *) echo "no staging: ${OUT}" ;; esac
echo made > "$OUT"
cache_seal
echo RUN
EOF
A="${WORK}/A"
mkdir -p "$A/S1"
head -c 3000000 /dev/zero > "$A/S1/a.bam"
echo table > "$A/table"
echo fits > "$A/record"
sleep 2.2
gate() {  # gate DESC WANT [VAR=VALUE]: what the step prints, og's reasons left out
  local got rc=0
  : > "$A/asked"
  got=$(env GENOME_DIR="$A" OG_CACHE_MEMO=off "${@:3}" bash "${WORK}/99-gate.sh" 2>&1) || rc=$?
  [ "$rc" -eq 0 ] || got="exit ${rc} ${got}"
  got=$(grep -v '^og cache: ' <<< "$got" | paste -sd' ' -)
  # shellcheck disable=SC2053  # WANT is a pattern
  if [[ "$got" == $2 ]]; then pass "$1"; else fail "$1: ${got}"; fi
}
old() { rm -rf "$A/.owngenome-upgrade" "$A/S1/.owngenome-upgrade" "$A/S1/gate.txt.ogkey"; echo old > "$A/S1/gate.txt"; }
gate "with no output the step runs" RUN
gate "it skips by the mark, and says nothing else" "${NOT_READ} SKIP gate.txt"
if [ ! -s "$A/asked" ]; then pass "the old check is not asked when the receipt answers"; else fail "the old check was asked although the receipt answered"; fi
gate "another setting runs it again" RUN MODE=b
gate "a setting after the answer is refused" 'exit 2 *calls cache_param after cache_hit*' MODE=c LATE=1
mv "$A/table" "$A/away"
gate "cache_need names the missing file and stops with exit 1" "exit 1 ERROR: File not found: ${A}/table"
mv "$A/away" "$A/table"
for n in 1 2; do
  [ "$n" = 2 ] || old
  gate "without a memo an old output that fits stays, unknown (run ${n})" 'OLD note unknown'
done
if [ ! -e "$A/S1/gate.txt.ogkey" ]; then pass "and it gets no receipt"; else fail "an old output nobody can check got a receipt"; fi
echo other > "$A/record"
gate "an old output that does not fit is made again, in the staging folder" RUN
echo fits > "$A/record"
printf changed > "$A/S1/gate.txt"
gate "an output that changed after its receipt runs again, whatever the old check says" RUN
printf 'broken' > "$A/S1/gate.txt.ogkey"
gate "a damaged receipt runs again, whatever the old check says" RUN
printf 'M' | dd of="$A/table" bs=1 conv=notrunc 2> /dev/null
gate "a changed input runs again, whatever the old check says" RUN
sleep 2.2
if "$OG" cache memo "$A/S1/a.bam"; then
  old
  for n in 1 2; do gate "with a memo an old output that fits is adopted, and stays legacy (run ${n})" 'SKIP gate.txt note legacy' OG_CACHE_MEMO=on; done
  gate "an adopted output is still legacy by the mark or in full" '*SKIP gate.txt note legacy'
  gate "and another setting runs it" RUN OG_CACHE_MEMO=on MODE=z
  gate "a run makes it verified" 'SKIP gate.txt Verified: made from these inputs and settings, by content.' OG_CACHE_MEMO=on MODE=z
  old
  gate "the first look after an upgrade adopts it" 'SKIP gate.txt note legacy' OG_CACHE_MEMO=on
  rm -f "$A/S1/gate.txt.ogkey"
  echo changed > "$A/table"
  gate "an old output is not adopted after an input changed since the upgrade" RUN OG_CACHE_MEMO=on
fi

# A step in two parts, as 03c and 04 are: one configures a workspace, the other
# resumes it.
cat > "${WORK}/99-parts.sh" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
og_bin() { printf '%s' "$OG"; }
input_validation_dirs=()
trap 'for d in ${input_validation_dirs[@]+"${input_validation_dirs[@]}"}; do rm -rf "$d"; done' EXIT
# shellcheck source=/dev/null
. "$CACHE_LIB"
CACHE_RECIPE=1
S="${GENOME_DIR}/S1"
cache_at FLOW "${S}/run/flow"
cache_at OUT "${S}/run/calls"
cache_at PANEL "${GENOME_DIR}/table"
cache_at LIST "${GENOME_DIR}/list"
[ -z "${EARLY:-}" ] || cache_continue "${S}/run/flow"
cache_step 99 configure
if cache_nonempty res/list; then echo LIST; else echo "no list"; fi
if ! cache_hit; then
  cache_drop
  [ -z "$(find "$S" -name '.owngenome-stage-99-configure-*')" ] || echo "a staging folder is left"
  rm -rf "${S}/run"
  cache_step 99 configure
  mkdir -p "${S}/run"
  cp "$(cache_path PANEL)" "${S}/run/flow"
  cache_take FLOW .absent
  cache_seal
  echo CONFIGURED
fi
WORKFLOW=$(cache_path FLOW)
[ -z "${SWAP:-}" ] || echo swapped > "$WORKFLOW"
cache_step 99 call
cache_continue "$WORKFLOW"
if cache_hit; then echo SKIP; exit 0; fi
[ -z "${STOP:-}" ] || { echo STOPPED; exit 0; }
cp "$WORKFLOW" "${S}/run/calls"
echo index > "${S}/run/calls.idx"
cache_take OUT .idx
[ ! -e "${S}/run/calls" ] || echo "the calls are at the readers' path before the seal"
cache_seal
[ -s "${S}/run/calls" ] || echo "the calls are not published"
echo RUN
EOF
P="${WORK}/P"
mkdir -p "$P/S1"
echo table > "$P/table"
: > "$P/list"
parts() {  # parts DESC WANT [VAR=VALUE]...: what the step prints, og's reasons left out
  local got rc=0
  got=$(env GENOME_DIR="$P" "${@:3}" bash "${WORK}/99-parts.sh" 2>&1) || rc=$?
  [ "$rc" -eq 0 ] || got="exit ${rc} ${got}"
  got=$(grep -v '^og cache: ' <<< "$got" | paste -sd' ' -)
  # shellcheck disable=SC2053  # WANT is a pattern
  if [[ "$got" == $2 ]]; then pass "$1"; else fail "$1: ${got}"; fi
}
parts "a new workspace is configured, and an empty optional file is no list" 'no list CONFIGURED STOPPED' STOP=1
parts "an unfinished run goes on in it" 'no list RUN'
parts "a finished run skips" 'no list SKIP'
echo entry > "$P/list"
parts "a file with content is a list, and configures again" 'LIST CONFIGURED RUN'
rm "$P/list"
parts "an absent file is no list" 'no list CONFIGURED RUN'
parts "a workspace that changed since its receipt is not resumed" 'exit 2 no list*' SWAP=1
printf 'M' | dd of="$P/table" bs=1 conv=notrunc 2> /dev/null
parts "a changed input configures again" 'no list CONFIGURED RUN'
if [ -z "$(find "$P/S1" -name '.owngenome-stage-*')" ]; then pass "the next run removes what the stopped one left"; else fail "a staging folder is left"; fi
parts "cache_continue before cache_step stops the step" 'exit 2 *cache_continue*' EARLY=1

# og itself makes the output: og's version is in the key.
cat > "${WORK}/99-og.sh" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
og_bin() { printf '%s' "$OG"; }
input_validation_dirs=()
trap 'for d in ${input_validation_dirs[@]+"${input_validation_dirs[@]}"}; do rm -rf "$d"; done' EXIT
# shellcheck source=/dev/null
. "$CACHE_LIB"
CACHE_RECIPE=1
cache_at FLOW "${GENOME_DIR}/S1/og-made"
cache_at PANEL "${GENOME_DIR}/table"
cache_at LIST "${GENOME_DIR}/list"
cache_step 99 configure
[ -z "${BY_OG:-}" ] || cache_og
if cache_hit; then echo SKIP; exit 0; fi
echo made > "$FLOW"
cache_seal
echo RUN
EOF
made=
for by in '' '' 1 1; do
  made+="$(GENOME_DIR="$P" BY_OG=$by bash "${WORK}/99-og.sh" 2> /dev/null || echo stopped) "
done
if [ "$made" = 'RUN SKIP RUN SKIP ' ]; then pass "cache_og puts og's version in the key"; else fail "cache_og: ${made}"; fi

# common.sh sources cache.sh; cache.sh parses under the oldest bash scripts must.
if (GENOME_DIR="${WORK}/moved" . "${REPO}/scripts/lib/common.sh" && type cache_hit > /dev/null); then
  pass "common.sh sources cache.sh"
else
  fail "common.sh does not give cache_hit"
fi
if [ -x /bin/bash ] && /bin/bash -n "${REPO}/scripts/lib/cache.sh"; then pass "cache.sh parses under /bin/bash"; else fail "cache.sh does not parse under /bin/bash"; fi

if [ "$FAILS" -gt 0 ]; then echo "${FAILS} case(s) failed"; exit 1; fi
echo "All cache.sh cases passed."
