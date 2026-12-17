#!/usr/bin/env bash
# scripts/ci/e2e-shards.sh splits the e2e cases over the parallel legs of
# e2e.yml, and the job e2e trusts its cover and merge checks to turn red when a
# case runs twice, never runs or fails. Each check here is run against a
# planted fault first: a duplicate and a missing case in a split, a stale or
# malformed table row, a result missing, failed or reported twice, a trace that
# saw nothing, results with no passing row for a median,
# a split that gains less than the floor, a feeder copy in the
# shard of its canonical copy, a feeder result counted as a run. Then the real
# table must split the real cases with one canonical row each.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
S="${REPO}/scripts/ci/e2e-shards.sh"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
ok()  { echo "ok:   $*"; }
bad() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
TAB=$'\t'

# A case directory of nine cases: two base cases, a chain c1 <- c2 <- c3, a
# pair d1 <- d2, and three cases on their own, one of them (z9) with no row.
export E2E_CASE_DIR="${WORK}/cases" E2E_TIMES="${WORK}/times.tsv"
mkdir -p "$E2E_CASE_DIR"
for c in 01-base 02-base c1 c2 c3 d1 d2 e1 z9 lib; do : > "${E2E_CASE_DIR}/${c}.sh"; done
table() {
  printf '# a comment\n\n'
  printf '%s\n' "01-base${TAB}base${TAB}10${TAB}-" "02-base${TAB}base${TAB}20${TAB}-" \
    "c1${TAB}shard${TAB}100${TAB}-" "c2${TAB}shard${TAB}100${TAB}c1" "c3${TAB}shard${TAB}100${TAB}c2" \
    "d1${TAB}shard${TAB}150${TAB}-" "d2${TAB}shard${TAB}100${TAB}d1" "e1${TAB}shard${TAB}50${TAB}-"
}
table > "$E2E_TIMES"

# --- base and plan ----------------------------------------------------------
if [ "$("$S" base | paste -sd' ' -)" = "01-base 02-base" ]; then ok "base lists the two base cases"
else bad "base gave: $("$S" base | paste -sd' ' -)"; fi

"$S" plan 2 > "${WORK}/plan.tsv"
# Heaviest group first, ties by name, each to the least loaded shard (the
# lower number on a tie): c (300) to 1, z9 (no row: 300) to 2, d (250) to 1,
# e1 (50) to 2.
want="1${TAB}c1 1${TAB}c2 1${TAB}c3 1${TAB}d1 1${TAB}d2 2${TAB}e1 2${TAB}z9"
if [ "$(paste -sd' ' "${WORK}/plan.tsv")" = "$want" ]; then ok "plan 2 keeps each chain in one shard, in name order, heaviest group first"
else bad "plan 2 gave: $(paste -sd' ' "${WORK}/plan.tsv")"; fi

{ "$S" base; cut -f2 "${WORK}/plan.tsv"; } > "${WORK}/all.txt"
if "$S" cover "${WORK}/all.txt" > /dev/null; then ok "base plus plan lists every case once"
else bad "cover rejected the real split: $("$S" cover "${WORK}/all.txt" || true)"; fi

if [ "$("$S" plan 1 | cut -f1 | sort -u)" = 1 ] && [ "$("$S" plan 1 | wc -l | tr -d ' ')" = 7 ]; then
  ok "plan 1 puts every shard case in shard 1"
else bad "plan 1 gave: $("$S" plan 1 | paste -sd' ' -)"; fi
if "$S" plan 0 > /dev/null 2>&1; then bad "plan 0 was accepted"; else ok "plan 0 is refused"; fi

# --- count: as many shards as the critical path asks for ---------------------
# Groups c 300, z9 300, d 250, e1 50: 900 seconds, the heaviest 300.
cnt() { E2E_SHARD_FLOOR=${2:-900} "$S" count "$1"; }
if [ "$(cnt 6)" = 1 ]; then ok "count: 900 seconds over a 900-second floor is one shard"
else bad "count 6 gave $(cnt 6)"; fi
if [ "$(cnt 6 100)" = 3 ]; then ok "count: 900 seconds over a 300-second critical path is three shards"
else bad "count 6 with floor 100 gave $(cnt 6 100)"; fi
if [ "$(cnt 2 100)" = 2 ]; then ok "count never goes over MAX"
else bad "count 2 with floor 100 gave $(cnt 2 100)"; fi
if [ "$(cnt 6 400)" = 2 ]; then ok "count adds a shard for a leftover of at least the floor (900 = 2 x 400 + 100: two)"
else bad "count 6 with floor 400 gave $(cnt 6 400)"; fi
if "$S" count 0 > /dev/null 2>&1; then bad "count 0 was accepted"; else ok "count 0 is refused"; fi

# --- seconds: E2E_SECONDS replaces table times, including zero --------------
seconds_want() {  # seconds_want C1_SECONDS E1_SECONDS: all nine fixture rows
  printf '%s\n' "01-base${TAB}10" "02-base${TAB}20" "c1${TAB}$1" "c2${TAB}100" \
    "c3${TAB}100" "d1${TAB}150" "d2${TAB}100" "e1${TAB}$2" "z9${TAB}300"
}
if out=$("$S" seconds) && [ "$out" = "$(seconds_want 100 50)" ]; then
  ok "seconds prints every case's table time and the default for a case with no row"
else bad "seconds without overrides gave: ${out}"; fi
if out=$(E2E_SECONDS='c1=0 e1=275' "$S" seconds) && [ "$out" = "$(seconds_want 0 275)" ]; then
  ok "seconds applies several overrides and accepts zero"
else bad "seconds with overrides gave: ${out}"; fi
if out=$(E2E_SECONDS='ghost=10' "$S" seconds 2>&1); then bad "seconds accepted an override for a case with no row"
elif grep -q 'E2E_SECONDS names ghost, which has no row' <<< "$out"; then ok "seconds refuses an unknown case"
else bad "seconds unknown-case error was unclear: ${out}"; fi
if out=$(E2E_SECONDS='c1=1.5' "$S" seconds 2>&1); then bad "seconds accepted a fractional override"
elif grep -q 'E2E_SECONDS: c1=1.5 is not CASE=SECONDS' <<< "$out"; then ok "seconds refuses a malformed override"
else bad "seconds malformed-value error was unclear: ${out}"; fi

# Two independent cases: 100 + 300 seconds gives b shard 1 and one shard at a
# 150-second floor. The override 250 + 150 reverses the assignment and leaves
# 150 seconds over the critical path, so count asks for a second shard.
mkdir -p "${WORK}/two-cases"
: > "${WORK}/two-cases/a.sh"
: > "${WORK}/two-cases/b.sh"
printf '%s\n' "a${TAB}shard${TAB}100${TAB}-" "b${TAB}shard${TAB}300${TAB}-" > "${WORK}/two-times.tsv"
two() { E2E_CASE_DIR="${WORK}/two-cases" E2E_TIMES="${WORK}/two-times.tsv" E2E_SHARD_FLOOR=150 "$S" "$@"; }
plan_before=$(two plan 2 | paste -sd' ' -)
plan_after=$(E2E_SECONDS='a=250 b=150' two plan 2 | paste -sd' ' -)
if [ "$plan_before" = "1${TAB}b 2${TAB}a" ] && [ "$plan_after" = "1${TAB}a 2${TAB}b" ]; then
  ok "plan uses E2E_SECONDS when it assigns the two-case fixture"
else bad "plan override gave '${plan_before}' then '${plan_after}'"; fi
count_before=$(two count 6)
count_after=$(E2E_SECONDS='a=250 b=150' two count 6)
if [ "$count_before" = 1 ] && [ "$count_after" = 2 ]; then
  ok "count uses E2E_SECONDS when it weighs the two-case fixture"
else bad "count override gave '${count_before}' then '${count_after}'"; fi

# --- a split group: shared cases run in two shards ---------------------------
# k1 <- k2 <- ka and k1, k2 <- kb: one group of 2500 seconds whose sinks are
# ka and kb. Split, the side of ka (k1 k2 ka, 1700) and the side of kb (k1 k2
# kb, 1600) are 800 seconds lighter than the group. m1 (300) is on its own.
mkdir -p "${WORK}/chain-cases"
for c in 01-base k1 k2 ka kb m1; do : > "${WORK}/chain-cases/${c}.sh"; done
printf '%s\n' "01-base${TAB}base${TAB}10${TAB}-" "k1${TAB}shard${TAB}400${TAB}-" "k2${TAB}shard${TAB}400${TAB}k1" \
  "ka${TAB}shard${TAB}900${TAB}k2" "kb${TAB}shard${TAB}800${TAB}k1,k2" "m1${TAB}shard${TAB}300${TAB}-" > "${WORK}/chain-times.tsv"
chain() { E2E_CASE_DIR="${WORK}/chain-cases" E2E_TIMES="${WORK}/chain-times.tsv" "$S" "$@"; }
canon() { awk -F'\t' '$3 != "feed" {print $2}' "$@"; }
# sane PLAN: every case has one canonical row, a feeder copy never shares a
# shard with its canonical copy or with another copy, and a row's third
# column is empty or feed.
sane() {
  awk -F'\t' '
    { if (NF > 3 || (NF == 3 && $3 != "feed")) { print "bad row: " $0; next }
      if (seen[$1, $2]++) print $2 " runs twice in shard " $1
      if (NF == 2) { if (++canon[$2] > 1) print $2 " has more than one canonical row" } else fed[$2] = 1 }
    END { for (c in fed) if (!(c in canon)) print c " has a feeder copy but no canonical row" }' "$1"
}
E2E_SHARD_FLOOR=450 chain plan 2 > "${WORK}/chain-plan.tsv"
want="1${TAB}k1 1${TAB}k2 1${TAB}ka 2${TAB}k1${TAB}feed 2${TAB}k2${TAB}feed 2${TAB}kb 2${TAB}m1"
if [ "$(paste -sd' ' "${WORK}/chain-plan.tsv")" = "$want" ]; then
  ok "a split that gains 800 seconds over a 450-second floor runs k1 and k2 in both shards, canonical with ka (the first sink), feeders with kb"
else bad "split plan 2 gave: $(paste -sd' ' "${WORK}/chain-plan.tsv")"; fi
if out=$(sane "${WORK}/chain-plan.tsv") && [ -z "$out" ]; then ok "the split plan has one canonical row per case and no copy twice in a shard"
else bad "the split plan is not sane: ${out}"; fi
{ chain base; canon "${WORK}/chain-plan.tsv"; } > "${WORK}/chain-all.txt"
if E2E_SHARD_FLOOR=450 chain cover "${WORK}/chain-all.txt" > /dev/null; then ok "cover passes the canonical rows of the split plan"
else bad "cover rejected the canonical rows: $(E2E_SHARD_FLOOR=450 chain cover "${WORK}/chain-all.txt" || true)"; fi
{ chain base; cut -f2 "${WORK}/chain-plan.tsv"; } > "${WORK}/chain-every.txt"
if out=$(chain cover "${WORK}/chain-every.txt"); then bad "cover passed a list that counts the feeder copies as runs"
elif grep -q 'more than once: k1 k2' <<< "$out"; then ok "feeder rows counted as cases would be caught by cover: ${out}"
else bad "cover did not name the feeder copies: ${out}"; fi
want="1${TAB}k1 1${TAB}k2 1${TAB}ka 1${TAB}kb 2${TAB}m1"
if [ "$(E2E_SHARD_FLOOR=900 chain plan 2 | paste -sd' ' -)" = "$want" ]; then ok "no split when it gains less than the floor (800 < 900 seconds)"
else bad "plan 2 at a 900-second floor gave: $(E2E_SHARD_FLOOR=900 chain plan 2 | paste -sd' ' -)"; fi
if [ "$(E2E_SHARD_FLOOR=450 chain plan 1 | paste -sd' ' -)" = "1${TAB}k1 1${TAB}k2 1${TAB}ka 1${TAB}kb 1${TAB}m1" ]; then
  ok "plan 1 runs each case once: both sides in one shard need no feeder"
else bad "plan 1 with a split gave: $(E2E_SHARD_FLOOR=450 chain plan 1 | paste -sd' ' -)"; fi
if [ "$(E2E_SHARD_FLOOR=450 chain count 6)" = 2 ] && [ "$(E2E_SHARD_FLOOR=900 chain count 6)" = 1 ]; then
  ok "count weighs the split units: 3600 seconds over a 1700-second side is two shards, unsplit one"
else bad "count gave $(E2E_SHARD_FLOOR=450 chain count 6) at a 450-second floor, $(E2E_SHARD_FLOOR=900 chain count 6) at 900"; fi

# Planning, listing cases and checking results must agree on which groups split.
check_floor() {
  local floor
  if floor=$(yq -er "$2" "${REPO}/.github/workflows/e2e.yml") &&
     [ "$floor" = "\${{ needs.e2e-scope.outputs.core == 'true' && '450' || '900' }}" ]; then
    ok "$1 uses the 450-second core floor and 900 seconds otherwise"
  else bad "$1 has a missing or incorrect E2E_SHARD_FLOOR: $floor"; fi
}
check_floor plan '.jobs.e2e-plan.steps[] | select(.id == "plan") | .env.E2E_SHARD_FLOOR'
check_floor cases-list '.jobs.e2e-base.steps[] | select(.id == "cases-list") | .env.E2E_SHARD_FLOOR'
check_floor "Every case passed once" '.jobs.e2e.steps[] | select(.name == "Every case passed once") | .env.E2E_SHARD_FLOOR'

# With m1 at 2400 seconds the split qualifies, but its two sides then share
# a shard beside m1: the busiest shard is 2500 seconds either way, so plan 2
# keeps the group whole.
want="1${TAB}k1 1${TAB}k2 1${TAB}ka 1${TAB}kb 2${TAB}m1"
if [ "$(E2E_SECONDS='m1=2400' E2E_SHARD_FLOOR=450 chain plan 2 | paste -sd' ' -)" = "$want" ]; then
  ok "no split when it does not make the busiest shard shorter"
else bad "plan 2 with m1 at 2400 seconds gave: $(E2E_SECONDS='m1=2400' E2E_SHARD_FLOOR=450 chain plan 2 | paste -sd' ' -)"; fi
# A tie between levels must not pick one with fewer units than count asked
# for: k1 k2 (500 each) before ka and kb (1100 each) beside m1 (3200). count 6
# says three shards; whole, the group and m1 fill two and the third gets no
# case, which fails its e2e job.
tie='k1=500 k2=500 ka=1100 kb=1100 m1=3200'
n=$(E2E_SECONDS="$tie" chain count 6)
got=$(E2E_SECONDS="$tie" chain plan "$n" | cut -f1 | sort -u | paste -sd' ' -)
if [ "$n" = 3 ] && [ "$got" = "1 2 3" ]; then ok "plan gives each of the shards count asks for at least one case"
else bad "count 6 gave ${n} and plan ${n} filled shards '${got}'"; fi
# Cases of 0 seconds fill a shard too, so a level with as many units as
# shards can still leave one empty: units go to the least loaded shard, and
# the three 0-second singletons all land in the same one. Two groups (a
# 4000-second root, two 1000-second sinks each) split at a 900-second floor,
# x6 (6000) does not; count 6 says five shards, and the unsplit level (six
# units, the same 6000-second span) filled only four.
mkdir -p "${WORK}/zero-cases"
for c in 01-base r1 s1a s1b r2 s2a s2b x6 z1 z2 z3; do : > "${WORK}/zero-cases/${c}.sh"; done
printf '%s\n' "01-base${TAB}base${TAB}10${TAB}-" \
  "r1${TAB}shard${TAB}4000${TAB}-" "s1a${TAB}shard${TAB}1000${TAB}r1" "s1b${TAB}shard${TAB}1000${TAB}r1" \
  "r2${TAB}shard${TAB}4000${TAB}-" "s2a${TAB}shard${TAB}1000${TAB}r2" "s2b${TAB}shard${TAB}1000${TAB}r2" \
  "x6${TAB}shard${TAB}6000${TAB}-" "z1${TAB}shard${TAB}0${TAB}-" "z2${TAB}shard${TAB}0${TAB}-" "z3${TAB}shard${TAB}0${TAB}-" \
  > "${WORK}/zero-times.tsv"
zero() { E2E_CASE_DIR="${WORK}/zero-cases" E2E_TIMES="${WORK}/zero-times.tsv" "$S" "$@"; }
n=$(zero count 6)
zero plan "$n" > "${WORK}/zero-plan.tsv"
got=$(cut -f1 "${WORK}/zero-plan.tsv" | sort -un | paste -sd' ' -); out=
if [ "$n" = 5 ] && [ "$got" = "1 2 3 4 5" ] && out=$(sane "${WORK}/zero-plan.tsv") && [ -z "$out" ]; then
  ok "cases of 0 seconds fill a shard: plan gives each of the five shards count asks for a case"
else bad "count 6 gave ${n} and plan ${n} filled shards '${got}' ${out:-}"; fi
printf '%s\n' k1 k2 ka kb > "${WORK}/chain-select.txt"
want="1${TAB}k1 1${TAB}k2 1${TAB}ka 2${TAB}k1${TAB}feed 2${TAB}k2${TAB}feed 2${TAB}kb"
if [ "$(E2E_SELECT="${WORK}/chain-select.txt" E2E_SHARD_FLOOR=450 chain plan 2 | paste -sd' ' -)" = "$want" ]; then
  ok "plan with E2E_SELECT splits the picked group and leaves m1 out"
else bad "plan with E2E_SELECT and a split gave: $(E2E_SELECT="${WORK}/chain-select.txt" E2E_SHARD_FLOOR=450 chain plan 2 | paste -sd' ' -)"; fi
printf '%s\n' k1 k2 ka > "${WORK}/chain-select-one.txt"
if [ "$(E2E_SELECT="${WORK}/chain-select-one.txt" E2E_SHARD_FLOOR=1 chain plan 2 | paste -sd' ' -)" = "1${TAB}k1 1${TAB}k2 1${TAB}ka" ]; then
  ok "a chain with one sink is never split"
else bad "a one-sink chain gave: $(E2E_SELECT="${WORK}/chain-select-one.txt" E2E_SHARD_FLOOR=1 chain plan 2 | paste -sd' ' -)"; fi

# The same shard: p (100) <- x (600), y (1000), z (400), and q (1100) on its
# own. At a 300-second floor the group splits into p x z | p y, then p x | p
# z, so p has a canonical copy (with x) and two feeder copies (with y and with
# z). Shard 1 gets p x and p y: p runs there once, as the canonical copy.
mkdir -p "${WORK}/fan-cases"
for c in p q x y z; do : > "${WORK}/fan-cases/${c}.sh"; done
printf '%s\n' "p${TAB}shard${TAB}100${TAB}-" "q${TAB}shard${TAB}1100${TAB}-" "x${TAB}shard${TAB}600${TAB}p" \
  "y${TAB}shard${TAB}1000${TAB}p" "z${TAB}shard${TAB}400${TAB}p" > "${WORK}/fan-times.tsv"
E2E_CASE_DIR="${WORK}/fan-cases" E2E_TIMES="${WORK}/fan-times.tsv" E2E_SHARD_FLOOR=300 "$S" plan 2 > "${WORK}/fan-plan.tsv"
out=""
want="1${TAB}p 1${TAB}x 1${TAB}y 2${TAB}p${TAB}feed 2${TAB}q 2${TAB}z"
if [ "$(paste -sd' ' "${WORK}/fan-plan.tsv")" = "$want" ] && out=$(sane "${WORK}/fan-plan.tsv") && [ -z "$out" ]; then
  ok "a feeder copy that lands in the shard of the canonical copy is dropped there"
else bad "the fan plan gave: $(paste -sd' ' "${WORK}/fan-plan.tsv") ${out:-}"; fi

# --- E2E_SELECT: only the picked cases --------------------------------------
printf '%s\n' c1 c2 c3 e1 > "${WORK}/select.txt"
want="1${TAB}c1 1${TAB}c2 1${TAB}c3 2${TAB}e1"
if [ "$(E2E_SELECT="${WORK}/select.txt" "$S" plan 2 | paste -sd' ' -)" = "$want" ]; then ok "plan with E2E_SELECT splits the picked cases only"
else bad "plan with E2E_SELECT gave: $(E2E_SELECT="${WORK}/select.txt" "$S" plan 2 | paste -sd' ' -)"; fi
{ "$S" base; E2E_SELECT="${WORK}/select.txt" "$S" plan 2 | cut -f2; } > "${WORK}/picked.txt"
if E2E_SELECT="${WORK}/select.txt" "$S" cover "${WORK}/picked.txt" > /dev/null; then ok "cover with E2E_SELECT wants the base and picked cases"
else bad "cover with E2E_SELECT rejected the picked split"; fi
if "$S" cover "${WORK}/picked.txt" > /dev/null; then bad "cover without E2E_SELECT passed a split that leaves cases out"
else ok "cover without E2E_SELECT wants every case"; fi
printf '%s\n' c1 c3 > "${WORK}/select-hole.txt"
if out=$(E2E_SELECT="${WORK}/select-hole.txt" "$S" plan 2 2>&1); then bad "plan accepted a pick without c2, which c3 needs"
elif grep -q 'c3 but not c2' <<< "$out"; then ok "a pick without a need is refused: ${out#ERROR: }"
else bad "a missing need not named: ${out}"; fi
printf '%s\n' 01-base e1 > "${WORK}/select-base.txt"
if E2E_SELECT="${WORK}/select-base.txt" "$S" plan 2 > /dev/null 2>&1; then bad "plan accepted a pick naming a base case"
else ok "a pick naming a base case is refused"; fi
printf '%s\n' ghost > "${WORK}/select-ghost.txt"
if E2E_SELECT="${WORK}/select-ghost.txt" "$S" plan 2 > /dev/null 2>&1; then bad "plan accepted a pick naming no case"
else ok "a pick naming no case is refused"; fi

# --- cover: the planted duplicate and the planted missing case ---------------
{ cat "${WORK}/all.txt"; echo c2; } > "${WORK}/dup.txt"
if out=$("$S" cover "${WORK}/dup.txt"); then bad "a split listing c2 twice passed cover"
elif grep -q 'more than once: c2' <<< "$out"; then ok "planted duplicate reported: ${out}"
else bad "duplicate not named: ${out}"; fi
grep -vx d2 "${WORK}/all.txt" > "${WORK}/missing.txt"
if out=$("$S" cover "${WORK}/missing.txt"); then bad "a split without d2 passed cover"
elif grep -q 'Not listed: d2' <<< "$out"; then ok "planted missing case reported: ${out}"
else bad "missing case not named: ${out}"; fi
{ cat "${WORK}/all.txt"; echo ghost; } > "${WORK}/extra.txt"
if out=$("$S" cover "${WORK}/extra.txt"); then bad "a split naming a case that does not exist passed cover"
else ok "planted unknown case reported: ${out}"; fi

# --- the table: a broken row stops the split ---------------------------------
broken() {  # broken DESC ROW...: the table plus ROWs must make plan fail
  local desc=$1; shift
  { table; printf '%s\n' "$@"; } > "${WORK}/broken.tsv"
  if out=$(E2E_TIMES="${WORK}/broken.tsv" "$S" plan 2 2>&1); then bad "plan accepted ${desc}"
  else ok "plan refuses ${desc}: $(tail -n 1 <<< "$out")"; fi
}
broken "a second row for a case" "e1${TAB}shard${TAB}5${TAB}-"
broken "a row for a case that is not a file" "gone${TAB}shard${TAB}5${TAB}-"
: > "${E2E_CASE_DIR}/a0.sh"   # a case that runs first, for this row only
broken "a need on a case that runs later" "z9${TAB}shard${TAB}5${TAB}-" "a0${TAB}shard${TAB}5${TAB}z9"
rm -f "${E2E_CASE_DIR}/a0.sh"
broken "a need on a base case" "z9${TAB}shard${TAB}5${TAB}01-base"
broken "a base case with a need" "z9${TAB}base${TAB}5${TAB}c1"
broken "a row of three columns" "z9${TAB}shard${TAB}5"
broken "an unknown stage" "z9${TAB}later${TAB}5${TAB}-"

# --- check: every case has a row ---------------------------------------------
# z9 has no row in the planted table: check names it, while plan still runs it.
if out=$("$S" check 2>&1); then bad "check passed a table with no row for z9"
elif grep -qx 'z9' <<< "$out"; then ok "check names the case with no row: $(tr '\n' ' ' <<< "$out")"
else bad "check did not name z9: ${out}"; fi
table | grep -v "^e1${TAB}" > "${WORK}/two-missing.tsv"
if out=$(E2E_TIMES="${WORK}/two-missing.tsv" "$S" check 2>&1); then bad "check passed a table with no row for e1 and z9"
elif grep -qx 'e1' <<< "$out" && grep -qx 'z9' <<< "$out"; then ok "check names both cases with no row"
else bad "check did not name both e1 and z9: ${out}"; fi
if E2E_TIMES="${WORK}/no-such.tsv" "$S" check > /dev/null 2>&1; then bad "check passed with no table"
else ok "check refuses a table that is not there"; fi
mkdir -p "${WORK}/empty"
if E2E_CASE_DIR="${WORK}/empty" E2E_TIMES=/dev/null "$S" check > /dev/null 2>&1; then bad "check passed with no case and an empty table"
else ok "check refuses a case directory with no case"; fi
{ table; printf '%s\n' "z9${TAB}shard${TAB}5${TAB}-"; } > "${WORK}/whole.tsv"
if out=$(E2E_TIMES="${WORK}/whole.tsv" "$S" check 2>&1); then ok "check passes once z9 has its row: ${out}"
else bad "check failed a table with a row for every case: ${out}"; fi
{ table; printf '%s\n' "z9${TAB}shard${TAB}5${TAB}-" "z9${TAB}shard${TAB}6${TAB}-"; } > "${WORK}/twice.tsv"
if E2E_TIMES="${WORK}/twice.tsv" "$S" check > /dev/null 2>&1; then bad "check passed a table with two rows for z9"
else ok "check refuses a second row too"; fi

# --- merge: one pass per case, or red ---------------------------------------
res() { printf '%s\t%s\t%s\t%s\n' "$@"; }
while read -r c; do res "$c" pass 1 "shard 1"; done < "${WORK}/all.txt" > "${WORK}/r-all.tsv"
if out=$("$S" merge "${WORK}/all.txt" "${WORK}/r-all.tsv"); then
  if [ "$(grep -c '| pass |' <<< "$out")" = 9 ]; then ok "merge passes when every case passed once"
  else bad "merge table lacks rows: ${out}"; fi
else bad "merge failed on an all-pass run: ${out}"; fi
grep -v "^d2${TAB}" "${WORK}/r-all.tsv" > "${WORK}/r-missing.tsv"
if out=$("$S" merge "${WORK}/all.txt" "${WORK}/r-missing.tsv"); then bad "merge passed with d2 never run"
elif grep -q '| d2 | FAIL (did not run)' <<< "$out"; then ok "a case that did not run is red"
else bad "missing case not shown: ${out}"; fi
{ cat "${WORK}/r-all.tsv"; res c1 pass 1 "shard 2"; } > "${WORK}/r-twice.tsv"
if out=$("$S" merge "${WORK}/all.txt" "${WORK}/r-twice.tsv"); then bad "merge passed with c1 run twice"
elif grep -q '| c1 | FAIL (ran 2 times)' <<< "$out"; then ok "a case that ran twice is red"
else bad "twice-run case not shown: ${out}"; fi
sed "s/^e1${TAB}pass/e1${TAB}FAIL (exit 1)/" "${WORK}/r-all.tsv" > "${WORK}/r-fail.tsv"
if "$S" merge "${WORK}/all.txt" "${WORK}/r-fail.tsv" > /dev/null; then bad "merge passed with e1 failed"
else ok "a failed case is red"; fi
sed "s/^e1${TAB}pass/e1${TAB}external-slow/" "${WORK}/r-all.tsv" > "${WORK}/r-slow.tsv"
if out=$("$S" merge "${WORK}/all.txt" "${WORK}/r-slow.tsv" 2>"${WORK}/r-slow.err") \
   && grep -q '| e1 | external-slow |' <<< "$out" \
   && [ "$(grep -c '| pass |' <<< "$out")" = 8 ] \
   && grep -q '^EXTERNAL-SLOW: 0 of 9 cases failed or did not run once (1 external-slow, not counted as pass)\.$' <<< "$out" \
   && grep -q '^::warning::e1 external-slow: not counted as pass$' "${WORK}/r-slow.err"; then
  ok "merge keeps external-slow neutral, warns on stderr, and puts EXTERNAL-SLOW in the heading"
else bad "merge with external-slow gave: ${out} (err: $(cat "${WORK}/r-slow.err"))"; fi
{ cat "${WORK}/r-all.tsv"; res stray pass 1 "shard 1"; } > "${WORK}/r-stray.tsv"
if "$S" merge "${WORK}/all.txt" "${WORK}/r-stray.tsv" > /dev/null; then bad "merge passed with a case nobody planned"
else ok "an unplanned result is red"; fi
if "$S" merge "${WORK}/all.txt" /dev/null > /dev/null; then bad "merge passed with no results at all"
else ok "no results at all is red"; fi

# A feeder copy is no run of its case: a pass is left out, a failure is red.
while read -r c; do res "$c" pass 1 "shard 1"; done < "${WORK}/chain-all.txt" > "${WORK}/r-chain.tsv"
printf '%s\t%s\t%s\t%s\tfeed\n' k1 pass 1 "shard 2" k2 pass 1 "shard 2" >> "${WORK}/r-chain.tsv"
if out=$("$S" merge "${WORK}/chain-all.txt" "${WORK}/r-chain.tsv") && [ "$(grep -c '| pass |' <<< "$out")" = 6 ]; then
  ok "merge leaves out the feeder copies that passed: one row per case"
else bad "merge with passing feeder copies gave: ${out}"; fi
sed "s/^k2${TAB}pass${TAB}1${TAB}shard 2${TAB}feed/k2${TAB}FAIL (exit 1)${TAB}1${TAB}shard 2${TAB}feed/" "${WORK}/r-chain.tsv" > "${WORK}/r-chain-fail.tsv"
if out=$("$S" merge "${WORK}/chain-all.txt" "${WORK}/r-chain-fail.tsv"); then bad "merge passed with a failed feeder copy of k2"
elif grep -q '| k2 (feeder copy) | FAIL (exit 1) |' <<< "$out"; then ok "a failed feeder copy is red, while the canonical k2 passed"
else bad "the failed feeder copy is not shown: ${out}"; fi
printf '%s\t%s\t%s\t%s\n' k1 pass 1 "shard 2" >> "${WORK}/r-chain.tsv"
if "$S" merge "${WORK}/chain-all.txt" "${WORK}/r-chain.tsv" > /dev/null; then bad "merge passed a feeder copy written without its feed column"
else ok "a feeder result without its feed column counts as a second run: red"; fi

# --- times: the traced needs land in the table ------------------------------
printf '%s\n' "01-base${TAB}11${TAB}setup${TAB}3" "02-base${TAB}21${TAB}01-base${TAB}2" \
  "e1${TAB}55${TAB}setup,c1${TAB}4" "z9${TAB}33${TAB}02-base,d2${TAB}1" > "${WORK}/trace.tsv"
if "$S" times "${WORK}/trace.tsv" > "${WORK}/new.tsv"; then
  if grep -qx "e1${TAB}shard${TAB}55${TAB}c1" "${WORK}/new.tsv" && grep -qx "z9${TAB}shard${TAB}33${TAB}d2" "${WORK}/new.tsv" \
     && grep -qx "c3${TAB}shard${TAB}100${TAB}c2" "${WORK}/new.tsv" && grep -qx "02-base${TAB}base${TAB}21${TAB}-" "${WORK}/new.tsv" \
     && grep -qx '# a comment' "${WORK}/new.tsv" \
     && E2E_TIMES="${WORK}/new.tsv" "$S" plan 3 > /dev/null; then
    ok "times keeps stages and needs, adds traced needs, drops base and setup, and its table splits"
  else bad "times gave: $(cat "${WORK}/new.tsv")"; fi
else bad "times failed on a good trace"; fi
printf '%s\n' "c1${TAB}5${TAB}-${TAB}0" "c2${TAB}5${TAB}-${TAB}0" > "${WORK}/blind.tsv"
if "$S" times "${WORK}/blind.tsv" > /dev/null 2>&1; then bad "times accepted a trace that saw no read"
else ok "a trace that saw no read is refused"; fi
printf '%s\n' "c1${TAB}5${TAB}setup${TAB}7" "c2${TAB}5${TAB}setup${TAB}3" > "${WORK}/setup-only.tsv"
if "$S" times "${WORK}/setup-only.tsv" > /dev/null 2>&1; then bad "times accepted a trace whose reads were all of layout files"
else ok "a trace with reads of layout files only is refused"; fi

# --- medians: the median passing time of each case over several runs ---------
# c1 passed in 10, 30 and 20 s: 20. c2 in 11 and 14: the mean of the middle
# two, 12.5, rounds to 13. e1's failed 999 s does not count: 7. c3 only
# failed and d1 never ran: both keep their table time.
{ res c1 pass 10 "shard 1"; res c2 pass 11 "shard 1"; res e1 "FAIL (exit 1)" 999 "shard 2"; } > "${WORK}/m-run1.tsv"
{ res c1 pass 30 "shard 2"; res c2 pass 14 "shard 2"; res e1 pass 7 "shard 1"; res c3 "FAIL (exit 1)" 5 "shard 2"; } > "${WORK}/m-run2.tsv"
res c1 pass 20 "shard 1" > "${WORK}/m-run3.tsv"
if "$S" medians "${WORK}"/m-run*.tsv > "${WORK}/m-new.tsv"; then
  if grep -qx "c1${TAB}shard${TAB}20${TAB}-" "${WORK}/m-new.tsv" && grep -qx "c2${TAB}shard${TAB}13${TAB}c1" "${WORK}/m-new.tsv" \
     && grep -qx "e1${TAB}shard${TAB}7${TAB}-" "${WORK}/m-new.tsv" && grep -qx "c3${TAB}shard${TAB}100${TAB}c2" "${WORK}/m-new.tsv" \
     && grep -qx "d1${TAB}shard${TAB}150${TAB}-" "${WORK}/m-new.tsv" && grep -qx "01-base${TAB}base${TAB}10${TAB}-" "${WORK}/m-new.tsv" \
     && grep -qx '# a comment' "${WORK}/m-new.tsv" \
     && E2E_TIMES="${WORK}/m-new.tsv" "$S" plan 3 > /dev/null; then
    ok "medians takes each case's median passing time, keeps stages, needs and the header, and its table splits"
  else bad "medians gave: $(cat "${WORK}/m-new.tsv")"; fi
else bad "medians failed on good results"; fi
res c1 "FAIL (exit 1)" 10 "shard 1" > "${WORK}/m-fail.tsv"
if "$S" medians "${WORK}/m-fail.tsv" > /dev/null 2>&1; then bad "medians accepted results with no passing row"
else ok "results with no passing row are refused"; fi

# --- the real table splits the real cases once each --------------------------
unset E2E_CASE_DIR E2E_TIMES
n=$(awk '/^  E2E_SHARDS:/ {print $2}' "${REPO}/.github/workflows/e2e.yml")
[[ "$n" =~ ^[0-9]+$ ]] || { bad "no E2E_SHARDS in e2e.yml"; n=6; }
if "$S" plan "$n" > "${WORK}/real-plan.tsv" && { "$S" base; canon "${WORK}/real-plan.tsv"; } > "${WORK}/real.txt" \
   && out=$("$S" cover "${WORK}/real.txt"); then
  ok "real table, ${n} shards: ${out}"
else bad "real split: ${out:-plan failed}"; fi
if out=$(sane "${WORK}/real-plan.tsv") && [ -z "$out" ]; then
  ok "real table, ${n} shards: $(grep -c "${TAB}feed\$" "${WORK}/real-plan.tsv" || true) feeder copies, none beside its canonical copy"
else bad "real plan is not sane: ${out}"; fi
if out=$("$S" check 2>&1); then ok "real table: ${out}"
else bad "real table: ${out}"; fi

[ "$FAILS" -eq 0 ]
