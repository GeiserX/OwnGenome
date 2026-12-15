#!/usr/bin/env bash
# scripts/ci/scanner-red-control.sh runs each red control of the
# personal-data scanner in Guard's rust job. This test runs it in a scratch
# git repository with a fake cargo and checks that it:
#   - gives cargo the scanner files of the pinned commit, and puts the fixed
#     files back afterwards, whether the control passed or failed;
#   - passes only when cargo fails with every named regression FAILED and
#     every test after "--" ok;
#   - goes red when the pre-fix scanner passes, when a named regression did
#     not fail, and when a positive control did not pass;
#   - refuses a short commit id or a missing test list.
# It also checks that the six Guard steps still call it, under their names.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
SCRIPT="${REPO}/scripts/ci/scanner-red-control.sh"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
fails=0
fail() { echo "FAIL: $*"; fails=$((fails + 1)); }

# --- The Guard steps ---------------------------------------------------------
GUARD="${REPO}/.github/workflows/guard.yml"
for name in \
  'Scanner controls (both rounds must fail against their pre-fix code)' \
  'Scanner round-three controls (nullable operands and raw-byte paths must fail before the fix)' \
  'Scanner round-four controls (Unicode versions and symlink targets fail before the fix)' \
  'Scanner round-five controls (all five findings must fail before the fix)' \
  'Scanner round-six controls (astral cases, range interiors and symlink names fail before the fix)' \
  'Scanner round-seven controls against the pre-fix scanner'; do
  body=$(awk -v n="      - name: ${name}" '$0 == n { on = 1; next } on && /^      - / { exit } on' "$GUARD")
  grep -q 'bash \.\./scripts/ci/scanner-red-control\.sh [0-9a-f]\{40\} ' <<<"$body" \
    || fail "the Guard step '${name}' does not run scanner-red-control.sh with a pinned commit"
done
n=$(grep -c 'bash \.\./scripts/ci/scanner-red-control\.sh ' "$GUARD" || true)
[ "$n" -eq 7 ] || fail "guard.yml runs scanner-red-control.sh ${n} times, expected 7 (rounds 1 to 7)"
grep -q '\-\- stable_ranges_and_uncased_astral$' "$GUARD" \
  || fail "round six lost its positive control stable_ranges_and_uncased_astral"

# --- A scratch repository: the pinned commit has OLD, the work tree NEW ------
R="${WORK}/repo"
D="${R}/rust/crates/og-dev/src"
mkdir -p "$D" "${WORK}/bin"
git -C "$R" init -q --object-format=sha1
printf 'OLD scanner\n' > "${D}/personal_data.rs"
printf 'OLD matcher\n' > "${D}/lookaround.rs"
git -C "$R" add -A
git -C "$R" -c user.name=t -c user.email=t@example.invalid commit -qm before
BEFORE=$(git -C "$R" rev-parse HEAD)
printf 'NEW scanner\n' > "${D}/personal_data.rs"
printf 'NEW matcher\n' > "${D}/lookaround.rs"

# The fake cargo records the scanner files it saw, prints FAKE_LOG and exits
# with FAKE_RC.
cat > "${WORK}/bin/cargo" <<'CARGO'
#!/usr/bin/env bash
cat crates/og-dev/src/personal_data.rs crates/og-dev/src/lookaround.rs > "${FAKE_SEEN:?}"
printf '%b' "${FAKE_LOG:-}"
exit "${FAKE_RC:-0}"
CARGO
chmod +x "${WORK}/bin/cargo"

# control LABEL WANT RC LOG ARGS...: run the script with the fake cargo,
# check its exit code is WANT and that the fixed files came back.
control() {
  local label=$1 want=$2 rc_fake=$3 log=$4 rc=0
  shift 4
  (cd "${R}/rust" && FAKE_RC="$rc_fake" FAKE_LOG="$log" FAKE_SEEN="${WORK}/seen" \
    CARGO="${WORK}/bin/cargo" RUNNER_TEMP='' bash "$SCRIPT" "$@") > "${WORK}/${label}.out" 2>&1 || rc=$?
  [ "$rc" -eq "$want" ] || fail "${label}: exited ${rc}, expected ${want}: $(cat "${WORK}/${label}.out")"
  [ "$(cat "${D}/personal_data.rs" "${D}/lookaround.rs")" = $'NEW scanner\nNEW matcher' ] \
    || fail "${label}: the fixed scanner files were not put back"
}

red_log='test personal::r9_a ... FAILED\ntest personal::r9_b ... FAILED\ntest personal::r9_keep ... ok\n'

control all-red 0 101 "$red_log" "$BEFORE" r9_ a b
[ "$(cat "${WORK}/seen")" = $'OLD scanner\nOLD matcher' ] || fail "all-red: cargo did not see the pinned commit's scanner"
grep -q '^Control: 2 r9_ regression(s) failed' "${WORK}/all-red.out" || fail "all-red: no Control line"

control with-ok 0 101 "$red_log" "$BEFORE" r9_ a b -- keep
control prefix-passed 1 0 'test personal::r9_a ... ok\n' "$BEFORE" r9_ a
grep -q 'the pre-fix scanner passed' "${WORK}/prefix-passed.out" || fail "prefix-passed: no reason given"
control one-not-red 1 101 "$red_log" "$BEFORE" r9_ a b keep
grep -q 'missing red control r9_keep' "${WORK}/one-not-red.out" || fail "one-not-red: no reason given"
control ok-failed 1 101 "$red_log" "$BEFORE" r9_ a -- b
grep -q 'positive control r9_b did not pass' "${WORK}/ok-failed.out" || fail "ok-failed: no reason given"
# Only libtest's own result lines count: a diagnostic that names a test and
# a status is not a result.
control ok-only-in-a-note 1 101 'note: r9_keep was expected to be ok\ntest personal::r9_a ... FAILED\n' \
  "$BEFORE" r9_ a -- keep
grep -q 'positive control r9_keep did not pass' "${WORK}/ok-only-in-a-note.out" || fail "ok-only-in-a-note: no reason given"
control red-only-in-a-note 1 101 'note: r9_b ... FAILED last time\ntest personal::r9_a ... FAILED\n' \
  "$BEFORE" r9_ a b
grep -q 'missing red control r9_b' "${WORK}/red-only-in-a-note.out" || fail "red-only-in-a-note: no reason given"
# Each run keeps its saved copies in its own directory under RUNNER_TEMP and
# leaves nothing there.
mkdir -p "${WORK}/runner-temp"
(cd "${R}/rust" && FAKE_RC=101 FAKE_LOG="$red_log" FAKE_SEEN="${WORK}/seen" CARGO="${WORK}/bin/cargo" \
  RUNNER_TEMP="${WORK}/runner-temp" bash "$SCRIPT" "$BEFORE" r9_ a b) > "${WORK}/runner-temp.out" 2>&1 \
  || fail "runner-temp: $(cat "${WORK}/runner-temp.out")"
[ -z "$(ls -A "${WORK}/runner-temp")" ] || fail "runner-temp: left $(ls -A "${WORK}/runner-temp")"
control short-commit 2 101 "$red_log" "${BEFORE:0:12}" r9_ a
control no-tests 2 101 "$red_log" "$BEFORE" r9_

[ "$fails" -eq 0 ] || { echo "${fails} check(s) failed"; exit 1; }
echo "PASS"
