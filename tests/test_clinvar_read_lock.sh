#!/usr/bin/env bash
# clinvar_read_lock (scripts/lib/common.sh) is the one copy of the ClinVar
# read lock that run-all.sh and 06-clinvar-screen.sh take. This test checks
# that both scripts call it from their own shell and that no other script
# opens the lock by hand, then runs the function itself:
#   - with no clinvar/ folder, or no flock on PATH, it does nothing;
#   - otherwise it makes the lock file and holds it shared on fd 7 until
#     the script ends, so an exclusive flock (the refresh) cannot take it;
#   - while a refresh holds the lock, it prints the same waiting line as
#     before and returns only once the refresh lets go;
#   - a lock file it cannot read is left alone.
# The flock cases need util-linux flock (Linux; macOS: brew install flock).
# CLINVAR_READ_LOCK_FROM=FILE takes the function from another file.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
FROM=${CLINVAR_READ_LOCK_FROM:-${REPO}/scripts/lib/common.sh}
WORK=$(mktemp -d)
holder="" reader=""
trap '[ -z "$holder" ] || kill "$holder" 2>/dev/null || true; [ -z "$reader" ] || kill "$reader" 2>/dev/null || true; rm -rf "$WORK"' EXIT
fails=0
fail() { echo "FAIL: $*"; fails=$((fails + 1)); }

# --- The callers ------------------------------------------------------------
# Each caller runs the function as a top-level command, so fd 7 stays open in
# the script's own shell. A copy of the protocol anywhere else would drift.
# shellcheck disable=SC2016  # the dollar signs are the text to find
grep -qx 'clinvar_read_lock "\$G"' "${REPO}/scripts/run-all.sh" \
  || fail "run-all.sh does not call clinvar_read_lock \"\$G\" at top level"
# shellcheck disable=SC2016  # the dollar signs are the text to find
grep -qx 'clinvar_read_lock "\$GENOME_DIR"' "${REPO}/scripts/06-clinvar-screen.sh" \
  || fail "06-clinvar-screen.sh does not call clinvar_read_lock \"\$GENOME_DIR\" at top level"
copies=$(cd "$REPO" && grep -l 'clinvar/\.refresh\.lock' scripts/*.sh scripts/lib/*.sh | grep -vx scripts/lib/common.sh || true)
[ -z "$copies" ] || fail "scripts that still open clinvar/.refresh.lock by hand: ${copies//$'\n'/ }"

SRC=$(sed -n '/^clinvar_read_lock() {/,/^}/p' "$FROM")
if [ -z "$SRC" ]; then
  fail "no clinvar_read_lock() in ${FROM}"
  echo "${fails} check(s) failed"
  exit 1
fi
printf '%s\n' "$SRC" > "${WORK}/fn.sh"

# A script that takes the lock, says so, then ends; with RELEASE=FILE it keeps
# running until FILE exists (at most 60 s), so the test decides when the lock
# goes, not a timer. It writes "fd7 open" when fd 7 is open after the call.
# PATH is the caller's.
cat > "${WORK}/reader.sh" <<'READER'
#!/usr/bin/env bash
set -euo pipefail
. "$1"
clinvar_read_lock "$2"
if { true >&7; } 2>/dev/null || { : <&7; } 2>/dev/null; then echo "fd7 open"; else echo "fd7 closed"; fi
: > "$3"
[ -z "${RELEASE:-}" ] || for _ in $(seq 1 600); do [ -e "$RELEASE" ] && break; sleep 0.1; done
READER

# --- No clinvar/ folder: nothing happens ------------------------------------
G="${WORK}/g-none"
mkdir -p "$G"
out=$(bash "${WORK}/reader.sh" "${WORK}/fn.sh" "$G" "${WORK}/ready-none")
[ "$out" = "fd7 closed" ] || fail "no clinvar/: expected nothing, got: ${out}"
[ ! -e "${G}/clinvar" ] || fail "no clinvar/: the function made ${G}/clinvar"

# --- No flock on PATH: nothing happens ---------------------------------------
G="${WORK}/g-noflock"
mkdir -p "${G}/clinvar" "${WORK}/empty-bin"
out=$(PATH="${WORK}/empty-bin" "$BASH" "${WORK}/reader.sh" "${WORK}/fn.sh" "$G" "${WORK}/ready-noflock" 2>&1) \
  || fail "no flock: the script failed: ${out}"
[ "$out" = "fd7 closed" ] || fail "no flock: expected nothing, got: ${out}"
[ ! -e "${G}/clinvar/.refresh.lock" ] || fail "no flock: the function made the lock file"

if ! command -v flock >/dev/null 2>&1; then
  echo "SKIP: no flock on PATH; the lock cases need it (Linux CI has it)."
  [ "$fails" -eq 0 ] || { echo "${fails} check(s) failed"; exit 1; }
  echo "PASS (without the flock cases)"
  exit 0
fi

# --- The lock is made and held shared on fd 7 until the script ends ---------
G="${WORK}/g-hold"
L="${G}/clinvar/.refresh.lock"
mkdir -p "${G}/clinvar"
ready="${WORK}/ready-hold"
release="${WORK}/release-hold"
RELEASE="$release" bash "${WORK}/reader.sh" "${WORK}/fn.sh" "$G" "$ready" > "${WORK}/hold.out" 2>&1 &
reader=$!
for _ in $(seq 1 50); do [ -e "$ready" ] && break; sleep 0.1; done
[ -e "$ready" ] || fail "held: the reader never got past the lock"
[ -e "$L" ] || fail "held: the function did not make ${L}"
if flock -x -n "$L" true 2>/dev/null; then
  fail "held: an exclusive flock took ${L} while the reader runs (fd 7 is not held)"
fi
flock -s -n "$L" true 2>/dev/null || fail "held: a second shared reader could not take ${L}"
: > "$release"
wait "$reader" || fail "held: the reader exited non-zero: $(cat "${WORK}/hold.out")"
reader=""
[ "$(cat "${WORK}/hold.out")" = "fd7 open" ] || fail "held: expected only 'fd7 open', got: $(cat "${WORK}/hold.out")"
flock -x -n "$L" true 2>/dev/null || fail "held: ${L} stayed locked after the reader ended"

# --- A refresh going on: the same waiting line, then the lock ----------------
# The refresh says when it holds the lock and keeps it until the test lets go,
# so the reader starts only once the lock is taken, however slow either side is.
G="${WORK}/g-wait"
L="${G}/clinvar/.refresh.lock"
mkdir -p "${G}/clinvar"
: > "$L"
acquired="${WORK}/acquired-wait"
release="${WORK}/release-wait"
ready="${WORK}/ready-wait"
blocking="${WORK}/blocking-wait"
# The reader's flock, test only: it touches $blocking when a blocking call
# (no -n) starts, then runs the real flock. The test lets the refresh go only
# after that, so the reader is known to have reached the wait, without a timer.
real_flock=$(command -v flock)
mkdir -p "${WORK}/flock-bin"
cat > "${WORK}/flock-bin/flock" <<FLOCK
#!/usr/bin/env bash
case " \$* " in *" -n "*|*" --nonblock "*|*" --nb "*) ;; *) : > "${blocking}" ;; esac
exec "${real_flock}" "\$@"
FLOCK
chmod +x "${WORK}/flock-bin/flock"
# shellcheck disable=SC2016  # the inner script expands its own arguments
flock -x "$L" bash -c ': > "$1"; for _ in $(seq 1 600); do [ -e "$2" ] && exit 0; sleep 0.1; done' _ "$acquired" "$release" &
holder=$!
for _ in $(seq 1 100); do [ -e "$acquired" ] && break; sleep 0.1; done
[ -e "$acquired" ] || fail "refresh: the refresh never took ${L}"
want="Waiting for the ClinVar refresh that holds ${L} to end ..."
PATH="${WORK}/flock-bin:$PATH" bash "${WORK}/reader.sh" "${WORK}/fn.sh" "$G" "$ready" > "${WORK}/wait.out" 2> "${WORK}/wait.err" &
reader=$!
for _ in $(seq 1 100); do [ -e "$blocking" ] && break; sleep 0.1; done
[ -e "$blocking" ] || fail "refresh: the reader never made a blocking flock call on ${L}"
# A reader whose flock stopped blocking would reach $ready a moment after its
# call; give it that moment, so the check below catches it.
sleep 1
grep -qxF "$want" "${WORK}/wait.out" || fail "refresh: the reader never printed the waiting line: $(cat "${WORK}/wait.out" "${WORK}/wait.err")"
[ ! -e "$ready" ] || fail "refresh: the reader got past ${L} while the refresh still held it"
: > "$release"
wait "$holder" || true
holder=""
wait "$reader" || fail "refresh: the reader exited non-zero: $(cat "${WORK}/wait.err")"
reader=""
out=$(cat "${WORK}/wait.out")
[ "$out" = "${want}"$'\n'"fd7 open" ] || fail "refresh: expected the waiting line then 'fd7 open', got: ${out}"

# --- A lock file it cannot read is left alone --------------------------------
if [ "$(id -u)" -ne 0 ]; then
  G="${WORK}/g-unreadable"
  L="${G}/clinvar/.refresh.lock"
  mkdir -p "${G}/clinvar"
  : > "$L"
  chmod 000 "$L"
  out=$(bash "${WORK}/reader.sh" "${WORK}/fn.sh" "$G" "${WORK}/ready-unreadable" 2>&1) \
    || fail "unreadable: the script failed: ${out}"
  [ "$out" = "fd7 closed" ] || fail "unreadable: expected nothing, got: ${out}"
  chmod 600 "$L"
fi

[ "$fails" -eq 0 ] || { echo "${fails} check(s) failed"; exit 1; }
echo "PASS"
