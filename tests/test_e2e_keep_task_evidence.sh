#!/usr/bin/env bash
# Regression test for keep_task_evidence kernel log filtering in tests/e2e/lib.sh.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

mkdir -p "$TMP/bin" "$TMP/work" "$TMP/task"
cat > "$TMP/bin/sudo" <<'EOF'
#!/usr/bin/env bash
cat <<'LOG'
[    1.000000] usb 1-1: new high-speed USB device number 2
[   42.123456] another-job: unrelated kernel message from shared runner
[   99.000000] Out of memory: Killed process 4321 (java) total-vm:16000000kB
[  100.000000] oom-kill:constraint=CONSTRAINT_NONE,nodemask=(null)
[  101.000000] EXT4-fs (sda1): mounted filesystem
LOG
EOF
cat > "$TMP/bin/free" <<'EOF'
#!/usr/bin/env bash
echo "Mem: 16000 4000 12000"
EOF
cat > "$TMP/bin/df" <<'EOF'
#!/usr/bin/env bash
echo "/dev/sda1 100G 20G 80G 20% /"
EOF
chmod +x "$TMP/bin/sudo" "$TMP/bin/free" "$TMP/bin/df"

# Extract keep_task_evidence function into a sourced file
sed -n '/^keep_task_evidence()/,/^}/p' "$REPO_ROOT/tests/e2e/lib.sh" > "$TMP/fn.sh"

export E2E_WORK="$TMP/work"
CASE_NAME="oom-filter-test"
export FAILS=1
# shellcheck source=/dev/null
source "$TMP/fn.sh"
PATH="$TMP/bin:$PATH" keep_task_evidence "$TMP/task" "sample"

RUNNER="$TMP/work/evidence/${CASE_NAME}/sample/runner.txt"
[ -f "$RUNNER" ] || { echo "FAIL: runner.txt not created" >&2; exit 1; }
grep -q "Mem: 16000" "$RUNNER" || { echo "FAIL: free -m output missing" >&2; exit 1; }
grep -q "/dev/sda1" "$RUNNER" || { echo "FAIL: df -h output missing" >&2; exit 1; }
grep -qiE "Out of memory: Killed process 4321" "$RUNNER" || { echo "FAIL: OOM line missing" >&2; exit 1; }
grep -qiE "oom-kill:" "$RUNNER" || { echo "FAIL: oom-kill line missing" >&2; exit 1; }
if grep -q "unrelated kernel message" "$RUNNER" || grep -q "EXT4-fs" "$RUNNER" || grep -q "USB device" "$RUNNER"; then
  echo "FAIL: unfiltered kernel log lines leaked into runner.txt:" >&2
  cat "$RUNNER" >&2
  exit 1
fi
echo "PASS: keep_task_evidence filters kernel log to OOM lines only"
