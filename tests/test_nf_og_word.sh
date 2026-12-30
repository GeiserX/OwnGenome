#!/usr/bin/env bash
# Nextflow keys a task on each file of bin/ whose name is a word of the task's
# script, comments and messages included. bin/og changes in every release. So a
# task that holds the word og and does not call og runs again after every
# upgrade, with every task after it: such a comment in VEP_CLINVAR_NORM would
# have made VEP run again each time. Write the comment above the script, as //.
#
# Every process that has og as a word in its script must call it.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0

# words FILE...: "PROCESS calls" or "PROCESS FILE:LINE: TEXT" for each process
# whose script holds the word. Its delimiters are those of Nextflow's TaskHasher.
words() {
  awk '
    function done() { if (name != "" && first != "") print name, (calls ? "calls" : first); name = "" }
    FNR == 1 { done() }
    /^process [A-Za-z0-9_]+ *\{/ { done(); name = $2; in_script = calls = text = 0; first = "" }
    /^}/ { done() }
    name == "" { next }
    !text && /^ *(script|shell|exec): *$/ { in_script = 1; next }
    !text && /^ *stub: *$/ { in_script = 0 }
    !in_script { next }
    !text && /^ *\/\// { next }
    {
      line = $0
      n = gsub(/"""|\047\047\047/, "&", line)
      if (n % 2) text = !text
      if (!match(" " $0 " ", /[][ \t(){};&|<>`]og[][ \t(){};&|<>`]/)) next
      if (first == "") { first = $0; sub(/^ +/, "", first); first = FILENAME ":" FNR ": " first }
      if ($0 ~ /^ *#/) next
      if ($0 ~ /(^|[|;&{!`]|\$\(|[ \t](then|do|else|if|while))[ \t]*og[ \t]/) calls = 1
    }
    END { done() }
  ' "$@"
}

mapfile -t FILES < <(git -C "$REPO" ls-files '*.nf')
found=$(cd "$REPO" && words "${FILES[@]}")
callers=$(grep -c ' calls$' <<< "$found" || true)
others=$(grep -v ' calls$' <<< "$found" || true)
if [ -n "$others" ]; then
  echo "FAIL: these processes hold the word og in their script and do not call og:"
  printf '%s\n' "$others" | sed 's/^/  /'
  FAILS=$((FAILS + 1))
else
  echo "ok:   no script holds the word og without calling og"
fi
if [ "$callers" -ge 60 ]; then
  echo "ok:   ${callers} processes call og"
else
  echo "FAIL: only ${callers} processes were seen to call og: this test no longer reads the scripts"
  FAILS=$((FAILS + 1))
fi

# case WANT SCRIPT-LINE: a process with that line in its script.
case_of() {
  local want=$1 got
  printf 'process P {\n    script:\n    // og here is not part of the script\n    """\n    %s\n    """\n\n    stub:\n    """\n    # og\n    """\n}\n' "$2" > "${WORK}/p.nf"
  got=$(words "${WORK}/p.nf")
  case "$got" in "") got=none ;; "P calls") got=calls ;; *) got=word ;; esac
  if [ "$got" = "$want" ]; then
    echo "ok:   ${want}: $2"
  else
    echo "FAIL: '$2' reads as ${got}, want ${want}"
    FAILS=$((FAILS + 1))
  fi
}
case_of word '# Kept in the name so og lookup knows it'
case_of word 'echo "counting the motif (og str motif)"'
case_of none 'cat og_tree.txt /pgp-bin/og.log > out'
# shellcheck disable=SC2016  # the text of a module, not a command
case_of calls 'x=\$(og --tree-hash)'
case_of calls 'zcat in.gz | og pgx refblock-fill > out'
case_of calls 'if [ -s a ]; then og cache verify a; fi'

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "PASS: only the tasks that call og are keyed on bin/og"
