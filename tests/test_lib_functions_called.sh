#!/usr/bin/env bash
# Every function scripts/lib/*.sh defines has a caller in production code.
#
# A helper nothing calls is dead weight: a reader has to learn it, and it
# keeps passing its own tests while the code it once served moved on. A
# helper only a test calls is dead in production the same way, so tests do
# not count as callers.
#
# A definition is a shell function line in scripts/lib/*.sh: `name() {`,
# `name() (`, `function name {` or `function name() {`. An awk function
# inside a quoted awk program takes arguments (`function f(x) {`), so it
# does not match. A call is the name as a whole word on a line of tracked
# shell code outside a tests/ directory and outside its definition line:
# *.sh, *.bash, *.nf, *.config, *.yml, *.yaml and extensionless files with
# a sh or bash #! line. These do not count: a comment (from a # outside
# quotes that starts the line or follows a space, or a // that starts a
# line), a variable ($name, ${name}), an assignment (name=), another
# definition (name() or function name), a
# path or flag part (/name, .name, -name, name-x), and any prose or Rust
# file (docs and the Rust ports of these helpers share their names).
#
# Checks:
#   1. a planted tree fails and names exactly its uncalled helpers: one
#      nothing names, one only a test calls, one only a comment names, one
#      only docs and Rust name, one only a variable shares, and one defined
#      with `function name {` in two files (each definition is not the
#      other's caller); and it does not name its called ones (a script call,
#      a call after a quoted #, a call from another helper in the same file,
#      a call from a workflow, from a Nextflow module and from an
#      extensionless #! script in a dotted directory);
#   2. the same tree with an allow-list entry for an uncalled helper passes
#      that helper;
#   3. a tree with no helper at all fails (the parser saw nothing);
#   4. this checkout passes.
#
# Run: bash tests/test_lib_functions_called.sh [REPO]   (REPO defaults to this checkout)
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
ROOT=${1:-"$REPO"}
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# Helpers called only in a way the scan cannot see, three words per entry:
#   name 'why the scan misses the call' path/of/the/caller.sh
# Empty today, and keep it as short as the truth allows: an indirect call
# (trap name EXIT, bash -c 'name', export -f name, cmd=name; "$cmd") still
# writes the name as a word, so the scan already sees it. Only a name built
# at run time ("${prefix}_x") would need an entry.
ALLOWED=(
)

# uncalled ROOT [ALLOWED_NAME...]: prints `UNCALLED name (file:line)` for each
# function of ROOT/scripts/lib/*.sh with no call site, skipping the names
# given; returns 1 when it printed one, or when it found no function at all.
uncalled() {
  local root=$1; shift
  local allowed=" $* " defs files name loc found=0 missing=0
  defs=$(cd "$root" && git ls-files -- 'scripts/lib/*.sh' | while IFS= read -r f; do
    awk -v f="$f" '
      match($0, /^[[:space:]]*[A-Za-z_][A-Za-z0-9_]*[[:space:]]*\(\)[[:space:]]*[{(]/) ||
      match($0, /^[[:space:]]*function[[:space:]]+[A-Za-z_][A-Za-z0-9_]*[[:space:]]*(\(\)[[:space:]]*[{(]|\{)/) {
        s = substr($0, RSTART, RLENGTH)
        sub(/^[[:space:]]*(function[[:space:]]+)?/, "", s)
        sub(/[^A-Za-z0-9_].*$/, "", s)
        print s, f ":" NR
      }' "$f"
  done)
  [ -n "$defs" ] || { echo "UNCALLED none: no function found in scripts/lib/*.sh"; return 1; }
  # Tracked shell code outside any tests/ directory.
  files="${WORK}/files"
  (cd "$root" && git -c core.quotePath=false ls-files) | grep -Ev '(^|/)tests/' | while IFS= read -r f; do
    case "${f##*/}" in
      *.sh|*.bash|*.nf|*.config|*.yml|*.yaml) printf '%s\n' "$f" ;;
      *.*) ;;
      *) [ -f "${root}/${f}" ] && head -n 1 "${root}/${f}" | grep -E '^#!.*[/ ](ba)?sh([[:space:]]|$)' > /dev/null && printf '%s\n' "$f" ;;
    esac
  done > "$files"
  # Every line of that code naming any of the functions, in one pass. git
  # grep exits 1 for a batch with no match, so its status says nothing here.
  hits="${WORK}/hits"
  awk '{ print $1 }' <<< "$defs" | sort -u > "${WORK}/names"
  (cd "$root" && tr '\n' '\0' < "$files" | xargs -0 -r git grep -n -w -F -f "${WORK}/names" --) > "$hits" 2> /dev/null || true
  while read -r name loc; do
    found=$((found + 1))
    case "$allowed" in *" ${name} "*) continue ;; esac
    if ! awk -v name="$name" -v def="$loc" '
        # The line up to its first # outside quotes that starts a word.
        function code(s,   out, i, c, q, prev) {
          out = ""; q = ""; prev = " "
          for (i = 1; i <= length(s); i++) {
            c = substr(s, i, 1)
            if (q == "") {
              if (c == "\\") { out = out c substr(s, i + 1, 1); i++; prev = "x"; continue }
              if (c == "#" && prev ~ /[[:space:]]/) break
              if (c == "\047" || c == "\"") q = c
            } else if (q == "\"" && c == "\\") { out = out c substr(s, i + 1, 1); i++; continue }
            else if (c == q) q = ""
            out = out c; prev = c
          }
          return out
        }
        {
          i = index($0, ":"); j = index(substr($0, i + 1), ":")
          if (substr($0, 1, i + j - 1) == def) next
          line = substr($0, i + j + 1)
          if (line ~ /^[[:space:]]*(#|\/\/)/) next
          line = code(line)
          rest = line; pos = 0
          while ((k = index(rest, name)) > 0) {
            at = pos + k
            head = substr(line, 1, at - 1)
            before = at > 1 ? substr(line, at - 1, 1) : ""
            after = substr(rest, k + length(name))
            rest = substr(rest, k + length(name)); pos = at + length(name) - 1
            if (before ~ /[A-Za-z0-9_$\/.{-]/) continue
            if (after ~ /^[A-Za-z0-9_=-]/) continue
            if (after ~ /^[[:space:]]*\(\)/) continue
            if (head ~ /(^|[[:space:];&|({])function[[:space:]]+$/) continue
            found = 1; exit
          }
        }
        END { exit !found }' "$hits"; then
      echo "UNCALLED ${name} (${loc})"
      missing=$((missing + 1))
    fi
  done <<< "$defs"
  [ "$found" -gt 0 ] || { echo "UNCALLED none: no function found"; return 1; }
  [ "$missing" -eq 0 ]
}

allowed_names() {
  local i
  for ((i = 0; i < ${#ALLOWED[@]}; i += 3)); do printf '%s\n' "${ALLOWED[i]}"; done
}

# 1. A planted tree.
T="${WORK}/tree"
mkdir -p "${T}/scripts/lib" "${T}/tests" "${T}/docs" "${T}/rust/src" "${T}/modules/m" "${T}/.github/workflows"
g() { git -C "$T" -c user.name=t -c user.email=t@example.invalid "$@"; }
g init -q
cat > "${T}/scripts/lib/helpers.sh" <<'SH'
#!/usr/bin/env bash
used() { echo used; }
inner() { echo inner; }
outer() { inner; }
function from_yaml { echo yaml; }
from_nf() ( echo nf )
from_hook() { echo hook; }
never() { echo never; }
only_test() { echo test; }
function only_comment() { echo comment; }
only_docs() { echo docs; }
only_var() { echo var; }
quoted_hash() { echo quoted; }
function twice_defined { :; }
SH
printf '#!/usr/bin/env bash\nfunction twice_defined { :; }\n' > "${T}/scripts/lib/other.sh"
cat > "${T}/scripts/run.sh" <<'SH'
#!/usr/bin/env bash
. scripts/lib/helpers.sh
used
x=$(outer)
# only_comment is no longer needed here
echo "$x" # only_comment
only_var=1; echo "$only_var ${only_var}" ./only_var --only_var
printf ' # marker'; quoted_hash
SH
printf 'jobs:\n  a:\n    steps:\n      - run: from_yaml\n' > "${T}/.github/workflows/w.yml"
mkdir -p "${T}/.hooks"
printf '#!/bin/sh\nfrom_hook\n' > "${T}/.hooks/pre-commit"
printf 'process M {\n    // never\n    script:\n    """\n    from_nf\n    """\n}\n' > "${T}/modules/m/main.nf"
printf '#!/usr/bin/env bash\nonly_test\nnever\n' > "${T}/tests/test_x.sh"
printf 'Call only_docs, then never.\n' > "${T}/docs/x.md"
printf 'pub fn only_docs() {}\nfn never() { only_docs(); }\n' > "${T}/rust/src/lib.rs"
g add -A
want=$(printf '%s\n' never only_comment only_docs only_test only_var twice_defined twice_defined)
if out=$(uncalled "$T"); then
  fail "a planted tree with uncalled helpers passes"
else
  got=$(sed -n 's/^UNCALLED \([^ ]*\) .*/\1/p' <<< "$out" | sort)
  if [ "$got" = "$want" ]; then pass "a planted tree names exactly its uncalled helpers"
  else fail "a planted tree names exactly its uncalled helpers: want [$(tr '\n' ' ' <<< "$want")], got [$(tr '\n' ' ' <<< "$got")]: ${out}"; fi
  if grep -q 'UNCALLED never (scripts/lib/helpers.sh:8)' <<< "$out"; then pass "the report names the definition line"
  else fail "the report names the definition line: ${out}"; fi
fi

# 2. An allow-list entry passes its helper.
if out=$(uncalled "$T" never only_comment only_docs only_test only_var twice_defined); then pass "allow-listed helpers pass"
else fail "allow-listed helpers pass: ${out}"; fi

# 3. No helper at all.
g rm -qf scripts/lib/helpers.sh scripts/lib/other.sh
if out=$(uncalled "$T"); then fail "a tree with no helper fails: ${out}"
else pass "a tree with no helper fails (the parser saw nothing)"; fi

# 4. This checkout.
for ((i = 0; i < ${#ALLOWED[@]}; i += 3)); do
  if ! grep -qwF -- "${ALLOWED[i + 2]}" < <(cd "$ROOT" && git ls-files); then
    fail "allow-list entry ${ALLOWED[i]}: ${ALLOWED[i + 2]} is not a tracked file"
  fi
done
mapfile -t names < <(allowed_names)
if out=$(uncalled "$ROOT" "${names[@]}"); then pass "every scripts/lib/*.sh function in this checkout has a caller"
else fail "every scripts/lib/*.sh function in this checkout has a caller (or an allow-list entry):"; echo "$out"; fi

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "all checks passed"
