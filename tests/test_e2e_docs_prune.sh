#!/usr/bin/env bash
# The E2E reuse rule (scripts/ci/e2e-scope.sh reuse) lets a batch tip skip
# its legs when only pages under docs/ or fragments under changelog.d/
# changed, never a page the cases read (DOCS_READ). It holds because every
# job whose result a reuse stands in for runs `e2e-scope.sh prune .` right
# after its checkout: only the DOCS_READ pages stay, so a case that reads
# another page fails, and a run that passed never saw one. This test holds:
#   1. DOCS_READ: each page is a tracked regular file.
#   2. prune: in a scratch checkout, it deletes every other file and symlink
#      under docs/ and changelog.d/ (untracked ones, a listed page that is a
#      symlink, docs/ itself as a symlink) and nothing else, and its message
#      names the list.
#   3. A leg: the step as e2e.yml runs it, then a planted case. A case that
#      reads a page not listed fails; one that reads a listed page passes;
#      without the step the first one would pass.
#   4. e2e.yml: the step comes right after the checkout of e2e-plan, og, the
#      base leg and the shard legs, runs always, and cannot be made to pass
#      by continue-on-error. Planted copies that break this are refused.
#   5. A change to a DOCS_READ page or to any .gitattributes runs every case
#      on a pull request, and each is in the nightly scope.
# Needs Mike Farah's yq v4, as tests/test_e2e_tip_legs.sh does.
# shellcheck disable=SC2016  # the planted lines are case text, never expanded here
set -uo pipefail
export LC_ALL=C

REPO=$(cd "$(dirname "$0")/.." && pwd)
S="${REPO}/scripts/ci/e2e-scope.sh"
WF="${REPO}/.github/workflows/e2e.yml"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
fails=0
ok()  { echo "ok:   $*"; }
bad() { echo "FAIL: $*"; fails=$((fails + 1)); }
command -v yq > /dev/null || { echo "FAIL: yq (Mike Farah's v4) is needed"; exit 1; }

read -ra LISTED <<< "$(sed -n 's/^DOCS_READ=(\(.*\))$/\1/p' "$S")"
[ "${#LISTED[@]}" -gt 0 ] || { echo "FAIL: no DOCS_READ=(...) line in ${S}"; exit 1; }

# --- 1. DOCS_READ ------------------------------------------------------------
# listed_ok PAGE...: each is a tracked regular file of this checkout.
listed_ok() {
  local p m
  for p in "$@"; do
    m=$(git -C "$REPO" ls-files -s -- "$p" | cut -d' ' -f1)
    [[ $m == 100644 || $m == 100755 ]] || { echo "DOCS_READ lists ${p}, which is not a tracked regular file (${m:-untracked})"; return 1; }
  done
}
if out=$(listed_ok "${LISTED[@]}"); then ok "DOCS_READ: ${#LISTED[@]} tracked regular files"; else bad "$out"; fi
if out=$(listed_ok "${LISTED[@]}" docs/nowhere-yet.md); then bad "a page that is not tracked passed"
else ok "a page that is not tracked: refused (${out})"; fi

# --- 2. prune ----------------------------------------------------------------
# scratch DIR: every tracked file under docs/ and changelog.d/, plus a file
# outside them and e2e-scope.sh, as a checkout has them.
scratch() {
  local d=$1
  rm -rf "$d"; mkdir -p "$d"
  (cd "$REPO" && git ls-files -z -- docs changelog.d scripts/ci/e2e-scope.sh README.md | xargs -0 tar -cf -) | tar -xf - -C "$d"
}
# left DIR: what is left under docs/ and changelog.d/, sorted.
left() { (cd "$1" && find -P docs changelog.d ! -type d 2> /dev/null | sort); }
want=$(printf '%s\n' "${LISTED[@]}" | sort)
C="${T}/co"
scratch "$C"
n_docs=$(cd "$C" && find docs changelog.d ! -type d | wc -l | tr -d ' ')
echo x > "${C}/docs/untracked-note.md"
mkdir -p "${C}/docs/deep/er"; echo x > "${C}/docs/deep/er/page.md"
ln -s "${LISTED[0]#docs/}" "${C}/docs/link-to-listed.md"
ln -s deep "${C}/docs/linked-folder"
if out=$("$S" prune "$C" 2>&1); then
  if [ "$(left "$C")" = "$want" ]; then ok "prune leaves exactly DOCS_READ of ${n_docs} tracked files and 4 planted entries"
  else bad "prune left: $(left "$C" | paste -sd' ' -)"; fi
  if [ -f "${C}/README.md" ] && [ -x "${C}/scripts/ci/e2e-scope.sh" ]; then ok "prune leaves files outside docs/ and changelog.d/"
  else bad "prune deleted a file outside docs/ and changelog.d/"; fi
  if [ ! -e "${C}/docs/deep" ]; then ok "prune removes the folders it empties"; else bad "prune left docs/deep"; fi
  if grep -qF "Kept DOCS_READ (scripts/ci/e2e-scope.sh): ${LISTED[*]}" <<< "$out"; then ok "prune names what it kept"
  else bad "prune said: ${out}"; fi
else
  bad "prune failed: ${out}"
fi
# A listed page that is a symlink goes too: the case then fails.
scratch "$C"
mv "${C}/${LISTED[0]}" "${C}/docs/moved.md"; ln -s moved.md "${C}/${LISTED[0]}"
"$S" prune "$C" > /dev/null 2>&1 || bad "prune failed on a listed page that is a symlink"
if [ ! -e "${C}/${LISTED[0]}" ] && [ ! -L "${C}/${LISTED[0]}" ]; then ok "a listed page that is a symlink: deleted"
else bad "a listed page that is a symlink is still there"; fi
# docs/ itself a symlink: the link goes, and nothing behind it stays reachable.
scratch "$C"
mv "${C}/docs" "${C}/notes"; ln -s notes "${C}/docs"
"$S" prune "$C" > /dev/null 2>&1 || bad "prune failed on docs/ as a symlink"
if [ ! -e "${C}/docs" ] && [ ! -L "${C}/docs" ]; then ok "docs/ as a symlink: deleted"; else bad "docs/ as a symlink is still there"; fi
if out=$("$S" prune "${T}/nowhere" 2>&1); then bad "prune of a missing folder passed"; else ok "prune of a missing folder: refused (${out})"; fi

# --- 3. A leg ----------------------------------------------------------------
# The step as e2e.yml runs it (bash -e, in the checkout), then a planted case
# that reads one page, as a case reads it.
STEP_SEL='.name == "Keep only the pages the cases read"'
run_step() {  # run_step FILE JOB DIR
  yq -r "explode(.) | .jobs.\"$2\".steps[] | select(${STEP_SEL}) | .run" "$1" > "${T}/step.sh"
  [ -s "${T}/step.sh" ] || return 2
  (cd "$3" && GITHUB_STEP_SUMMARY=/dev/null bash -e "${T}/step.sh") > "${T}/slog" 2>&1
}
case_reads() {  # case_reads DIR PAGE: a case that checks a line of PAGE
  printf '#!/usr/bin/env bash\nset -euo pipefail\nREPO=%q\ngrep -q . "${REPO}/%s"\n' "$1" "$2" > "${T}/zz-case.sh"
  bash "${T}/zz-case.sh" 2> /dev/null
}
unlisted=docs/accuracy.md
git -C "$REPO" ls-files --error-unmatch "$unlisted" > /dev/null 2>&1 || bad "${unlisted} is not tracked: pick another unlisted page"
scratch "$C"
if case_reads "$C" "$unlisted"; then ok "without the step, a case reading ${unlisted} passes (the plant is live)"
else bad "a case reading ${unlisted} fails even without the step"; fi
for job in e2e-base e2e-shards; do
  scratch "$C"
  if ! run_step "$WF" "$job" "$C"; then bad "${job}: the step failed: $(cat "${T}/slog")"; continue; fi
  if case_reads "$C" "$unlisted"; then bad "${job}: a case reading ${unlisted}, which DOCS_READ does not list, passed"
  else ok "${job}: a case reading ${unlisted}, not listed, fails"; fi
  if case_reads "$C" "${LISTED[0]}"; then ok "${job}: a case reading ${LISTED[0]}, listed, passes"
  else bad "${job}: a case reading the listed ${LISTED[0]} failed"; fi
done

# --- 4. e2e.yml --------------------------------------------------------------
JOBS=(e2e-plan og e2e-base e2e-shards)
check() {
  local f=$1 n=0 j v i
  say() { echo "  $*"; n=$((n + 1)); }
  for j in "${JOBS[@]}"; do
    v=$(yq -r "explode(.) | .jobs.\"$j\".\"continue-on-error\" // \"\"" "$f")
    [ -z "$v" ] || say "the job ${j} has continue-on-error: ${v}"
    i=$(yq -r "explode(.) | .jobs.\"$j\".steps | to_entries | .[] | select(.value | ${STEP_SEL}) | .key" "$f")
    if [ "$i" != 1 ]; then say "the job ${j} does not prune right after its checkout (step '${i}')"; continue; fi
    v=$(yq -r "explode(.) | .jobs.\"$j\".steps[0].uses // \"\"" "$f")
    [[ $v == actions/checkout@* ]] || say "the job ${j} does not start with its checkout (${v})"
    v=$(yq -r "explode(.) | .jobs.\"$j\".steps[1] | [.if // \"\", .\"continue-on-error\" // \"\"] | join(\"|\")" "$f")
    [ "$v" = "|" ] || say "the job ${j} prunes only on a condition, or may fail it: '${v}'"
    v=$(yq -r "explode(.) | .jobs.\"$j\".steps[1].run" "$f")
    [ "$v" = "scripts/ci/e2e-scope.sh prune ." ] || say "the job ${j} prunes with '${v}'"
  done
  [ "$n" -eq 0 ] || { echo "  ${n} rule(s) broken"; return 1; }
}
if out=$(check "$WF" 2>&1); then ok "e2e.yml: e2e-plan, og and every leg prune right after the checkout"
else bad "e2e.yml breaks the rules:"$'\n'"${out}"; fi
yq 'explode(.)' "$WF" > "${T}/base.yml"
i=0
plant() {
  local name=$1 cause=$2 expr=$3 copy out
  i=$((i + 1)); copy="${T}/plant-${i}.yml"
  if ! yq "explode(.) | ${expr}" "$WF" > "$copy" 2> "${T}/err"; then bad "${name}: could not plant: $(cat "${T}/err")"; return; fi
  if cmp -s "${T}/base.yml" "$copy"; then bad "${name}: the plant changed nothing"; return; fi
  if out=$(check "$copy" 2>&1); then bad "${name}: a planted fault passed"
  elif ! grep -qF -- "$cause" <<< "$out"; then bad "${name}: refused, but not for '${cause}': ${out}"
  else ok "${name}: refused"; fi
}
plant "no prune in the shard legs" "e2e-shards does not prune" \
  '.jobs."e2e-shards".steps |= [.[] | select(.name != "Keep only the pages the cases read")]'
plant "no prune in og" "og does not prune" '.jobs.og.steps |= [.[] | select(.name != "Keep only the pages the cases read")]'
plant "no prune in the plan" "e2e-plan does not prune" '.jobs."e2e-plan".steps |= [.[] | select(.name != "Keep only the pages the cases read")]'
plant "prune after the base leg's cases" "e2e-base does not prune right after" \
  '.jobs."e2e-base".steps |= ([.[] | select(.name != "Keep only the pages the cases read")] + [.[] | select(.name == "Keep only the pages the cases read")])'
plant "prune only on a condition" "prunes only on a condition" \
  '(.jobs."e2e-shards".steps[] | select(.name == "Keep only the pages the cases read") | .if) = "github.event_name == '"'"'schedule'"'"'"'
plant "prune with continue-on-error" "prunes only on a condition, or may fail it" \
  '(.jobs."e2e-base".steps[] | select(.name == "Keep only the pages the cases read") | ."continue-on-error") = true'
plant "a leg with continue-on-error" "has continue-on-error" '.jobs."e2e-shards"."continue-on-error" = true'
plant "a prune that does nothing" "prunes with 'true'" \
  '(.jobs.og.steps[] | select(.name == "Keep only the pages the cases read") | .run) = "true"'

# --- 5. What runs every case ---------------------------------------------------
all=$("${REPO}/scripts/ci/e2e-shards.sh" plan 1 | cut -f2 | sort)
scope=$("$S" scope)
in_scope() { local p=$1 g; while IFS= read -r g; do
  # shellcheck disable=SC2053  # g is a glob on purpose
  [[ $p == $g ]] && return 0; done <<< "$scope"; return 1; }
for p in "${LISTED[@]}" .gitattributes tests/parity/.gitattributes docs/.gitattributes changelog.d/.gitattributes; do
  printf '%s\n' "$p" > "${T}/changed"
  got=$("$S" select "${T}/changed" 2> /dev/null | sort)
  if [ -n "$got" ] && [ "$got" = "$all" ]; then ok "a change to ${p} runs every case"
  else bad "a change to ${p} runs $(grep -c . <<< "$got") of $(grep -c . <<< "$all") cases"; fi
  if in_scope "$p"; then ok "${p} is in the nightly scope"; else bad "${p} is not in the nightly scope"; fi
done
printf '%s\n' "$unlisted" > "${T}/changed"
got=$("$S" select "${T}/changed" 2> /dev/null)
if [ -z "$got" ]; then ok "a change to ${unlisted}, which no case reads, runs nothing"; else bad "${unlisted} runs: ${got}"; fi

[ "$fails" -eq 0 ] || { echo "${fails} failure(s)"; exit 1; }
echo "All DOCS_READ prune checks passed."
