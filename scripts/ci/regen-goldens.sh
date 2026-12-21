#!/usr/bin/env bash
# Regenerate the parity goldens of a landing train at its tip, check that
# every change is one a car made on purpose, and commit them on the tip.
#
#   scripts/ci/regen-goldens.sh MAIN TIP [NAME=]CAR_HEAD...
#
# Run it in a clean checkout of TIP, the train's commits replayed on MAIN.
# Each CAR_HEAD is the head of one car as it was reviewed, in train order;
# NAME (such as #123) labels it in the result. Where two cars conflict in
# tests/parity/golden/**, the train may take either side: the regenerated
# goldens replace them.
#
# The steps:
#  1. Build og at the tip (or use OG, an og built from the tip).
#  2. Run every parity case with PARITY_REGEN=1, so each case whose output
#     differs from its golden gets the new output.
#  3. Collect the goldens a car or the train changed, at MAIN and at each
#     car's merge base and head.
#  4. Offer the claimed text (below) as the golden where the harness accepts
#     it for og's output, for example where only a masked timestamp differs.
#     Then run the regenerated cases again: they must agree.
#  5. The claim check, og dev golden-claims: replay each car's own golden diff
#     (its merge base with MAIN to its head) on MAIN's goldens, and require
#     the regenerated goldens to equal the result. See
#     rust/crates/og-dev/src/golden_claims.rs for the rule.
#  6. On a pass, commit the regenerated goldens on the tip as GeiserX.
#
# The JSON result goes to stdout, the progress to stderr. Exit 0: the check
# passed (HEAD is the new commit, or TIP when nothing changed). Exit 1: the
# check failed; the regenerated goldens stay staged and uncommitted. Exit 2:
# a usage, build or harness error.
set -euo pipefail
export LC_ALL=C

die() { echo "regen-goldens: $*" >&2; exit 2; }
say() { echo "regen-goldens: $*" >&2; }

[ "$#" -ge 3 ] || die "usage: scripts/ci/regen-goldens.sh MAIN TIP [NAME=]CAR_HEAD..."
ROOT=$(git rev-parse --show-toplevel) || die "not in a git checkout"
cd "$ROOT"
GOLDEN=tests/parity/golden

MAIN=$(git rev-parse --verify --quiet "$1^{commit}") || die "MAIN $1 is not a commit"
TIP=$(git rev-parse --verify --quiet "$2^{commit}") || die "TIP $2 is not a commit"
shift 2
[ "$(git rev-parse HEAD)" = "$TIP" ] || die "HEAD is not TIP $TIP"
[ -z "$(git status --porcelain --untracked-files=normal)" ] || die "the checkout has changes; run it in a clean checkout of TIP"
git merge-base --is-ancestor "$MAIN" "$TIP" || die "TIP does not contain MAIN"
# An ignored golden would never be staged or checked; tests/parity/.gitignore
# tracks every golden, so one on disk here means a stray ignore rule.
ignored=$(git -c core.quotePath=false status --ignored --porcelain -- "$GOLDEN" | grep -v '/\.DS_Store$' || true)
[ -z "$ignored" ] || die "ignored files under $GOLDEN (remove them or the rule that ignores them):
$ignored"

NAMES=() HEADS=() BASES=()
for car in "$@"; do
  if [[ "$car" == *=* ]]; then name=${car%%=*} rev=${car#*=}; else name=$car rev=$car; fi
  head=$(git rev-parse --verify --quiet "$rev^{commit}") || die "car $car is not a commit (fetch it first)"
  base=$(git merge-base "$MAIN" "$head") || die "car $car shares no history with MAIN"
  NAMES+=("$name") HEADS+=("$head") BASES+=("$base")
done

WORK=$(mktemp -d "${TMPDIR:-/tmp}/regen-goldens.XXXXXX")
trap 'rm -rf "$WORK"' EXIT
# The physical path: the Yleaf cases write their working directory, and the
# harness masks it only when it is the path og sees (macOS: /private/var).
WORK=$(cd "$WORK" && pwd -P)

# 1. og at the tip.
start=$SECONDS
if [ -z "${OG:-}" ]; then
  say "building og at ${TIP:0:12}"
  cargo build --release --locked --manifest-path rust/Cargo.toml -p og >&2 || die "cargo build failed"
  OG="${CARGO_TARGET_DIR:-$ROOT/rust/target}/release/og"
fi
[ -x "$OG" ] || die "OG=$OG is not executable"
OG=$(cd "$(dirname "$OG")" && pwd)/$(basename "$OG")
export OG
build_s=$((SECONDS - start))

# 2. Regenerate every case whose output differs.
start=$SECONDS
rc=0
PARITY_REGEN=1 PARITY_WORK="$WORK/parity" scripts/ci/oracle-diff.sh > "$WORK/regen.log" 2>&1 || rc=$?
[ "$rc" -le 1 ] || { cat "$WORK/regen.log" >&2; die "oracle-diff failed (exit $rc)"; }
awk '$1 == "DIFF" { print $2 }' "$WORK/regen.log" | sort -u > "$WORK/regenerated"
n_regen=$(wc -l < "$WORK/regenerated" | tr -d ' ')
say "$n_regen cases regenerated"

# 3. The goldens the check covers (every one a car or the train changed),
# at MAIN and at each car's merge base and head.
# A file on disk that git add skips (an ignore rule) is listed as well, so
# the check sees it and step 6 refuses to commit without it.
git add -A -- "$GOLDEN"
# on_disk: every golden file in the working tree, except macOS litter.
on_disk() { find "$GOLDEN" -type f ! -name .DS_Store | sed "s|^$GOLDEN/||" | sort; }
# unstaged: the files on disk that the index does not hold.
unstaged() { on_disk | comm -23 - <(git -c core.quotePath=false ls-files -- "$GOLDEN" | sed "s|^$GOLDEN/||" | sort); }
{
  for i in "${!HEADS[@]}"; do git -c core.quotePath=false diff --no-renames --name-only "${BASES[$i]}" "${HEADS[$i]}" -- "$GOLDEN"; done
  git -c core.quotePath=false diff --cached --no-renames --name-only "$MAIN" -- "$GOLDEN"
} | sed "s|^$GOLDEN/||" | { cat; unstaged; } | sort -u > "$WORK/paths"

# tree REV DIR: the goldens of the listed paths at REV; a missing path stays missing.
tree() {
  mkdir -p "$2"
  git -c core.quotePath=false ls-tree -r --name-only "$1" -- "$GOLDEN" | sed "s|^$GOLDEN/||" | sort | comm -12 - "$WORK/paths" |
    sed "s|^|$GOLDEN/|" > "$WORK/have"
  local have=() p
  while IFS= read -r p; do have+=("$p"); done < "$WORK/have"
  if [ "${#have[@]}" -gt 0 ]; then
    git archive --format=tar "$1" -- "${have[@]}" | tar -x -C "$2"
  fi
}
tree "$MAIN" "$WORK/t/main"
mkdir -p "$WORK/t/main/$GOLDEN"
args=()
for i in "${!HEADS[@]}"; do
  tree "${BASES[$i]}" "$WORK/t/base$i"
  tree "${HEADS[$i]}" "$WORK/t/head$i"
  args+=(--car "${NAMES[$i]}" "$WORK/t/base$i/$GOLDEN" "$WORK/t/head$i/$GOLDEN")
done
claims() {
  "$OG" dev golden-claims --main "$WORK/t/main/$GOLDEN" --regen "$ROOT/$GOLDEN" --paths "$WORK/paths" \
    "${args[@]}" "$@"
}
# case_of PATH: TOOL/CASE of a golden path.
case_of() { printf '%s\n' "$1" | cut -d/ -f1-2; }

# 4. A golden may differ from the cars' claimed text E only in what its
# compare kind ignores, such as a timestamp a mask hides: a regenerated golden
# holds og's whole output, and a golden that passed may hold one car's side of
# a conflict. Where E differs from it, try E as the golden: the harness keeps
# it when it accepts E for og's output. Then every case run again must agree.
awk -F'\t' '!/^[[:space:]]*(#|$)/ { print $1 "/" $2 }' tests/parity/cases.tsv | sort -u > "$WORK/cases"
rc=0
claims --write-expected "$WORK/expected" > /dev/null 2>&1 || rc=$?
[ "$rc" -le 1 ] || die "og dev golden-claims --write-expected failed (exit $rc)"
: > "$WORK/swapped"
: > "$WORK/refused"
while IFS= read -r p; do
  grep -Fxq "$(case_of "$p")" "$WORK/cases" || continue
  [ -f "$WORK/expected/$p" ] && [ -f "$GOLDEN/$p" ] || continue
  cmp -s "$WORK/expected/$p" "$GOLDEN/$p" && continue
  mkdir -p "$(dirname "$WORK/r/$p")"
  cp "$GOLDEN/$p" "$WORK/r/$p"
  cp "$WORK/expected/$p" "$GOLDEN/$p"
  printf '%s\n' "$p" >> "$WORK/swapped"
done < "$WORK/paths"
# The cases to run again: each one regenerated or offered the claimed text.
{ cat "$WORK/regenerated"; while IFS= read -r p; do case_of "$p"; done < "$WORK/swapped"; } | sort -u > "$WORK/again-cases"
if [ -s "$WORK/again-cases" ]; then
  again=()
  while IFS= read -r c; do again+=("$c"); done < "$WORK/again-cases"
  rc=0
  PARITY_WORK="$WORK/again" scripts/ci/oracle-diff.sh "${again[@]}" > "$WORK/again.log" 2>&1 || rc=$?
  [ "$rc" -le 1 ] || { cat "$WORK/again.log" >&2; die "oracle-diff failed (exit $rc)"; }
  if [ "$rc" -eq 1 ]; then
    # Put og's output back in each case that refused E; a case that
    # differs with no claimed text in it gives a different output each run.
    awk '$1 == "DIFF" { print $2 }' "$WORK/again.log" | sort -u > "$WORK/refused"
    back=()
    while IFS= read -r c; do
      n=0
      while IFS= read -r p; do
        [ "$(case_of "$p")" = "$c" ] || continue
        cp "$WORK/r/$p" "$GOLDEN/$p"
        n=$((n + 1))
      done < "$WORK/swapped"
      [ "$n" -gt 0 ] || { grep -v '^ok ' "$WORK/again.log" >&2; die "case $c still differs after it was regenerated: is its output stable?"; }
      back+=("$c")
    done < "$WORK/refused"
    rc=0
    PARITY_WORK="$WORK/again2" scripts/ci/oracle-diff.sh "${back[@]}" > "$WORK/again2.log" 2>&1 || rc=$?
    [ "$rc" -eq 0 ] || { grep -v '^ok ' "$WORK/again2.log" >&2; die "the regenerated cases still differ: is the output stable?"; }
  fi
  say "$(wc -l < "$WORK/swapped" | tr -d ' ') goldens offered the claimed text, $(wc -l < "$WORK/refused" | tr -d ' ') cases refused it"
fi
regen_s=$((SECONDS - start))

# 5. The claim check on the goldens as they now stand.
start=$SECONDS
git add -A -- "$GOLDEN"
unstaged | comm -23 - "$WORK/paths" > "$WORK/late"
[ ! -s "$WORK/late" ] || die "goldens appeared after step 3: $(paste -sd' ' "$WORK/late")"
notes=(--note "main=$MAIN" --note "tip=$TIP" --note "build_seconds=$build_s" --note "regen_seconds=$regen_s"
  --note "regenerated=$(paste -sd, "$WORK/regenerated")")
rc=0
claims "${notes[@]}" > "$WORK/claims.json" || rc=$?
cat "$WORK/claims.json"
[ "$rc" -le 1 ] || die "og dev golden-claims failed (exit $rc)"
say "claim check $((SECONDS - start)) s; build ${build_s} s, regenerate ${regen_s} s"
if [ "$rc" -eq 1 ]; then
  say "FAIL: the regenerated goldens are staged and not committed"
  exit 1
fi

# 6. One commit on the tip, as GeiserX.
unstaged > "$WORK/unstaged"
if [ -s "$WORK/unstaged" ]; then
  say "FAIL: git add skips these goldens (an ignore rule), so the commit would leave them out: $(paste -sd' ' "$WORK/unstaged")"
  exit 1
fi
if git diff --cached --quiet -- "$GOLDEN"; then
  say "pass: the tip's goldens were already right; nothing to commit"
  exit 0
fi
list=$(printf '%s, ' "${NAMES[@]}")
msg="test(parity): regenerate goldens for the train at ${TIP:0:12}

Cars: ${list%, }
Regenerated cases: $(paste -sd' ' "$WORK/regenerated")
Claim check: every golden change is one a car made."
GIT_AUTHOR_NAME=GeiserX GIT_AUTHOR_EMAIL=9169332+GeiserX@users.noreply.github.com \
  GIT_COMMITTER_NAME=GeiserX GIT_COMMITTER_EMAIL=9169332+GeiserX@users.noreply.github.com \
  git commit -q --no-verify -m "$msg" -- "$GOLDEN"
say "pass: committed $(git rev-parse HEAD)"
