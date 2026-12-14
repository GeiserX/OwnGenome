#!/usr/bin/env bash
# A job with a strategy.matrix whose name: does not use the matrix gets the
# matrix values appended by GitHub: "e2e base" with matrix job [base] shows as
# the check "e2e base (base)". scripts/ci/check-release.sh asks for jobs by
# their exact names, so such a name hides the job from the release gate. Every
# job in .github/workflows/*.yml that has a matrix and a name must use
# ${{ matrix. in that name. The check runs first against a planted workflow
# with the fault, and must refuse it.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
ok()  { echo "ok:   $*"; }
bad() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }

# offenders FILE...: print FILE<TAB>JOB<TAB>NAME for each job with a matrix
# and a name that does not reference the matrix.
offenders() {
  local f
  for f in "$@"; do
    yq -r '.jobs // {} | to_entries[]
      | select(.value.strategy.matrix != null and .value.name != null)
      | select(.value.name | test("\$\{\{ *matrix\.") | not)
      | .key + "\t" + .value.name' "$f" | sed "s|^|${f#"$REPO"/}	|"
  done
}

# --- control: a planted fault is found, a matrix name passes -----------------
cat > "${WORK}/planted.yml" <<'EOF'
on: push
jobs:
  bad:
    name: e2e base
    strategy:
      matrix:
        job: [base]
    runs-on: ubuntu-latest
    steps: [{run: "true"}]
  good:
    name: e2e ${{ matrix.job }}
    strategy:
      matrix:
        job: [base]
    runs-on: ubuntu-latest
    steps: [{run: "true"}]
  unnamed:
    strategy:
      matrix:
        job: [base]
    runs-on: ubuntu-latest
    steps: [{run: "true"}]
EOF
got=$(offenders "${WORK}/planted.yml" | cut -f2- | paste -sd' ' -)
if [ "$got" = "bad	e2e base" ]; then ok "the planted job 'e2e base' with a matrix is found, and only it"
else bad "the planted workflow gave: '${got}'"; fi

# --- the real workflows ------------------------------------------------------
shopt -s nullglob
files=("${REPO}"/.github/workflows/*.yml)
[ "${#files[@]}" -gt 0 ] || bad "no workflow found under .github/workflows"
found=$(offenders "${files[@]}")
if [ -z "$found" ]; then ok "every named matrix job in ${#files[@]} workflows uses the matrix in its name"
else
  while IFS= read -r row; do bad "a named matrix job does not use the matrix in its name: ${row}"; done <<< "$found"
fi

# The release gate asks for the check "e2e base": the name must render to it.
# GitHub appends " (VALUES)" to a name that does not use the matrix.
name=$(yq -r '.jobs.e2e-base.name' "${REPO}/.github/workflows/e2e.yml")
matrix=$(yq -r '.jobs.e2e-base.strategy.matrix.job | join(", ")' "${REPO}/.github/workflows/e2e.yml")
# shellcheck disable=SC2016 # the literal GitHub expression, not a shell one
ref='${{ matrix.job }}'
case $name in
  *"$ref"*) rendered=${name//"$ref"/$matrix} ;;
  *) rendered="${name} (${matrix})" ;;
esac
if [ "$rendered" = "e2e base" ]; then ok "the e2e-base job renders as the check 'e2e base'"
else bad "the e2e-base job renders as '${rendered}', not 'e2e base' (check-release.sh)"; fi

if [ "$FAILS" -gt 0 ]; then echo "${FAILS} check(s) failed"; exit 1; fi
echo "all checks passed"
