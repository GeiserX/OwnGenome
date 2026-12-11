#!/usr/bin/env bash
# scripts/ci/check-outside-urls.sh and tests/fixtures/outside-urls.tsv: the
# real tree passes, and the check is red on a new outside URL with no row, a
# new `og setup install --FLAG` with no row, a stale row, a bad class, a
# mirrored URL row with no mirror source, and an installer flag marked
# mirrored whose sha256 pin moved with no fetch/sha256-PIN row in
# mirrors.tsv, or whose pin is mirrored at another path (og setup reads
# fetch/sha256-PIN only). Each red case starts from a small fixture that passes (the
# control), so the one change it makes is what turns it red.
set -uo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
C="${REPO}/scripts/ci/check-outside-urls.sh"
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
failed=0
ok() { echo "PASS: $1"; }
no() { echo "FAIL: $1"; failed=1; }

# --- the real tree --------------------------------------------------------------
if out=$("$C" 2>&1); then ok "the real tree: $(tail -n 1 <<< "$out")"; else echo "$out"; no "the real tree passes"; fi

# --- a fixture ------------------------------------------------------------------
PIN=$(printf '%064d' 7) NEWPIN=$(printf '%064d' 8)
fixture() {
  mkdir -p "${T}/f"
  # shellcheck disable=SC2016  # the case text keeps its variables
  printf '%s\n' 'curl -o a.tgz "https://up.test/v${X_VERSION}/a.tgz"' \
    'og setup install --foo' 'echo "see https://example.test/doc"' > "${T}/f/case.sh"
  printf 'X_VERSION=1.2\nFOO_SHA256=%s\n' "$PIN" > "${T}/f/versions.env"
  printf 'id\tinstallers\tsteps\tpath\tparts\turl\tcheck\tvalue\tbytes\tlicence\tinstalled\n' > "${T}/f/sources.tsv"
  # shellcheck disable=SC2016
  printf 'foo_data\tfoo\t01\tdownloads/foo.tgz\t\thttps://foo.test/foo.tgz\tsha256\t${FOO_SHA256}\t5\tx\t-\n' >> "${T}/f/sources.tsv"
  {
    printf 'path\tsha256\tbytes\tsource\tassets\tcases\n'
    printf 'case/a.tgz\t%s\t5\thttps://up.test/v1.2/a.tgz\tmirror-%s-a.tgz\tx-1\n' "$(printf '%064d' 1)" "$(printf '%012d' 1)"
    printf 'fetch/sha256-%s\t%s\t5\thttps://foo.test/foo.tgz\tmirror-%s-foo.tgz\tx-1\n' "$PIN" "$PIN" "${PIN:0:12}"
  } > "${T}/f/mirrors.tsv"
  {
    printf 'match\tclass\twhy\n'
    # shellcheck disable=SC2016
    printf 'https://up.test/v${X_VERSION}/\tmirrored\tthe case archive\n'
    printf 'setup:--foo\tmirrored\tfoo data\n'
    printf 'https://example.test/\ttext\ta link in a message\n'
  } > "${T}/f/list.tsv"
}
# chk NAME: the check over the fixture; RC and $T/NAME.out.
chk() {
  RC=0
  OUTSIDE_FILES="${T}/f/case.sh" OUTSIDE_LIST="${T}/f/list.tsv" MIRROR_LIST="${T}/f/mirrors.tsv" \
    OUTSIDE_SOURCES="${T}/f/sources.tsv" OUTSIDE_VERSIONS="${T}/f/versions.env" "$C" > "${T}/$1.out" 2>&1 || RC=$?
}
# red NAME DESC TEXT: the check is red, and says TEXT.
red() {
  chk "$1"
  if [ "$RC" -ne 0 ] && grep -q -- "$3" "${T}/$1.out"; then ok "red: $2"; else cat "${T}/$1.out"; no "red: $2"; fi
}

fixture; chk control
if [ "$RC" -eq 0 ] && grep -q '2 URLs and 1 installer flags' "${T}/control.out"; then ok "control: the fixture passes"
else cat "${T}/control.out"; no "control: the fixture passes"; fi

fixture; echo 'curl -O https://new.test/data.vcf.gz' >> "${T}/f/case.sh"
red new-url "a new outside URL with no row" 'https://new.test/data.vcf.gz is a download from outside the fixture release with no row'

fixture; echo 'og setup install --bar' >> "${T}/f/case.sh"
red new-flag "a new installer flag with no row" 'og setup install --bar downloads what'

fixture; printf 'https://gone.test/\tlive\tnothing reads it now\n' >> "${T}/f/list.tsv"
red stale "a row that matches nothing any more" 'https://gone.test/ matches nothing'

fixture; printf 'https://new.test/\tcached\tno such class\n' >> "${T}/f/list.tsv"; echo 'curl https://new.test/x' >> "${T}/f/case.sh"
red class "a row with a class that does not exist" "class must be mirrored"

fixture; sed -i.bak '/up.test/d' "${T}/f/mirrors.tsv"
red no-source "a mirrored URL row with no source in mirrors.tsv" 'no source in .* starts with https://up.test/v1.2/'

fixture; printf 'X_VERSION=1.2\nFOO_SHA256=%s\n' "$NEWPIN" > "${T}/f/versions.env"
red moved-pin "an installer flag marked mirrored whose pin moved with no fetch/ row" "foo_data (sha256 FOO_SHA256=${NEWPIN}) has no fetch/sha256-${NEWPIN} row"

fixture; sed -i.bak "s|^fetch/sha256-${PIN}|case/foo.tgz|" "${T}/f/mirrors.tsv"
red case-path "an installer pin whose mirror row has the right sha256 at a case/ path, not fetch/sha256-PIN" "foo_data (sha256 FOO_SHA256=${PIN}) has no fetch/sha256-${PIN} row"

fixture; printf 'https://new.test/\tunmirrored\ta fixed file, not mirrored yet\n' >> "${T}/f/list.tsv"; echo 'curl https://new.test/x' >> "${T}/f/case.sh"
chk unmirrored
if [ "$RC" -eq 0 ] && grep -q '::warning::.*https://new.test/ is a fixed download not mirrored yet' "${T}/unmirrored.out"; then
  ok "an unmirrored row passes with a warning"
else cat "${T}/unmirrored.out"; no "an unmirrored row passes with a warning"; fi

exit "$failed"
