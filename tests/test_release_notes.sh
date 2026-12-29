#!/usr/bin/env bash
# scripts/ci/release-notes.sh on planted trees, then on the real UPGRADING.md.
#   A tag's notes are its "## X.Y.Z" CHANGELOG.md entry, as the tagged commit
#   holds it: the entry ends at the next "## " heading, a heading that only
#   starts with the version (## 1.2.30) is another entry, and relative links
#   point into the tagged tree on GitHub.
#   A tag with no entry, or an empty one, fails and prints no notes.
#   A major (X.0.0) needs "## Upgrading to X.0" in UPGRADING.md, and its
#   notes open with a link to that section; without the section it fails.
#   A REF argument reads another commit, so notes can be checked before the
#   tag exists. A minor release (X.Y.0) is not a major: it needs no section
#   and gets no link. "### Upgrading to X.0" is not the section.
#   Notes over 123,000 characters (GitHub takes 125,000 in a Release body, and
#   the release job adds its og binaries paragraph and HG002 section) fail; the
#   limit counts characters, not bytes. Those two additions, run as the
#   workflow has them, fit the 2,000 characters left.
#   The real UPGRADING.md has the 1.0 section the 1.0.0 tag needs, and every
#   "## X.Y.Z" entry of the real CHANGELOG.md at HEAD gives notes that fit, so
#   the pull request that closes a release entry goes red here before the tag.
#   release.yml publishes what this script prints, as a release, not a draft.
set -uo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
NOTES="${REPO}/scripts/ci/release-notes.sh"
T=$(mktemp -d)
E=$(mktemp)
trap 'rm -rf "$T" "$E"' EXIT
fails=0
ok()  { echo "PASS $*"; }
bad() { echo "FAIL $*"; fails=$((fails + 1)); }
# run ARGS...: the script on the planted tree; sets out, err and rc.
run() {
  rc=0
  out=$(GITHUB_REPOSITORY=acme/genome bash "$NOTES" --repo "$T" "$@" 2> "$E") || rc=$?
  err=$(cat "$E")
}
# refused WHAT CAUSE ARGS...: the script fails, names CAUSE and prints no notes.
refused() {
  local what=$1 cause=$2
  shift 2
  run "$@"
  if [ "$rc" != 0 ] && [ -z "$out" ] && grep -qF -- "$cause" <<< "$err"; then
    ok "$what"
  else
    bad "$what (exit ${rc}, stdout '${out}', stderr '${err}')"
  fi
}
# has WHAT TEXT: the last notes hold TEXT on a line of its own.
has() { if grep -qxF -- "$2" <<< "$out"; then ok "$1"; else bad "$1: no line '$2' in: ${out}"; fi; }
lacks() { if grep -qF -- "$2" <<< "$out"; then bad "$1: '$2' is in: ${out}"; else ok "$1"; fi; }
g() { git -C "$T" -c user.name=t -c user.email=t@example.invalid -c tag.gpgSign=false -c commit.gpgSign=false -c core.hooksPath=/dev/null "$@"; }

g init -q
cat > "${T}/CHANGELOG.md" <<'C'
# Changelog

## Unreleased

- Not in any release yet.

## 1.2.30 (2026-12-09)

- Only in 1.2.30.

## 1.2.3 (2026-12-01)

- Fixes the [step 6 page](docs/06-clinvar-screen.md#floor) and keeps [the site](https://example.org/x) and [this anchor](#top).

## 1.2.2

## 1.2.1

- Only in 1.2.1.

## 2.0.0 (2026-12-20)

- The second major.

## 1.1.0 (2026-12-15)

- A minor release.

## Releases

- 0.2.0 to 0.8.2: https://github.com/acme/genome/releases
C
g add -A && g commit -qm "docs: the changelog"
for t in v1.2.3 v1.2.2 v1.2.4 v2.0.0 v1.1.0; do g tag "$t"; done

# A patch release: its own entry, nothing from the entries around it.
run v1.2.3
if [ "$rc" = 0 ]; then ok "v1.2.3 has notes"; else bad "v1.2.3 has notes (exit ${rc}): ${err}"; fi
has "the notes are the entry's line, links into the tagged tree" \
  "- Fixes the [step 6 page](https://github.com/acme/genome/blob/v1.2.3/docs/06-clinvar-screen.md#floor) and keeps [the site](https://example.org/x) and [this anchor](#top)."
lacks "the entry ends at the next heading" "Only in 1.2.1"
lacks "## 1.2.30 is not the entry of 1.2.3" "Only in 1.2.30"
lacks "the heading itself is not in the notes" "## 1.2.3"
lacks "a minor or patch release has no upgrade link" "Upgrading"
first=$(head -n 1 <<< "$out")
if [ "$first" = "- Fixes the [step 6 page](https://github.com/acme/genome/blob/v1.2.3/docs/06-clinvar-screen.md#floor) and keeps [the site](https://example.org/x) and [this anchor](#top)." ]; then ok "the notes start at the entry's first line, not a blank line"; else bad "first line of the 1.2.3 notes: '${first}'"; fi

# A minor release (X.Y.0) is not a major: no UPGRADING.md section is needed and no link is added.
run v1.1.0
if [ "$rc" = 0 ]; then ok "v1.1.0 has notes with no UPGRADING.md at all"; else bad "v1.1.0 has notes (exit ${rc}): ${err}"; fi
has "the minor notes are its entry" "- A minor release."
lacks "a minor release has no upgrade link" "Upgrading"

refused "a tag with no CHANGELOG entry fails" "CHANGELOG.md has no '## 1.2.4' entry" v1.2.4
refused "an empty entry fails" "CHANGELOG.md has no '## 1.2.2' entry" v1.2.2
refused "a tag that does not exist fails" "v9.9.9" v9.9.9
refused "a tag not of the form vMAJOR.MINOR.PATCH fails" "vMAJOR.MINOR.PATCH" 1.2.3

# A major release with no UPGRADING.md, then with only another major's section.
refused "a major with no UPGRADING.md fails" "UPGRADING.md has no '## Upgrading to 2.0' section" v2.0.0
printf '# Upgrading\n\n## Upgrading to 3.0\n\nSteps.\n' > "${T}/UPGRADING.md"
g add UPGRADING.md && g commit -qm "docs: a 3.0 section only"
refused "a major whose UPGRADING.md has no '## Upgrading to 2.0' fails" "UPGRADING.md has no '## Upgrading to 2.0' section" v2.0.0 HEAD
printf '# Upgrading\n\n### Upgrading to 2.0\n\nSteps.\n' > "${T}/UPGRADING.md"
g commit -qam "docs: the 2.0 section one level too deep"
refused "'### Upgrading to 2.0' is not the section" "UPGRADING.md has no '## Upgrading to 2.0' section" v2.0.0 HEAD

# The same major once UPGRADING.md has the section: read through REF before the tag moves.
printf '# Upgrading\n\n## Upgrading to 2.0\n\nWhat changed, then the steps.\n' > "${T}/UPGRADING.md"
g commit -qam "docs: the 2.0 upgrade section"
refused "the tag still reads the tagged commit, not the newer one" "UPGRADING.md has no '## Upgrading to 2.0' section" v2.0.0
run v2.0.0 HEAD
if [ "$rc" = 0 ]; then ok "v2.0.0 at HEAD has notes"; else bad "v2.0.0 at HEAD has notes (exit ${rc}): ${err}"; fi
first=$(sed -n '/[^[:space:]]/{p;q;}' <<< "$out")
want="Upgrading from 1.x? Read [Upgrading to 2.0](https://github.com/acme/genome/blob/v2.0.0/UPGRADING.md#upgrading-to-20): what changed and every step."
if [ "$first" = "$want" ]; then ok "a major's notes open with the link to its UPGRADING.md section"; else bad "first line of the 2.0.0 notes: '${first}'"; fi
has "then the entry" "- The second major."

# The size limit. The notes may hold 123,000 characters, trailing newline
# included: 125,000 for a GitHub Release body, less 2,000 for what the release
# job adds. Each entry is one line of N characters, so its notes are N + 1.
line() { perl -e 'print "- ", "x" x ($ARGV[0] - 2), "\n"' "$1"; }
{
  printf '# Changelog\n\n## 3.1.1\n\n'; line 122999
  printf '\n## 3.1.2\n\n'; line 123000
  printf '\n## 3.1.3\n\n'; line 130000
  # 70,000 two-byte characters: 140,000 bytes, but only 70,003 characters.
  printf '\n## 3.1.4\n\n- '; perl -e 'print "\xc3\xa9" x 70000, "\n"'
} > "${T}/CHANGELOG.md"
g commit -qam "docs: entries around the size limit"
run v3.1.1 HEAD
if [ "$rc" = 0 ] && [ "${#out}" = 122999 ]; then ok "notes of exactly 123,000 characters pass"; else bad "notes of 123,000 characters (exit ${rc}, ${#out} characters): ${err}"; fi
refused "notes of 123,001 characters fail" "are 123001 characters, over the limit of 123000" v3.1.2 HEAD
refused "a 130,000-character entry fails and names its size and the limit" "the notes of v3.1.3 are 130001 characters, over the limit of 123000 (a GitHub Release body holds at most 125000" v3.1.3 HEAD
run v3.1.4 HEAD
if [ "$rc" = 0 ]; then ok "the limit counts characters, not bytes (70,003 characters in 140,003 bytes pass)"; else bad "a 140,003-byte entry of 70,003 characters (exit ${rc}): ${err}"; fi

# release.yml publishes what this script prints for the tag, as a release.
WF="${REPO}/.github/workflows/publish-release.yml"
wf=$(sed 's/^[[:space:]]*//' "$WF")
# shellcheck disable=SC2016 # the lines are workflow text, not shell to expand
for want in 'scripts/ci/release-notes.sh "$TAG" "$SHA" > "${RUNNER_TEMP}/notes.md"' \
            'body_path: ${{ runner.temp }}/approved/notes.md' 'draft: false'; do
  if grep -qxF -- "$want" <<< "$wf"; then ok "release.yml: ${want}"; else bad "release.yml has no line '${want}'"; fi
done
if grep -qE '^draft: *true' <<< "$wf"; then bad "release.yml makes a draft"; else ok "release.yml makes no draft"; fi
# What the job appends after the notes must fit the 2,000-character reserve:
# the og binaries paragraph and the HG002 section. Both shell fragments run
# here as the workflow has them, on fixture inputs as long as real ones, and
# the whole text they append is measured.
S="${T}/suffix"
mkdir -p "${S}/scripts/ci" "${S}/rt"
cp "${REPO}/scripts/ci/hg002-accuracy-chr20.tsv" "${S}/scripts/ci/"
printf '#!/usr/bin/env bash\nprintf "999999999999\\t9\\n"\n' > "${S}/scripts/ci/check-release.sh"
chmod +x "${S}/scripts/ci/check-release.sh"
# fragment: the binaries paragraph after the release-notes.sh line, then the
# run block of the step that writes the HG002 section, each dedented.
awk '
  function emit(line) { if (indent == "") { match(line, /^[[:space:]]*/); indent = RLENGTH } print substr(line, indent + 1) }
  /release-notes\.sh "\$TAG" "\$SHA" > / { bin = 1; indent = ""; next }
  bin { emit($0); if ($0 ~ /^[[:space:]]*\} >> /) bin = 0; next }
  /name: Select the successful HG002 run for the release SHA/ { step = 1; next }
  step && /^[[:space:]]*run: \|$/ { match($0, /^[[:space:]]*/); key = RLENGTH; hg = 1; step = 0; indent = ""; next }
  hg { match($0, /^[[:space:]]*/); if ($0 != "" && RLENGTH <= key) { hg = 0; next } emit($0) }
' "$WF" > "${S}/suffix.sh"
: > "${S}/rt/notes.md"
rc=0
(cd "$S" && RUNNER_TEMP="${S}/rt" GITHUB_OUTPUT="${S}/out" TAG=v100.100.100 \
  SHA=0123456789abcdef0123456789abcdef01234567 REPO=GeiserX/OwnGenome bash -euo pipefail suffix.sh) 2> "$E" || rc=$?
added=$(perl -CSD -0777 -ne 'print length' "${S}/rt/notes.md")
if [ "$rc" = 0 ] && grep -qxF '## og binaries' "${S}/rt/notes.md" && grep -qxF '## HG002 accuracy' "${S}/rt/notes.md"; then
  ok "release.yml's appended sections run on fixture inputs (og binaries and HG002 accuracy)"
else
  bad "release.yml's appended sections did not both run (exit ${rc}): $(cat "$E")"
fi
if [ "$added" -gt 0 ] && [ "$added" -le 2000 ]; then ok "the sections appended after the notes fit the reserve (${added} of 2,000 characters)"; else bad "release.yml appends ${added} characters after the notes, over the 2,000 the limit keeps for it"; fi

# A re-run of the workflow keeps the notes of a release that is already
# published: they can have corrections made by hand. The step runs here as the
# workflow has it, with a stand-in for gh that answers as GitHub does.
K="${T}/keep"
mkdir -p "${K}/bin" "${K}/approved"
step=$(yq -r '.jobs."create-release".steps[] | select(.name == "Keep the notes of a published release") | .run' "$WF")
order=$(yq -r '.jobs."create-release".steps[].name' "$WF" | grep -nxE 'Keep the notes of a published release|Create GitHub Release' | cut -d: -f2 | paste -sd '|' -)
if [ "$order" = "Keep the notes of a published release|Create GitHub Release" ]; then ok "release.yml: the notes are kept before the release is written"; else bad "release.yml: steps in the order '${order}'"; fi
cat > "${K}/bin/gh" <<'SH'
#!/usr/bin/env bash
[ "$*" = "api repos/o/r/releases/tags/v9.9.9" ] || { echo "unexpected: gh $*" >&2; exit 9; }
case $GH_CASE in
  published) jq -n --rawfile body "$GH_BODY" '{draft: false, body: $body}' ;;
  empty) echo '{"draft": false, "body": null}' ;;
  none) echo '{"message": "Not Found", "status": "404"}'; echo "gh: Not Found (HTTP 404)" >&2; exit 1 ;;
  down) echo "gh: Service Unavailable (HTTP 503)" >&2; exit 1 ;;
esac
SH
chmod +x "${K}/bin/gh"
# shellcheck disable=SC2016 # the notes hold these characters as they are
printf 'Corrected by hand: "quotes", $HOME and `code`.\n\nLast line' > "${K}/edited"
printf 'The notes of the tag.\n' > "${K}/tagged"
keep() {  # keep CASE: the step's exit code in rc, the notes it leaves in approved/notes.md
  cp "${K}/tagged" "${K}/approved/notes.md"; rc=0
  (cd "$K" && PATH="${K}/bin:${PATH}" GH_CASE=$1 GH_BODY="${K}/edited" GH_TOKEN=x GITHUB_REPOSITORY=o/r TAG=v9.9.9 RUNNER_TEMP="$K" \
    bash --noprofile --norc -eo pipefail -c "${step:-exit 99}") > "${K}/out" 2>&1 || rc=$?
}
keep published
if [ "$rc" = 0 ] && cmp -s "${K}/edited" "${K}/approved/notes.md" && grep -q '^::notice' "${K}/out"; then ok "a re-run keeps the published notes, and says so"; else bad "a re-run replaces published notes (exit ${rc}): $(cat "${K}/out" "${K}/approved/notes.md")"; fi
for c in none empty; do
  keep "$c"
  if [ "$rc" = 0 ] && cmp -s "${K}/tagged" "${K}/approved/notes.md"; then ok "with ${c/none/no release} the notes of the tag are used"; else bad "notes with case ${c} (exit ${rc}): $(cat "${K}/out")"; fi
done
keep down
if [ "$rc" != 0 ] && [ "$rc" != 99 ]; then ok "a failed lookup stops the job"; else bad "a failed lookup of the release (exit ${rc}) does not stop the job: $(cat "${K}/out")"; fi

# The real page: the 1.0.0 cut needs this section, and its anchor is the one the notes link.
if grep -qxF "## Upgrading to 1.0" "${REPO}/UPGRADING.md"; then ok "UPGRADING.md has '## Upgrading to 1.0'"; else bad "UPGRADING.md has no '## Upgrading to 1.0' line"; fi
cp "${REPO}/UPGRADING.md" "${T}/UPGRADING.md"
printf '# Changelog\n\n## 1.0.0 (2026-12-01)\n\n- The first stable release.\n' > "${T}/CHANGELOG.md"
g commit -qam "docs: the real upgrade page"
run v1.0.0 HEAD
if [ "$rc" = 0 ] && grep -qF "UPGRADING.md#upgrading-to-10)" <<< "$out"; then ok "a 1.0.0 entry with the real UPGRADING.md gives notes that link its 1.0 section"; else bad "1.0.0 with the real UPGRADING.md (exit ${rc}): ${out} ${err}"; fi

# Every closed entry of the real CHANGELOG.md at HEAD must give notes, short
# enough to publish. The pull request that renames "## Unreleased" to
# "## X.Y.Z" goes red here, in Guard, before anyone pushes the tag.
# closed: the versions of the closed "## X.Y.Z" entries of a CHANGELOG.md on
# stdin. A date after the version is optional: a bare "## 1.0.0" is closed too.
closed() { sed -nE 's/^## ([0-9]+\.[0-9]+\.[0-9]+)( .*)?$/\1/p'; }
got=$(printf '# Changelog\n\n## Unreleased\n\n## 3.2.1 (2026-12-01)\n\n## 3.2.0\n\n## 3.1.0x\n' | closed | paste -sd ' ' -)
if [ "$got" = "3.2.1 3.2.0" ]; then ok "a closed entry counts with a date or bare (## 3.2.1 (2026-12-01), ## 3.2.0)"; else bad "closed entries found: '${got}', want '3.2.1 3.2.0'"; fi
real=$(git -C "$REPO" show HEAD:CHANGELOG.md)
versions=$(closed <<< "$real")
if [ -z "$versions" ]; then ok "the real CHANGELOG.md has no closed release entry yet"; fi
for v in $versions; do
  rc=0
  bash "$NOTES" "v${v}" HEAD > /dev/null 2> "$E" || rc=$?
  if [ "$rc" = 0 ]; then ok "the real ${v} entry gives notes that fit a release"; else bad "the real ${v} entry: $(cat "$E")"; fi
done

if [ "$fails" -gt 0 ]; then echo "${fails} check(s) failed"; exit 1; fi
echo "All release-notes checks passed"
