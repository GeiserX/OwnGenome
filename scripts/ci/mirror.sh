#!/usr/bin/env bash
# mirror.sh — checked copies of the downloads the e2e cases make, kept as
# assets of the fixture release, so an outage at Zenodo, EBI, MPI-EVA,
# Harvard Dataverse or Exomiser's data server cannot fail a pull request.
#
# Usage: scripts/ci/mirror.sh check
#        scripts/ci/mirror.sh seed CASE
#        scripts/ci/mirror.sh drop CASE [LATER_CASE...]
#        scripts/ci/mirror.sh publish TAG
#
# The list is tests/fixtures/mirrors.tsv (MIRROR_LIST replaces it), one row
# per file, tab-separated:
#
#   path    where the file goes: genome/REL is GENOME_DIR/REL (a download
#           setup looks for before it downloads; it finds this one and
#           makes no request), work/REL is E2E_WORK/REL, case/REL stays in
#           the mirror folder and the case reads it from
#           $E2E_MIRROR_CACHE/case/REL, smoke/REL the same for a row of
#           tests/smoke/commands.tsv (scripts/ci/image-smoke.sh mounts the
#           folder at /in/mirror), fetch/KIND-HEX (sha256-HEX, or md5-HEX
#           for a download pinned by md5) stays there too: it is the copy of
#           a pinned download that og setup takes from OG_FETCH_CACHE
#           (e2e-run.sh points it at the fetch/ folder, so every installer a
#           case runs finds it, whatever GENOME_DIR the case gives it) and
#           pinned_get of tests/e2e/lib.sh takes for a case's own download.
#           A sha256-HEX name is the row's sha256
#   sha256  of the whole file; both copies are checked against it
#   bytes   its size
#   source  the URL users download it from, or vntyper:NAME for a member of
#           VNtyper's test archive (tests/smoke/vntyper_testdata.sh NAME), or
#           build:NAME for a file nobody downloads as such: the recipe
#           tests/fixtures/mirror-build/NAME.sh OUT makes it, the same bytes
#           on every run. Only publish runs a recipe: seed takes a build:
#           file from the fixture release alone, in either order
#   assets  the release asset that holds it, or several joined by "+",
#           whose bytes in that order make the file (GitHub refuses an asset
#           of 2 GiB or more); each name starts with "mirror-" and the first
#           12 hex digits of sha256, then "-": a new pin is a new asset name,
#           so the release never serves the bytes of an old pin under it
#   cases   the cases of tests/e2e/ that read it, comma-separated, or
#           smoke:VAR for the rows of VAR in tests/smoke/commands.tsv
#
# check  refuses a malformed list (run on every pull request by e2e-scope
#        and tests/test_mirror.sh).
# seed   before CASE runs (CASE is a case, or smoke:VAR before the smoke
#        rows of VAR): every file whose row names CASE is put in place.
#        Each file is first fetched into the mirror folder, E2E_MIRROR_CACHE
#        (default E2E_WORK/mirror), and hard-linked from there. The order
#        comes from E2E_FETCH_ORDER:
#          mirror-first (default; pull requests, batch tips, main, dispatch):
#            the fixture release, then the source;
#          live-first (the scheduled runs): the source, then the fixture
#            release, so CI still downloads what users download.
#        Taking a file from the second place prints a ::warning:: that says
#        why the first failed. A file that matches its sha256 in neither
#        place prints ::error:: and seed exits 1: the case does not run.
#        Each place gets MIRROR_TRIES tries (default 4), MIRROR_WAIT seconds
#        before the second (default 10), doubling after each. A connection
#        that does not open in 30 s, or a transfer under 1 KB/s for 120 s,
#        fails the try, and so does one transfer that takes more than
#        MIRROR_TRANSFER_BUDGET seconds (default 1800; the next try resumes it).
#        All the files of CASE share MIRROR_SEED_BUDGET seconds (default 2400):
#        the first place of a file gets at most half the time left, so the
#        second keeps its turn, and a file still missing when the time is up
#        is ::error::, so the case fails instead of the leg running out.
#        Nothing is tried again that would give the same answer: an HTTP 403,
#        404 or 410, or bytes that do not match the sha256, end that place.
# drop   after CASE: the files of the mirror folder that no LATER_CASE reads
#        go, to give the disk back (the copies placed for CASE stay).
# publish  in the build-fixture job: every asset the release TAG lacks is
#        downloaded from its source, checked, split when the row names
#        several assets, and uploaded with gh. An asset counts as there only
#        once its upload finished (state "uploaded"). A source that cannot be
#        reached, or an upload that fails, is a ::warning:: for rows with a
#        source fallback (the cases then use the source, and the next run tries
#        again); a build: row has no fallback at seed time, so publish rechecks
#        missing build: assets at the end (accepting one a concurrent run
#        uploaded) and exits 1 with ::error:: if any remain missing. A file
#        that does not match its sha256 is ::error:: and exit 1 (the pin or the
#        source changed: read why). Every asset is required: one still missing
#        from TAG when publish ends (a source that was down, an upload that
#        failed, MIRROR_PUBLISH_BUDGET run out) is ::error:: and exit 1, after
#        the other rows had their turn, so a new row cannot land before its
#        copy is in the release. Two runs may publish at once (each pull request
#        has its own build-fixture group): the asset names carry the pin, so
#        both upload the same bytes, an upload never replaces an asset that
#        finished, and one that lost the race finds the asset there and
#        moves on. An upload never uses --clobber: a part whose upload broke
#        off more than 2 hours ago (longer than any publish step runs) is
#        deleted on its own first, and a newer one is left to the run that
#        may still be uploading it. A part already uploaded whose sha256
#        differs from this run's part (the row names a new split of the same
#        file under old names) is ::error::. With MIRROR_PUBLISH_BUDGET set,
#        no download runs past that many seconds: the rows left then warn,
#        so the step stops cleanly before its own timeout.
#
# Env: E2E_FIXTURE_MIRROR  the folder URL of the assets (default the release
#      download folder of tests/fixtures/VERSION in GITHUB_REPOSITORY).
#      MIRROR_VNTYPER  the script that fetches the vntyper: sources (default
#      tests/smoke/vntyper_testdata.sh; tests/test_mirror.sh plants a fake).
set -euo pipefail

REPO="$(cd "$(dirname "$0")/../.." && pwd)"
LIST=${MIRROR_LIST:-${REPO}/tests/fixtures/mirrors.tsv}
HEADER=$'path\tsha256\tbytes\tsource\tassets\tcases'
TRIES=${MIRROR_TRIES:-4}
WAIT=${MIRROR_WAIT:-10}
BUDGET=${MIRROR_TRANSFER_BUDGET:-1800}
SEED_BUDGET=${MIRROR_SEED_BUDGET:-2400}
PUBLISH_BUDGET=${MIRROR_PUBLISH_BUDGET:-}
# DEADLINE: when every download of this command must be done (empty: no
# limit); UNTIL: the same for the place being tried now. Epoch seconds.
DEADLINE="" UNTIL=""
ORDER=${E2E_FETCH_ORDER:-mirror-first}
GH_REPO=${GITHUB_REPOSITORY:-GeiserX/OwnGenome}
MAX_ASSET=$((2 * 1024 * 1024 * 1024 - 1))
VNTYPER=${MIRROR_VNTYPER:-${REPO}/tests/smoke/vntyper_testdata.sh}
BUILD_DIR=${MIRROR_BUILD_DIR:-${REPO}/tests/fixtures/mirror-build}
SMOKE_TABLE=${MIRROR_SMOKE_TABLE:-${REPO}/tests/smoke/commands.tsv}

die() { echo "ERROR: mirror.sh: $*" >&2; exit 1; }

sha256_of() {
  if command -v sha256sum > /dev/null 2>&1; then sha256sum "$1" | cut -d' ' -f1
  else shasum -a 256 "$1" | cut -d' ' -f1; fi
}
size_of() { wc -c < "$1" | tr -d ' '; }

# rows: the list without its header and comment lines.
rows() { awk 'NR > 1 && !/^#/ && NF' "$LIST"; }

# vntyper_sha NAME: the sha256 tests/smoke/vntyper_testdata.sh pins for NAME.
vntyper_sha() {
  sed -n "s/^ *$1) echo \".* \([0-9a-f]\{64\}\)\" ;;$/\1/p" "${REPO}/tests/smoke/vntyper_testdata.sh"
}

check() {
  local bad=0 n=0 path sha bytes source assets cases a c rest parts seen_p seen_a chunk
  [ -s "$LIST" ] || die "no list at ${LIST}"
  [ "$(head -n 1 "$LIST")" = "$HEADER" ] || { echo "ERROR: ${LIST}: the first line must be the header: ${HEADER//$'\t'/<TAB>}" >&2; return 1; }
  seen_p=$'\n' seen_a=$'\n'
  while IFS= read -r line; do
    n=$((n + 1))
    IFS=$'\t' read -r path sha bytes source assets cases rest <<< "$line"
    err() { echo "ERROR: ${LIST} row ${n} (${path:-?}): $*" >&2; bad=1; }
    [ "$(awk -F'\t' '{print NF}' <<< "$line")" -eq 6 ] && [ -z "$rest" ] && [ -n "$cases" ] \
      || { err "needs exactly 6 tab-separated fields, none empty"; continue; }
    [[ "$path" =~ ^(genome|work|case|smoke)/[A-Za-z0-9._/-]+$ ]] && [[ "$path" != *..* ]] && [[ "$path" != */ ]] \
      || [[ "$path" =~ ^fetch/(sha256-[0-9a-f]{64}|md5-[0-9a-f]{32})$ ]] \
      || err "path must be genome/, work/, case/ or smoke/ followed by a relative file path with no '..', or fetch/sha256-HEX or fetch/md5-HEX"
    # og setup and pinned_get look the copy up by its checksum: the name
    # must be the row's own sha256, or nothing would ever read it.
    if [[ "$path" == fetch/sha256-* ]] && [ "${path#fetch/sha256-}" != "$sha" ]; then
      err "a fetch/sha256-HEX path must name the row's sha256 (${sha})"
    fi
    # One file, one spelling: a/./b or a//b would pass the duplicate check
    # below as a second path and overwrite the first one's cache file.
    [[ "/${path}/" != *//* && "/${path}/" != */./* ]] || err "path must have no empty or '.' part"
    [[ "$sha" =~ ^[0-9a-f]{64}$ ]] || err "sha256 must be 64 lowercase hex digits"
    [[ "$bytes" =~ ^[1-9][0-9]*$ ]] || err "bytes must be a positive whole number"
    if [[ "$source" =~ ^vntyper:(positive|negative)\.bam$ ]]; then
      [ "$(vntyper_sha "${source#vntyper:}")" = "$sha" ] || err "sha256 differs from the one tests/smoke/vntyper_testdata.sh pins for ${source#vntyper:}"
    elif [[ "$source" =~ ^build:([a-z0-9][a-z0-9-]*)$ ]]; then
      [ -f "${BUILD_DIR}/${BASH_REMATCH[1]}.sh" ] || err "no recipe ${BUILD_DIR#"${REPO}"/}/${BASH_REMATCH[1]}.sh for ${source}"
    elif ! [[ "$source" =~ ^https://[^[:space:]]+$ ]]; then
      err "source must be an https URL, vntyper:positive.bam / vntyper:negative.bam or build:NAME"
    fi
    parts=0
    [[ "$assets" =~ ^[^+]+(\+[^+]+)*$ ]] || err "assets must be names joined by single '+', with none empty"
    IFS=+ read -r -a alist <<< "$assets"
    for a in "${alist[@]}"; do
      parts=$((parts + 1))
      [[ "$a" =~ ^mirror-[A-Za-z0-9._-]+$ ]] || err "asset '${a}' must match mirror-[A-Za-z0-9._-]+"
      [[ "$a" == "mirror-${sha:0:12}-"?* ]] || err "asset '${a}' must start with mirror-${sha:0:12}- (the first 12 digits of its sha256), so a new pin is a new asset"
      [[ "$seen_a" == *$'\n'"${a}"$'\n'* ]] && err "asset '${a}' is named twice"
      seen_a+="${a}"$'\n'
    done
    [ "$parts" -ge 1 ] || err "no asset"
    if [[ "$bytes" =~ ^[0-9]+$ ]] && [ "$parts" -ge 1 ] && [ $(( (bytes + parts - 1) / parts )) -gt "$MAX_ASSET" ]; then
      err "${parts} asset(s) of ${bytes} bytes: each part must stay under 2 GiB; name more assets"
    fi
    # publish splits into chunks of ceil(bytes / parts): that must give
    # exactly one chunk per asset named.
    if [[ "$bytes" =~ ^[1-9][0-9]*$ ]] && [ "$parts" -gt 1 ]; then
      chunk=$(( (bytes + parts - 1) / parts ))
      [ $(( (bytes + chunk - 1) / chunk )) -eq "$parts" ] \
        || err "${bytes} bytes in chunks of ${chunk} make $(( (bytes + chunk - 1) / chunk )) parts, not the ${parts} assets named"
    fi
    [[ "$seen_p" == *$'\n'"${path}"$'\n'* ]] && err "path is listed twice"
    seen_p+="${path}"$'\n'
    [[ "$cases" =~ ^[^,]+(,[^,]+)*$ ]] || err "cases must be names joined by single ',', with none empty"
    IFS=, read -r -a clist <<< "$cases"
    for c in "${clist[@]}"; do
      if [[ "$c" == smoke:* ]]; then
        # A smoke row reads it: VAR must have a row in commands.tsv.
        if ! [[ "${c#smoke:}" =~ ^[A-Z0-9_]+_IMAGE$ ]] || ! awk -F'\t' -v v="${c#smoke:}" '$1 == v { f = 1 } END { exit !f }' "$SMOKE_TABLE"; then
          err "'${c}' names no *_IMAGE variable with a row in ${SMOKE_TABLE#"${REPO}"/}"
        fi
        continue
      fi
      # The cases the runner runs: tests/e2e/*.sh but lib.sh (e2e-run.sh).
      [[ "$c" != */* ]] && [ "$c" != lib ] && [ -f "${REPO}/tests/e2e/${c}.sh" ] \
        || err "case '${c}' is not a case of tests/e2e/ (lib.sh is the cases' library, never run)"
    done
  done < <(rows)
  [ "$n" -gt 0 ] || { echo "ERROR: ${LIST} lists no file" >&2; return 1; }
  [ "$bad" -eq 0 ] || return 1
  echo "mirrors.tsv: ${n} files, well formed"
}

# get URL OUT: OUT is URL's bytes, with TRIES tries and a doubling wait.
# A broken transfer is resumed by the next try. No try runs past UNTIL.
get() {
  local url=$1 out=$2 try=1 wait=$WAIT rc max now
  while :; do
    max=$BUDGET
    if [ -n "$UNTIL" ]; then
      now=$(date +%s)
      [ "$now" -lt "$UNTIL" ] || { echo "  ${url}: not tried: the time for this download ran out" >&2; return 1; }
      [ $((UNTIL - now)) -ge "$max" ] || max=$((UNTIL - now))
    fi
    rc=0
    # download-retry: this loop tries TRIES times and resumes
    curl -fsSL --connect-timeout 30 --speed-limit 1024 --speed-time 120 --max-time "$max" -C - -o "$out" "$url" 2> "${out}.err" || rc=$?
    [ "$rc" -eq 0 ] && { rm -f "${out}.err"; return 0; }
    # 403, 404, 410: the file is not there, and asking again will not change
    # that (fetch_pinned of scripts/ci/lib/fetch-pinned.sh does the same).
    if grep -qE 'error: (403|404|410)' "${out}.err"; then
      echo "  ${url}: $(tr '\n' ' ' < "${out}.err")(not tried again)" >&2
      rm -f "${out}.err" "$out"
      return 1
    fi
    # 33: the server cannot resume; 416: the part is past the end. Start over.
    if [ "$rc" -eq 33 ] || grep -q ' 416' "${out}.err"; then rm -f "$out"; fi
    echo "  try ${try} of ${TRIES} failed: ${url}: $(tr '\n' ' ' < "${out}.err")" >&2
    rm -f "${out}.err"
    [ "$try" -lt "$TRIES" ] || return 1
    if [ -n "$UNTIL" ] && [ $(( $(date +%s) + wait )) -ge "$UNTIL" ]; then
      echo "  ${url}: no try ${try} more: the time for this download ran out" >&2
      return 1
    fi
    sleep "$wait"
    try=$((try + 1)) wait=$((wait * 2))
  done
}

# from_mirror ASSETS SHA OUT: the assets joined into OUT, checked.
from_mirror() {
  local assets=$1 sha=$2 out=$3 a base
  base=${E2E_FIXTURE_MIRROR:-https://github.com/${GH_REPO}/releases/download/$(tr -d '[:space:]' < "${REPO}/tests/fixtures/VERSION")}
  rm -f "$out"
  IFS=+ read -r -a alist <<< "$assets"
  for a in "${alist[@]}"; do
    rm -f "${out}.asset"
    get "${base%/}/${a}" "${out}.asset" || { rm -f "${out}.asset"; WHY="${a} could not be downloaded from ${base%/}/"; return 1; }
    cat "${out}.asset" >> "$out" && rm -f "${out}.asset"
  done
  [ "$(sha256_of "$out")" = "$sha" ] || { WHY="the joined assets have sha256 $(sha256_of "$out"), the list pins ${sha}"; rm -f "$out"; return 1; }
}

# from_source SOURCE SHA OUT: SOURCE's file in OUT, checked.
from_source() {
  local source=$1 sha=$2 out=$3 d
  rm -f "$out"
  if [[ "$source" == vntyper:* ]]; then
    d=$(mktemp -d "${out%/*}/.vntyper.XXXXXX")
    local try=1 wait=$WAIT left vcmd
    # Its curl has no overall limit: with UNTIL set, timeout bounds each try.
    while :; do
      vcmd=(sh "$VNTYPER" "$d" "${source#vntyper:}")
      if [ -n "$UNTIL" ]; then
        left=$(( UNTIL - $(date +%s) ))
        [ "$left" -gt 0 ] || { WHY="vntyper_testdata.sh ${source#vntyper:}: not tried: the time for this download ran out"; rm -rf "$d" "${d}.err"; return 1; }
        vcmd=(timeout -k 10 "$left" "${vcmd[@]}")
      fi
      "${vcmd[@]}" > /dev/null 2> "${d}.err" && break
      # Its own checks of size, CRC-32 and sha256 give the same answer on
      # every try: that is a changed archive, never a reason to try again.
      if grep -qE 'sha256 .*, pinned|size or CRC-32 differs|got [0-9]+ bytes, want' "${d}.err"; then
        WHY="vntyper_testdata.sh ${source#vntyper:}: $(tr '\n' ' ' < "${d}.err")(the list pins ${sha})"
        rm -rf "$d" "${d}.err"
        return 1
      fi
      [ "$try" -lt "$TRIES" ] || { WHY="vntyper_testdata.sh ${source#vntyper:} failed ${TRIES} times: $(tr '\n' ' ' < "${d}.err")"; rm -rf "$d" "${d}.err"; return 1; }
      if [ -n "$UNTIL" ] && [ $(( $(date +%s) + wait )) -ge "$UNTIL" ]; then
        WHY="vntyper_testdata.sh ${source#vntyper:} failed and the time for this download ran out: $(tr '\n' ' ' < "${d}.err")"; rm -rf "$d" "${d}.err"; return 1
      fi
      echo "  try ${try} of ${TRIES} failed: vntyper_testdata.sh ${source#vntyper:}: $(tr '\n' ' ' < "${d}.err")" >&2
      sleep "$wait"; try=$((try + 1)) wait=$((wait * 2))
    done
    rm -f "${d}.err"
    mv "${d}/${source#vntyper:}" "$out" && rm -rf "$d"
  elif [[ "$source" == build:* ]]; then
    # One try: the recipe's own reads retry; publish rechecks whether a
    # concurrent run uploaded the asset and fails if it remains missing.
    local recipe="${BUILD_DIR}/${source#build:}.sh" bcmd left
    bcmd=(bash "$recipe" "$out")
    if [ -n "$UNTIL" ]; then
      left=$(( UNTIL - $(date +%s) ))
      [ "$left" -gt 0 ] || { WHY="${source}: not tried: the time for this download ran out"; return 1; }
      bcmd=(timeout -k 10 "$left" "${bcmd[@]}")
    fi
    "${bcmd[@]}" > /dev/null 2> "${out}.err" || { WHY="${recipe#"${REPO}"/} failed: $(tail -n 5 "${out}.err" | tr '\n' ' ')"; rm -f "$out" "${out}.err"; return 1; }
    rm -f "${out}.err"
  else
    get "$source" "$out" || { rm -f "$out"; WHY="${source} could not be downloaded"; return 1; }
  fi
  [ "$(sha256_of "$out")" = "$sha" ] || { WHY="${source} gave sha256 $(sha256_of "$out"), the list pins ${sha}"; rm -f "$out"; return 1; }
}

# fill PATH SHA SOURCE ASSETS: the file in the mirror folder, from the two
# places in ORDER. Returns 1 with an ::error:: when neither gives it.
fill() {
  local path=$1 sha=$2 source=$3 assets=$4 f first second why1 rc now
  f="${CACHE}/${path}"
  # mv would put the file inside a directory there and say it worked.
  if [ -d "$f" ]; then echo "::error::Mirror: ${path}: ${f} is a directory, not a file"; return 1; fi
  if [ -s "$f" ] && [ "$(sha256_of "$f")" = "$sha" ]; then return 0; fi
  mkdir -p "${f%/*}"
  case "$ORDER" in
    mirror-first) first=mirror second=source ;;
    live-first) first=source second=mirror ;;
    *) echo "::error::mirror.sh: E2E_FETCH_ORDER must be mirror-first or live-first, not '${ORDER}'"; return 1 ;;
  esac
  # A build: file has no download users make; its one place is the release.
  # An asset named in MIRROR_RELEASE_ONLY_ASSETS (read directly from
  # SMOKE_MIRROR over https) must also come from the release alone.
  [[ "$source" == build:* ]] && first=mirror second=none
  case " ${MIRROR_RELEASE_ONLY_ASSETS:-} " in *" ${assets} "*) first=mirror second=none ;; esac
  WHY=""
  rc=0
  # The first place gets at most half the time left, so the second keeps
  # its turn when the first trickles.
  UNTIL=""
  if [ -n "$DEADLINE" ]; then now=$(date +%s); UNTIL=$(( now + (DEADLINE - now) / 2 )); fi
  if [ "$first" = mirror ]; then from_mirror "$assets" "$sha" "${f}.part" || rc=$?
  else from_source "$source" "$sha" "${f}.part" || rc=$?; fi
  if [ "$rc" -eq 0 ]; then
    # fill runs as the condition of an if: set -e does not stop a failed mv.
    mv "${f}.part" "$f" || { rm -f "${f}.part"; echo "::error::Mirror: ${path}: the checked copy could not be moved to ${f}"; return 1; }
    echo "Mirror: ${path} from $([ "$first" = mirror ] && echo "the fixture release" || echo "its source, ${source}")"
    return 0
  fi
  why1=$WHY WHY=""
  if [ "$second" = none ]; then
    rm -f "${f}.part"
    if [[ "$source" == build:* ]]; then
      echo "::error::Mirror: ${path}: the fixture release has no copy that matches sha256 ${sha} (${why1}). ${source} is made only by publish (build-fixture), never here."
    else
      echo "::error::Mirror: ${path}: the fixture release has no copy that matches sha256 ${sha} (${why1})."
    fi
    return 1
  fi
  rc=0
  UNTIL=$DEADLINE
  # The first place's partial file is not the second's to resume.
  rm -f "${f}.part"
  if [ "$second" = mirror ]; then from_mirror "$assets" "$sha" "${f}.part" || rc=$?
  else from_source "$source" "$sha" "${f}.part" || rc=$?; fi
  if [ "$rc" -eq 0 ]; then
    mv "${f}.part" "$f" || { rm -f "${f}.part"; echo "::error::Mirror: ${path}: the checked copy could not be moved to ${f}"; return 1; }
    if [ "$second" = mirror ]; then
      echo "::warning::Mirror: ${path}: the download users make failed (${why1}); took the copy in the fixture release instead"
    else
      echo "::warning::Mirror: ${path}: not had from the fixture release (${why1}); downloaded it from its source, ${source}"
    fi
    return 0
  fi
  rm -f "${f}.part"
  echo "::error::Mirror: ${path}: no copy matches sha256 ${sha}. ${first}: ${why1}. ${second}: ${WHY}"
  if [ -n "$DEADLINE" ] && [ "$(date +%s)" -ge "$DEADLINE" ]; then
    echo "::error::Mirror: ${path}: the ${SEED_BUDGET} s the case has for its downloads (MIRROR_SEED_BUDGET) ran out"
  fi
  return 1
}

# place PATH: the mirror folder's file, hard-linked (or copied) where it goes.
place() {
  local path=$1 dest
  case "$path" in
    genome/*) dest="${GENOME_DIR:?GENOME_DIR is not set}/${path#genome/}" ;;
    work/*) dest="${E2E_WORK:?E2E_WORK is not set}/${path#work/}" ;;
    case/*|smoke/*|fetch/*) [ -s "${CACHE}/${path}" ] || { echo "::error::Mirror: ${path}: not in the mirror folder ${CACHE}"; return 1; }; return 0 ;;
  esac
  { mkdir -p "${dest%/*}" && rm -f "$dest" && { ln "${CACHE}/${path}" "$dest" 2> /dev/null || cp "${CACHE}/${path}" "$dest"; }; } \
    || { echo "::error::Mirror: ${path}: could not be placed at ${dest}"; return 1; }
}

# rows_of CASE: the rows whose cases field names CASE.
rows_of() { rows | awk -F'\t' -v c="$1" '{ n = split($6, a, ","); for (i = 1; i <= n; i++) if (a[i] == c) { print; break } }'; }

seed() {
  local case=$1 path sha bytes source assets cases failed=0 n=0
  [[ "$SEED_BUDGET" =~ ^[1-9][0-9]*$ ]] || die "MIRROR_SEED_BUDGET must be a positive whole number of seconds, not '${SEED_BUDGET}'"
  DEADLINE=$(( $(date +%s) + SEED_BUDGET ))
  while IFS=$'\t' read -r path sha bytes source assets cases; do
    n=$((n + 1))
    fill "$path" "$sha" "$source" "$assets" && place "$path" || failed=1
  done < <(rows_of "$case")
  if [ "$failed" -eq 0 ]; then [ "$n" -eq 0 ] || echo "Mirror: ${case}: ${n} file(s) in place"
  else echo "Mirror: ${case}: not every one of its ${n} file(s) could be placed"; fi
  return "$failed"
}

drop() {
  local case=$1 path rest keep later
  shift
  while IFS=$'\t' read -r path rest; do
    keep=false
    for later in "$@"; do
      rows_of "$later" | cut -f1 | grep -xF "$path" > /dev/null && { keep=true; break; }
    done
    $keep || rm -f "${CACHE:?}/${path}"
  done < <(rows_of "$case")
}

# uploaded TAG: "NAME<TAB>DIGEST" of each asset of TAG whose upload finished.
uploaded() { gh release view "$1" -R "$GH_REPO" --json assets --jq '.assets[] | select(.state == "uploaded") | "\(.name)\t\(.digest // "")"'; }
# all_in LIST NAME...: every NAME is the name of a line of LIST.
all_in() {
  local list=$1 a
  shift
  for a in "$@"; do awk -F'\t' -v n="$a" '$1 == n { f = 1 } END { exit !f }' <<< "$list" || return 1; done
}
# digest_of LIST NAME: the digest LIST gives NAME ("sha256:HEX"), or nothing.
digest_of() { awk -F'\t' -v n="$2" '$1 == n { print $2; exit }' <<< "$1"; }
# drop_stale TAG NAME...: delete each NAME of TAG whose upload broke off more
# than 2 hours ago. A newer one may be another run's upload in progress.
drop_stale() {
  local tag=$1 name url
  shift
  while IFS=$'\t' read -r name url; do
    printf '%s\n' "$@" | grep -xF "$name" > /dev/null || continue
    if gh api -X DELETE "$url" > /dev/null; then echo "Mirror: ${name}: its upload broke off over 2 hours ago; deleted it to upload it again"
    else echo "::warning::Mirror: ${name}: could not delete its broken-off upload"; fi
  done < <(gh release view "$tag" -R "$GH_REPO" --json assets \
             --jq '.assets[] | select(.state != "uploaded" and (now - (.createdAt | fromdateiso8601)) > 7200) | "\(.name)\t\(.apiUrl)"' || true)
}

publish() {
  local tag=$1 have path sha bytes source assets cases a bad=0 n parts size up clash d
  local -a pending=()
  have=$(uploaded "$tag") || die "cannot list the assets of release ${tag}"
  if [ -n "$PUBLISH_BUDGET" ]; then
    [[ "$PUBLISH_BUDGET" =~ ^[1-9][0-9]*$ ]] || die "MIRROR_PUBLISH_BUDGET must be a positive whole number of seconds, not '${PUBLISH_BUDGET}'"
    DEADLINE=$(( $(date +%s) + PUBLISH_BUDGET )) UNTIL=$(( $(date +%s) + PUBLISH_BUDGET ))
  fi
  # EXIT as well: die inside the loop exits without returning.
  # TMPDIR spelled out: the mktemp of recent macOS ignores it.
  work=$(mktemp -d "${TMPDIR:-/tmp}/mirror-publish.XXXXXX")
  trap 'rm -rf "$work"' EXIT
  while IFS=$'\t' read -r path sha bytes source assets cases; do
    IFS=+ read -r -a alist <<< "$assets"
    if all_in "$have" "${alist[@]}"; then echo "Mirror: ${assets} already in ${tag}"; continue; fi
    if [ -n "$DEADLINE" ] && [ "$(date +%s)" -ge "$DEADLINE" ]; then
      echo "::warning::Mirror: ${path}: not tried: MIRROR_PUBLISH_BUDGET=${PUBLISH_BUDGET} s ran out"
      pending+=("$path")
      continue
    fi
    WHY=""
    if ! from_source "$source" "$sha" "${work}/file"; then
      if [[ "$WHY" == *"the list pins"* ]]; then
        echo "::error::Mirror: ${path}: ${WHY}. Read what changed upstream before moving the pin in ${LIST#"${REPO}"/}."
        bad=1
      else
        echo "::warning::Mirror: ${path}: ${WHY}"
        pending+=("$path")
      fi
      continue
    fi
    size=$(size_of "${work}/file")
    if [ "$size" != "$bytes" ]; then
      echo "::error::Mirror: ${path}: the pinned file has ${size} bytes, the row says ${bytes}"
      bad=1; rm -f "${work:?}/file"; continue
    fi
    parts=${#alist[@]}
    if [ "$parts" -eq 1 ]; then
      mv "${work}/file" "${work}/${alist[0]}"
    else
      n=0
      split -b "$(( (size + parts - 1) / parts ))" -a 3 -d "${work}/file" "${work}/split."
      rm -f "${work}/file"
      [ "$(find "$work" -name 'split.*' | wc -l | tr -d ' ')" -eq "$parts" ] || die "split ${path} into a different number of parts than ${parts}"
      for a in "${alist[@]}"; do mv "${work}/split.$(printf '%03d' "$n")" "${work}/${a}"; n=$((n + 1)); done
    fi
    # Only the parts still not there now (the download took a while, and
    # another run may have finished them meanwhile).
    have=$(uploaded "$tag") || die "cannot list the assets of release ${tag}"
    if all_in "$have" "${alist[@]}"; then
      echo "Mirror: ${path}: another run uploaded ${assets} to ${tag} meanwhile"
      rm -f "${work:?}/file"; for a in "${alist[@]}"; do rm -f "${work:?}/${a}"; done
      continue
    fi
    # A part already there must be this run's part: else the row names a
    # new split of the file under old names, and joining would mix them.
    clash=()
    for a in "${alist[@]}"; do
      d=$(digest_of "$have" "$a")
      [ -z "$d" ] || [ "$d" = "sha256:$(sha256_of "${work}/${a}")" ] || clash+=("$a")
    done
    if [ "${#clash[@]}" -gt 0 ]; then
      echo "::error::Mirror: ${path}: ${tag} holds ${clash[*]} with other bytes than this row's split makes; a new split needs new asset names"
      bad=1
      for a in "${alist[@]}"; do rm -f "${work:?}/${a}"; done
      continue
    fi
    up=()
    for a in "${alist[@]}"; do all_in "$have" "$a" || up+=("$a"); done
    drop_stale "$tag" "${up[@]}"
    if ( cd "$work" && gh release upload "$tag" -R "$GH_REPO" "${up[@]}" ); then
      echo "Mirror: ${path} uploaded to ${tag} as ${assets}"
    elif have=$(uploaded "$tag") && all_in "$have" "${alist[@]}"; then
      echo "Mirror: ${path}: another run uploaded ${assets} to ${tag} meanwhile"
    else
      echo "::warning::Mirror: ${path}: uploading ${up[*]} to ${tag} failed"
      pending+=("$path")
    fi
    rm -f "${work:?}/file"
    for a in "${alist[@]}"; do rm -f "${work:?}/${a}"; done
  done < <(rows)
  # The rows left missing, read again: another run may have uploaded them.
  if [ "${#pending[@]}" -gt 0 ]; then
    have=$(uploaded "$tag") || die "cannot list the assets of release ${tag}"
    while IFS=$'\t' read -r path sha bytes source assets cases; do
      printf '%s\n' "${pending[@]}" | grep -xF "$path" > /dev/null || continue
      IFS=+ read -r -a alist <<< "$assets"
      if all_in "$have" "${alist[@]}"; then
        echo "Mirror: ${path}: another run uploaded ${assets} to ${tag} meanwhile"
      elif [[ "$source" == build:* ]]; then
        echo "::error::Mirror: ${path}: ${assets} is still missing from ${tag}; ${source} has no fallback at seed time"
        bad=1
      else
        echo "::error::Mirror: ${path}: ${assets} is still missing from ${tag}; every listed asset is required (run publish again once ${source} answers)"
        bad=1
      fi
    done < <(rows)
  fi
  return "$bad"
}

CACHE=${E2E_MIRROR_CACHE:-${E2E_WORK:-${RUNNER_TEMP:-/tmp}/e2e-work}/mirror}
cmd=${1:-}
[ "$#" -gt 0 ] && shift
case "$cmd" in
  check) check ;;
  seed) [ "$#" -eq 1 ] || die "usage: seed CASE"; check > /dev/null; seed "$1" ;;
  drop) [ "$#" -ge 1 ] || die "usage: drop CASE [LATER_CASE...]"; drop "$@" ;;
  publish) [ "$#" -eq 1 ] || die "usage: publish TAG"; check; publish "$1" ;;
  *) die "usage: mirror.sh check | seed CASE | drop CASE [LATER...] | publish TAG" ;;
esac
