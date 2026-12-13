#!/usr/bin/env bash
# changed-images.sh: which smoke rows of tests/smoke/commands.tsv the Container
# Test workflow must run. One line per image, in versions.env order:
#   VAR          every row of the *_IMAGE variable VAR
#   VAR K[,K]    only rows K of VAR (K counts VAR's rows from 1, top to bottom)
#
# Usage:
#   scripts/ci/changed-images.sh --all     every *_IMAGE variable
#   scripts/ci/changed-images.sh BASE      the rows to run for the change from
#                                          commit BASE to the working tree
#   scripts/ci/changed-images.sh --table VAR K[,K]
#                                          commands.tsv with every row of VAR
#                                          except rows K turned into comments
#                                          (line numbers kept), for image-smoke.sh
#   scripts/ci/changed-images.sh --check   the table rules below, on the real table
#   scripts/ci/changed-images.sh --self-test
#
# For BASE, a row is picked when
#   - the value of its image differs from BASE, or the image is new: every row
#     of that image;
#   - a variable it names with `also=` changed, an image or a data variable
#     (PYPGX_BUNDLE_VERSION is tested by the PYPGX_IMAGE row, SAMTOOLS_IMAGE
#     also by the MINIMAP2_SAMTOOLS_IMAGE row);
#   - the row itself is new or changed in commands.tsv;
#   - it reads a file of tests/smoke/ that changed, directly or through
#     another file there (pypgx.sh, vntyper_testdata.sh through vntyper.sh). A
#     changed file there that no row reads picks every image;
#   - its image is named smoke:VAR on a row of tests/fixtures/mirrors.tsv that
#     is new, changed or gone (every row of that image), or on any row when
#     scripts/ci/mirror.sh, which fetches those files first, changed.
# When the image test itself changed (commands.tsv, a file of tests/smoke/
# other than README.md, image-smoke.sh, this script or the workflow), the
# CANARY rows below are added: a broken runner fails them. Every image runs
# instead when TIP=true (a batch tip, set by the workflow from the tip key) or
# SMOKE_FULL_LABEL=true (the pull request has the label smoke-full).
# Values are compared after the shell reads the file, so a comment or a
# quoting change is not a change.
#
# --check fails when a row names another variable of versions.env (an image
# or a data variable) in its command, its checks or a tests/smoke/ script it
# runs, without `also=` for it (a change of that variable would not run the
# row), or when a CANARY row is missing or marked `full`.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/../.." && pwd)
HARNESS_RE='^(tests/smoke/|scripts/ci/image-smoke\.sh$|scripts/ci/changed-images\.sh$|\.github/actions/retry-docker/|\.github/workflows/container-test\.yml$)'

# The canary: four cheap rows (1 to 6 minutes each in the monthly run) that
# together go through the runner's paths, so a change to the runner is proved
# on a pull request without the whole matrix (the batch tip runs that).
#   FASTP_IMAGE 1      fixture download (gh release), reads cut from the slice
#                      BAM on the host in SAMTOOLS_IMAGE, a jq check
#   SOMALIER_IMAGE 1   a /smoke script that reads a /smoke data file, the whole
#                      reference and the slice BAM, tsv_cell checks
#   PYTHON_IMAGE 1     a `net` row, a versions.env variable read inside the
#                      container (CYRIUS_VERSION) and on the host, a repo file
#                      copied into /in
#   OG_IMAGE 1         the workflow's og build step, bin/og at /pgp-bin, and the
#                      helper-binary probe, which needs bin/og
CANARY=("FASTP_IMAGE 1" "SOMALIER_IMAGE 1" "PYTHON_IMAGE 1" "OG_IMAGE 1")

# values FILE: NAME=value for every NAME="..." line, as the shell reads them.
values() {
  # shellcheck disable=SC2016  # expanded by the inner bash
  env -i bash --noprofile --norc -c '
    set -a; . "$1" >/dev/null 2>&1; set +a
    for n in $(grep -oE "^[A-Z][A-Z0-9_]*=" "$1" | tr -d =); do printf "%s=%s\n" "$n" "${!n}"; done' _ "$1"
}

image_vars() { grep -oE '^[A-Z][A-Z0-9_]*_IMAGE=' "$1" | tr -d = | awk '!seen[$0]++'; }

# rows TABLE: "VAR<TAB>K<TAB>OPTS<TAB>LINE" for every row (not a comment, not
# blank), K counting VAR's rows from 1.
rows() {
  awk -F'\t' '/^#/ || /^[[:space:]]*$/ {next} {k[$1]++; print $1 "\t" k[$1] "\t" $2 "\t" NR}' "$1"
}

# is_flag NAME: NAME is "true"; empty or "false" is false; anything else stops.
is_flag() {
  case "${!1:-}" in
    true) return 0 ;;
    false|"") return 1 ;;
    *) echo "ERROR: ${1}=${!1} (want true or false)" >&2; exit 2 ;;
  esac
}

changed() {
  local root=$1 base=$2 old oldtab files f var k opts line n name stem harness=false tip=false label=false
  local table="${root}/tests/smoke/commands.tsv"
  # Both are read before anything else, so a wrong value stops every run.
  if is_flag TIP; then tip=true; fi
  if is_flag SMOKE_FULL_LABEL; then label=true; fi
  git -C "$root" cat-file -e "${base}^{commit}" 2>/dev/null || { echo "ERROR: ${base} is not a commit" >&2; return 2; }
  files=$(git -C "$root" diff --name-only --no-renames "$base" --)
  files+=$'\n'$(git -C "$root" ls-files --others --exclude-standard)
  if $label; then
    echo "the pull request has the label smoke-full: every image" >&2
    image_vars "${root}/versions.env"
    return 0
  fi
  grep -E "$HARNESS_RE" <<< "$files" | grep -vx 'tests/smoke/README\.md' > /dev/null && harness=true
  if $harness && $tip; then
    echo "the image test itself changed, on a batch tip: every image" >&2
    image_vars "${root}/versions.env"
    return 0
  fi

  declare -A all=() pick=()   # pick[VAR]=all, or " K K " (padded with spaces)
  add_row() { [ "${pick[$1]:-}" = all ] || [[ "${pick[$1]:-}" == *" $2 "* ]] || pick[$1]="${pick[$1]:- }$2 "; }

  # Images whose value changed, and rows that name a changed variable with also=.
  old=$(mktemp) oldtab=$(mktemp)
  git -C "$root" show "${base}:versions.env" > "$old" 2>/dev/null || : > "$old"
  git -C "$root" show "${base}:tests/smoke/commands.tsv" > "$oldtab" 2>/dev/null || : > "$oldtab"
  local -a diff=()
  mapfile -t diff < <(comm -13 <(values "$old" | sort) <(values "${root}/versions.env" | sort) | cut -d= -f1)
  [ "${#diff[@]}" -gt 0 ] && echo "changed in versions.env: ${diff[*]}" >&2
  for n in "${diff[@]}"; do
    [[ "$n" == *_IMAGE ]] && pick[$n]=all
    while IFS=$'\t' read -r var k opts line; do
      [[ ",${opts}," == *",also=${n},"* ]] && add_row "$var" "$k"
    done < <(rows "$table")
  done

  # Rows that are new or changed in commands.tsv.
  while IFS=$'\t' read -r var k opts line; do
    if ! grep -qxF -- "$(sed -n "${line}p" "$table")" "$oldtab"; then
      echo "row changed: ${var} ${k} (commands.tsv line ${line})" >&2
      add_row "$var" "$k"
    fi
  done < <(rows "$table")
  rm -f "$old" "$oldtab"

  # Images whose mirrored files (tests/fixtures/mirrors.tsv, smoke:VAR) changed:
  # the rows added, changed or removed, and every current row when
  # scripts/ci/mirror.sh changed.
  local mlist="${root}/tests/fixtures/mirrors.tsv" mlines=""
  if grep -qx 'tests/fixtures/mirrors\.tsv' <<< "$files"; then
    mlines=$(comm -3 <(git -C "$root" show "${base}:tests/fixtures/mirrors.tsv" 2>/dev/null | sort) <(sort "$mlist" 2>/dev/null) | sed 's/^\t//' || true)
  fi
  if grep -qx 'scripts/ci/mirror\.sh' <<< "$files" && [ -s "$mlist" ]; then
    echo "scripts/ci/mirror.sh changed: every row of an image with mirrored files" >&2
    mlines+=$'\n'$(cat "$mlist")
  fi
  while read -r var; do
    echo "mirrored files changed: ${var}" >&2
    pick[$var]=all
  done < <(awk -F'\t' 'NF >= 6 { n = split($6, c, ","); for (i = 1; i <= n; i++) if (c[i] ~ /^smoke:[A-Z0-9_]+_IMAGE$/) print substr(c[i], 7) }' <<< "$mlines" | sort -u)

  # Rows that read a changed file of tests/smoke/, directly or through another
  # file there that reads it.
  local -a reads=() support=()
  while IFS= read -r f; do
    case "$f" in tests/smoke/commands.tsv|tests/smoke/README.md) continue ;; tests/smoke/*|scripts/lib/pypgx-writer.sh) reads+=("$f") ;; esac
  done <<< "$files"
  mapfile -t support < <(cd "$root" && find tests/smoke -type f ! -name commands.tsv ! -name README.md | sort)
  mentions() {  # mentions FILE_OR_TEXT_SOURCE TARGET: the text names TARGET's file
    name=${2##*/} stem=${name%.*}
    grep -qF -e "$name" -e "smoke/${stem}" <<< "$1"
  }
  for f in "${reads[@]}"; do
    local -a via=("$f") more
    local grew=true s v
    while $grew; do
      grew=false more=()
      for s in "${support[@]}"; do
        [[ " ${via[*]} " == *" ${s} "* ]] && continue
        for v in "${via[@]}"; do
          if mentions "$(cat "${root}/${s}")" "$v"; then more+=("$s"); grew=true; break; fi
        done
      done
      via+=("${more[@]}")
    done
    local found=false
    while IFS=$'\t' read -r var k opts line; do
      for v in "${via[@]}"; do
        if mentions "$(sed -n "${line}p" "$table")" "$v"; then add_row "$var" "$k"; found=true; break; fi
      done
    done < <(rows "$table")
    if ! $found && [ -e "${root}/${f}" ]; then
      echo "no row reads ${f}: every image" >&2
      image_vars "${root}/versions.env"
      return 0
    fi
    $found && echo "rows that read ${f} picked" >&2
  done

  if $harness; then
    echo "the image test itself changed: the canary rows (${CANARY[*]}) and the changed rows" >&2
    for n in "${CANARY[@]}"; do add_row "${n% *}" "${n#* }"; done
  fi

  # Print, in versions.env order. A row list that covers every row of the
  # image is printed as the image alone.
  while IFS=$'\t' read -r var k opts line; do all[$var]=$(( ${all[$var]:-0} + 1 )); done < <(rows "$table")
  while read -r var; do
    case "${pick[$var]:-}" in
      "") ;;
      all) echo "$var" ;;
      *) local -a ks=()
         read -r -a ks <<< "${pick[$var]}"
         if [ "${#ks[@]}" -ge "${all[$var]:-0}" ]; then echo "$var"
         else echo "$var $(printf '%s\n' "${ks[@]}" | sort -n | paste -sd, -)"; fi ;;
    esac
  done < <(image_vars "${root}/versions.env")
  return 0
}

# table TABLE VAR K[,K]: TABLE with every row of VAR except rows K commented
# out, line numbers kept. Fails when a K is not a row of VAR.
table() {
  local tab=$1 var=$2 want=$3 k
  [[ "$want" =~ ^[1-9][0-9]*(,[1-9][0-9]*)*$ ]] || { echo "ERROR: rows '${want}' (want K[,K], K from 1)" >&2; return 2; }
  for k in ${want//,/ }; do
    rows "$tab" | awk -F'\t' -v v="$var" -v k="$k" '$1 == v && $2 == k {f = 1} END {exit !f}' ||
      { echo "ERROR: ${var} has no row ${k} in ${tab}" >&2; return 1; }
  done
  awk -F'\t' -v v="$var" -v ks=",${want}," '
    /^#/ || /^[[:space:]]*$/ || $1 != v {print; next}
    {k++; if (index(ks, "," k ",")) print; else print "# (not picked for this run) " $1 " row " k}' "$tab"
}

# row_text ROOT LINE: the command and the checks of commands.tsv line LINE, on
# one line, with every file of tests/smoke/ they run as /smoke/NAME (and the
# files those run in turn), comment lines left out.
row_text() {
  local root=$1 text f name new=true
  local -a seen=()
  text=$(sed -n "${2}p" "${root}/tests/smoke/commands.tsv" | cut -f4-5)
  while $new; do
    new=false
    while IFS= read -r name; do
      f="${root}/tests${name}"
      [[ " ${seen[*]} " == *" ${name} "* ]] && continue
      seen+=("$name")
      [ -f "$f" ] || continue
      text+=" $(grep -vE '^[[:space:]]*#' "$f" | tr '\n\t' '  ')"
      new=true
    done < <(grep -oE '/smoke/[A-Za-z0-9_.-]+' <<< "$text" | sort -u)
  done
  tr '\n\t' '  ' <<< "$text"
}

# check ROOT: the table rules of --check.
check() {
  local root=$1 errs=0 line n var k opts
  local table="${root}/tests/smoke/commands.tsv"
  local out
  # For each row, each other variable of versions.env (an image or a data
  # variable) that its command, its checks or a tests/smoke/ script it runs
  # name as a whole word, without also= for it.
  out=$(while IFS=$'\t' read -r var k opts line; do
          printf '%s\t%s\t%s\t%s\n' "$line" "$var" "$opts" "$(row_text "$root" "$line")"
        done < <(rows "$table") |
    awk -F'\t' -v vars="$(grep -oE '^[A-Z][A-Z0-9_]*=' "${root}/versions.env" | tr -d = | awk '!seen[$0]++' | paste -sd' ' -)" '
    BEGIN { n = split(vars, v, " ") }
    {
      for (i = 1; i <= n; i++) {
        if (v[i] == $2) continue
        if ($4 !~ ("(^|[^A-Za-z0-9_])" v[i] "([^A-Za-z0-9_]|$)")) continue
        if (index("," $3 ",", ",also=" v[i] ",")) continue
        printf "ERROR: commands.tsv:%d: the %s row reads %s without also=%s; a change of %s would not run it\n", $1, $2, v[i], v[i], v[i]
      }
    }')
  if [ -n "$out" ]; then
    echo "$out" >&2
    errs=$(grep -c . <<< "$out")
  fi
  for n in "${CANARY[@]}"; do
    line=$(rows "$table" | awk -F'\t' -v v="${n% *}" -v k="${n#* }" '$1 == v && $2 == k {print $4 "\t" $3}')
    if [ -z "$line" ]; then
      echo "ERROR: the canary row ${n} is not in commands.tsv" >&2; errs=$((errs + 1))
    elif [[ ",${line#*$'\t'}," == *",full,"* ]]; then
      echo "ERROR: the canary row ${n} (commands.tsv:${line%%$'\t'*}) is marked full and never runs on a pull request" >&2; errs=$((errs + 1))
    fi
  done
  [ "$errs" -eq 0 ] || return 1
  echo "OK: every row that reads another versions.env variable names it with also=, and the ${#CANARY[@]} canary rows exist."
}

self_test() {
  local tmp fails=0 got rc
  tmp=$(mktemp -d)
  trap 'rm -rf "$tmp"' RETURN
  mkdir -p "${tmp}/tests/smoke"
  # The canary of the scratch repo is the real one: its images get one cheap row each.
  printf '%s\n' 'A_IMAGE="a:1"' 'B_IMAGE="b:1"  # a comment' 'C_IMAGE="c:1"' 'C_DATA="7"' 'AB_IMAGE="pair:1"' \
    'FASTP_IMAGE="f:1"' 'SOMALIER_IMAGE="s:1"' 'PYTHON_IMAGE="p:1"' 'OG_IMAGE="o:1"' > "${tmp}/versions.env"
  # shellcheck disable=SC2016  # ${A_IMAGE} and the like are row text, not expanded here
  {
    printf '# a comment\n'
    printf 'A_IMAGE\t-\t-\ttrue\ttrue\n'
    printf 'B_IMAGE\t-\t-\ttrue\ttrue\n'
    printf 'B_IMAGE\t-\t-\tsh /smoke/b.sh\ttrue\n'
    printf 'C_IMAGE\talso=C_DATA\t-\ttrue\ttrue\n'
    printf 'C_IMAGE\t-\t-\tsh /smoke/c.sh\ttrue\n'
    printf 'AB_IMAGE\talso=A_IMAGE,also=B_IMAGE\t-\ttrue\tsame "a" "${A_IMAGE}" "${B_IMAGE}"\n'
    printf 'FASTP_IMAGE\t-\t-\ttrue\ttrue\nSOMALIER_IMAGE\t-\t-\ttrue\ttrue\nPYTHON_IMAGE\t-\t-\ttrue\ttrue\n'
    printf 'OG_IMAGE\t-\t-\ttrue\ttrue\nOG_IMAGE\t-\t-\tfalse\ttrue\n'
  } > "${tmp}/tests/smoke/commands.tsv"
  printf 'sh /smoke/b_data.sh\n. /pypgx-writer.sh\n' > "${tmp}/tests/smoke/b.sh"
  printf 'true\n' > "${tmp}/tests/smoke/b_data.sh"
  printf 'tool --prefix /smoke/c_panel\n' > "${tmp}/tests/smoke/c.sh"
  printf 'x\n' > "${tmp}/tests/smoke/c_panel.bed"
  printf 'notes\n' > "${tmp}/tests/smoke/README.md"
  mkdir -p "${tmp}/tests/fixtures" "${tmp}/scripts/ci"
  printf 'path\tsha256\tbytes\tsource\tassets\tcases\ncase/x\t1\t1\thttps://x.test/x\tmirror-x\tsome-case-1\nsmoke/y\t1\t1\thttps://x.test/y\tmirror-y\tsome-case-1,smoke:C_IMAGE\nsmoke/z\t1\t1\thttps://x.test/z\tmirror-z\tsmoke:A_IMAGE,smoke:B_IMAGE\n' \
    > "${tmp}/tests/fixtures/mirrors.tsv"
  printf 'true\n' > "${tmp}/scripts/ci/mirror.sh"
  git -C "$tmp" init -q
  git -C "$tmp" -c core.hooksPath=/dev/null -c user.name=t -c user.email=t@t add -A
  git -C "$tmp" -c core.hooksPath=/dev/null -c user.name=t -c user.email=t@t commit -qm base
  expect() {  # expect DESCRIPTION WANT [VAR=value...]: the picked lines, joined by " | "
    local desc=$1 want=$2; shift 2
    got=$(unset TIP SMOKE_FULL_LABEL; for kv in "$@"; do export "${kv?}"; done
          changed "$tmp" HEAD 2>/dev/null | paste -sd '|' - | sed 's/|/ | /g')
    if [ "$got" = "$want" ]; then echo "[PASS] ${desc} (${got:-nothing})"
    else echo "[FAIL] ${desc} (got '${got}', want '${want}')"; fails=$((fails + 1)); fi
  }
  reset() { git -C "$tmp" checkout -q -- . && git -C "$tmp" clean -qfd; }
  sub() { sed -i.bak "$1" "$2" && rm -f "${2}.bak"; }  # sub SCRIPT FILE: sed in place, no backup left
  expect "no change picks nothing" ""
  sub 's/b:1"  # a comment/b:1"/' "${tmp}/versions.env"
  expect "a comment change picks nothing" ""
  sub 's/b:1/b:2/' "${tmp}/versions.env"
  expect "a bumped image picks its rows and the rows that name it with also=" "B_IMAGE | AB_IMAGE"
  sub 's/C_DATA="7"/C_DATA="8"/' "${tmp}/versions.env"
  expect "a coupled data variable adds the row that names it with also=" "B_IMAGE | C_IMAGE 1 | AB_IMAGE"
  printf 'D_IMAGE="d:1"\n' >> "${tmp}/versions.env"
  expect "a new image is picked" "B_IMAGE | C_IMAGE 1 | AB_IMAGE | D_IMAGE"
  reset
  sub $'s/^C_IMAGE\t-\t-\tsh \/smoke\/c.sh/C_IMAGE\t-\t-\tfalse/' "${tmp}/tests/smoke/commands.tsv"
  expect "a changed row picks that row and the canary" "C_IMAGE 2 | FASTP_IMAGE | SOMALIER_IMAGE | PYTHON_IMAGE | OG_IMAGE 1"
  sub $'s/^OG_IMAGE\t-\t-\tfalse/OG_IMAGE\t-\t-\tfalse \&\& false/' "${tmp}/tests/smoke/commands.tsv"
  expect "a changed row of a canary image joins its canary row" "C_IMAGE 2 | FASTP_IMAGE | SOMALIER_IMAGE | PYTHON_IMAGE | OG_IMAGE"
  reset
  echo "# note" >> "${tmp}/tests/smoke/commands.tsv"
  expect "a comment in the table picks only the canary" "FASTP_IMAGE | SOMALIER_IMAGE | PYTHON_IMAGE | OG_IMAGE 1"
  expect "on a batch tip a change to the table picks every image" \
    "A_IMAGE | B_IMAGE | C_IMAGE | AB_IMAGE | FASTP_IMAGE | SOMALIER_IMAGE | PYTHON_IMAGE | OG_IMAGE" TIP=true
  reset
  mkdir -p "${tmp}/scripts/ci" && touch "${tmp}/scripts/ci/image-smoke.sh"
  expect "a new file of the runner picks the canary, not every image" "FASTP_IMAGE | SOMALIER_IMAGE | PYTHON_IMAGE | OG_IMAGE 1"
  expect "TIP=false is no tip" "FASTP_IMAGE | SOMALIER_IMAGE | PYTHON_IMAGE | OG_IMAGE 1" TIP=false
  reset
  expect "the label smoke-full picks every image, even with no change" \
    "A_IMAGE | B_IMAGE | C_IMAGE | AB_IMAGE | FASTP_IMAGE | SOMALIER_IMAGE | PYTHON_IMAGE | OG_IMAGE" SMOKE_FULL_LABEL=true
  expect "a batch tip with no change to the image test picks nothing" "" TIP=true
  echo more >> "${tmp}/tests/smoke/README.md"
  expect "the README of tests/smoke is no change to the test" "" TIP=true
  reset
  mkdir -p "${tmp}/scripts/lib" && touch "${tmp}/scripts/lib/pypgx-writer.sh"
  expect "a writer-only change selects the row that sources the helper" "B_IMAGE 2"
  reset
  echo more >> "${tmp}/tests/smoke/b_data.sh"
  expect "a file read through another file picks the row that reads that one" "B_IMAGE 2 | FASTP_IMAGE | SOMALIER_IMAGE | PYTHON_IMAGE | OG_IMAGE 1"
  reset
  echo more >> "${tmp}/tests/smoke/c_panel.bed"
  expect "a data file a script names without its extension picks that row" "C_IMAGE 2 | FASTP_IMAGE | SOMALIER_IMAGE | PYTHON_IMAGE | OG_IMAGE 1"
  reset
  mkdir -p "${tmp}/old" && git -C "$tmp" mv tests/smoke/b_data.sh old/b_data.sh
  expect "a file moved out of tests/smoke picks the rows that read it" "B_IMAGE 2 | FASTP_IMAGE | SOMALIER_IMAGE | PYTHON_IMAGE | OG_IMAGE 1"
  git -C "$tmp" reset -q && reset && rm -rf "${tmp}/old"
  echo x > "${tmp}/tests/smoke/orphan.txt"
  expect "a file of tests/smoke that no row reads picks every image" \
    "A_IMAGE | B_IMAGE | C_IMAGE | AB_IMAGE | FASTP_IMAGE | SOMALIER_IMAGE | PYTHON_IMAGE | OG_IMAGE"
  reset
  sub $'s|^smoke/y\t1|smoke/y\t2|' "${tmp}/tests/fixtures/mirrors.tsv"
  expect "a changed pin of a smoke:VAR row of mirrors.tsv picks that image" "C_IMAGE"
  reset
  sub $'s|^smoke/z\t1|smoke/z\t2|' "${tmp}/tests/fixtures/mirrors.tsv"
  expect "a changed row read by two smoke:VAR consumers picks both images" "A_IMAGE | B_IMAGE"
  reset
  sub $'s|^case/x\t1|case/x\t2|' "${tmp}/tests/fixtures/mirrors.tsv"
  expect "a changed mirrors.tsv row that names no smoke row picks nothing" ""
  reset
  sub '\|^smoke/y|d' "${tmp}/tests/fixtures/mirrors.tsv"
  expect "a smoke:VAR row gone from mirrors.tsv picks that image" "C_IMAGE"
  reset
  echo '# changed' >> "${tmp}/scripts/ci/mirror.sh"
  expect "a change to scripts/ci/mirror.sh picks every image with mirrored files" "A_IMAGE | B_IMAGE | C_IMAGE"
  sub '\|^smoke/z|d' "${tmp}/tests/fixtures/mirrors.tsv"
  expect "mirror.sh and a removed smoke:VAR row changed together: the removed row's images too" "A_IMAGE | B_IMAGE | C_IMAGE"
  reset
  got=$( (unset SMOKE_FULL_LABEL; export TIP=yes; changed "$tmp" HEAD) 2>&1 >/dev/null; echo "rc=$?")
  if grep -q 'TIP=yes (want true or false)' <<< "$got" && grep -q 'rc=2' <<< "$got"; then echo "[PASS] TIP=yes exits 2 with its reason"
  else echo "[FAIL] TIP=yes should exit 2 naming the value: ${got}"; fails=$((fails + 1)); fi
  # --table: the other rows of the image become comments, line numbers kept.
  got=$(table "${tmp}/tests/smoke/commands.tsv" OG_IMAGE 2 | rows /dev/stdin | awk -F'\t' '$1 == "OG_IMAGE" {print $4}')
  if [ "$got" = 12 ] && [ "$(table "${tmp}/tests/smoke/commands.tsv" OG_IMAGE 2 | wc -l)" -eq "$(wc -l < "${tmp}/tests/smoke/commands.tsv")" ]; then
    echo "[PASS] --table OG_IMAGE 2 keeps row 2 alone, on its own line number"
  else echo "[FAIL] --table OG_IMAGE 2 (row lines '${got}', want 12)"; fails=$((fails + 1)); fi
  rc=0; table "${tmp}/tests/smoke/commands.tsv" OG_IMAGE 3 >/dev/null 2>&1 || rc=$?
  if [ "$rc" -ne 0 ]; then echo "[PASS] --table fails on a row the image does not have"
  else echo "[FAIL] --table OG_IMAGE 3 passed"; fails=$((fails + 1)); fi
  # --check: the clean scratch table passes; each planted fault fails with its reason.
  check_case() {  # check_case DESCRIPTION WANT_REGEX (empty: must pass)
    local out
    rc=0; out=$(check "$tmp" 2>&1) || rc=$?
    if [ -z "$2" ] && [ "$rc" -eq 0 ]; then echo "[PASS] $1"
    elif [ -n "$2" ] && [ "$rc" -ne 0 ] && grep -Eq -- "$2" <<< "$out"; then echo "[PASS] $1"
    else echo "[FAIL] $1 (exit ${rc}): ${out}"; fails=$((fails + 1)); fi
  }
  check_case "--check passes the clean table" ""
  # shellcheck disable=SC2016  # row text
  printf 'C_IMAGE\t-\t-\tsamtools view x\tsame "v" "$(echo ${B_IMAGE})" b\n' >> "${tmp}/tests/smoke/commands.tsv"
  check_case "--check fails a row that reads another image without also=" "the C_IMAGE row reads B_IMAGE without also=B_IMAGE"
  reset
  sub 's/also=A_IMAGE,also=B_IMAGE/also=A_IMAGE/' "${tmp}/tests/smoke/commands.tsv"
  check_case "--check fails a row with also= for one of the two images it reads" "the AB_IMAGE row reads B_IMAGE without also=B_IMAGE"
  reset
  # shellcheck disable=SC2016  # row text
  printf 'C_IMAGE\t-\t-\techo $AB_IMAGE_X\ttrue\n' >> "${tmp}/tests/smoke/commands.tsv"
  check_case "--check takes AB_IMAGE_X for no image name" ""
  reset
  # shellcheck disable=SC2016  # script text
  echo 'echo "$C_DATA"' >> "${tmp}/tests/smoke/c.sh"
  check_case "--check fails a script a row runs that reads a data variable without also=" "the C_IMAGE row reads C_DATA without also=C_DATA"
  reset
  # shellcheck disable=SC2016  # script text
  echo 'echo ${C_DATA}' >> "${tmp}/tests/smoke/b_data.sh"
  check_case "--check follows a script run by a script" "the B_IMAGE row reads C_DATA without also=C_DATA"
  reset
  printf '  # C_DATA is not read here\n' >> "${tmp}/tests/smoke/b.sh"
  check_case "--check skips comment lines of a script" ""
  reset
  sub $'s/^PYTHON_IMAGE\t-/PYTHON_IMAGE\tfull/' "${tmp}/tests/smoke/commands.tsv"
  check_case "--check fails a canary row marked full" "canary row PYTHON_IMAGE 1 .* is marked full"
  reset
  sub '/^SOMALIER_IMAGE/d' "${tmp}/tests/smoke/commands.tsv"
  check_case "--check fails a canary row that is gone" "canary row SOMALIER_IMAGE 1 is not in commands.tsv"
  reset
  if [ "$fails" -gt 0 ]; then echo "self-test: ${fails} case(s) failed" >&2; return 1; fi
  echo "self-test: all cases passed"
}

case "${1:-}" in
  --all) image_vars "${REPO}/versions.env" ;;
  --table) [ $# -eq 3 ] || { echo "usage: $0 --table VAR K[,K]" >&2; exit 2; }
           table "${REPO}/tests/smoke/commands.tsv" "$2" "$3" ;;
  --check) check "$REPO" ;;
  --self-test) self_test ;;
  ""|-h|--help) sed -n '2,/^set -euo/p' "$0" | sed '$d'; exit 2 ;;
  *) changed "$REPO" "$1" ;;
esac
