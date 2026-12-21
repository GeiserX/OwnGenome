#!/usr/bin/env bash
# Run the cases of tests/parity/cases.tsv against their frozen goldens.
#
#   scripts/ci/oracle-diff.sh [TOOL[/CASE] ...]
#   scripts/ci/oracle-diff.sh --self-test
#   scripts/ci/oracle-diff.sh --check-goldens
#
# OG selects an existing binary (otherwise builds a release og). PARITY_WORK
# keeps the staged inputs and actual outputs in the given absolute directory.
# PARITY_REGEN=1 writes each differing item's actual result over its golden
# (scripts/ci/regen-goldens.sh uses it); the run still reports the difference.
set -euo pipefail
export LC_ALL=C TZ=UTC
# The consumer export writes its date into the file; pin it to the day the goldens were captured.
export SOURCE_DATE_EPOCH=1795608000

ROOT=$(cd "$(dirname "$0")/../.." && pwd)
PARITY=${PARITY_DIR:-"$ROOT/tests/parity"}
CASES="$PARITY/cases.tsv"
GOLDEN="$PARITY/golden"
CAP=1000000

die() { echo "oracle-diff: $*" >&2; exit 2; }
rows() { awk '!/^[[:space:]]*(#|$)/' "$1"; }

# Goldens are real files. A symlink makes two cases share one file, so a
# regeneration of one case writes through the link into the other's golden.
links=$(cd "$ROOT" && find "${GOLDEN#"$ROOT"/}" -type l 2>/dev/null | sort)
[ -z "$links" ] || die "symlinks under ${GOLDEN#"$ROOT"/}; store real copies instead: ${links//$'\n'/ }"

# Count stored bytes across all files in each tool/case directory, including
# absence markers and checksums.
check_goldens() {
  find "$GOLDEN" -type f -exec wc -c {} + | awk -v root="$GOLDEN/" -v cap="$CAP" '
    index($0, root) {
      path = substr($0, index($0, root) + length(root))
      if (split(path, parts, "/") < 3) { print "invalid golden path: " path; bad = 1; next }
      sizes[parts[1] "/" parts[2]] += $1
      total += $1
      files++
    }
    END {
      for (id in sizes) {
        if (sizes[id] > cap) { printf "%s: %d bytes exceeds %d\n", id, sizes[id], cap; bad = 1 }
        if (sizes[id] > max) max = sizes[id]
        cases++
      }
      printf "Goldens: %d bytes in %d files across %d cases (largest case %d bytes, cap %d)\n", total, files, cases, max, cap
      exit (bad || !files)
    }'
}

stage() {
  local dir=$1 item gen cache
  local -a items
  IFS=, read -r -a items <<< "$2"
  for item in "${items[@]}"; do
    case "$item" in
      -) ;;
      gen:*)
        gen=${item#gen:}
        cache="$WORK/gen/$gen"
        if [ ! -d "$cache" ]; then
          mkdir -p "$cache"
          (cd "$cache" && bash "$PARITY/gen/$gen") || die "generator $gen failed"
        fi
        cp -pR "$cache"/. "$dir"/ ;;
      fixture:*)
        tar -xzf "$GOLDEN/fixtures/${item#fixture:}/inputs.tar.gz" -C "$dir" ;;
      *)
        [ -f "$PARITY/inputs/$item" ] || die "missing input $item"
        cp -p "$PARITY/inputs/$item" "$dir"/ ;;
    esac
  done
}

new_files() {
  (cd "$1" && find . -type f -print | sed 's|^\./||' | sort | comm -23 - "$2")
}

digest() {
  "$OG" dev parity-compare --canonical "$1" "$2" | sha256sum | awk 'NR == 1 {print $1}'
}

difference() {
  local kind=$1 expected=$2 actual=$3 want got status=0
  if [ -f "$expected.absent" ]; then
    if [ -e "$expected" ] || [ -e "$expected.sha256" ]; then
      echo "conflicting goldens"
    elif [ -e "$actual" ]; then
      echo "expected absence, but og wrote a file"
    fi
  elif [ -f "$expected.sha256" ]; then
    if [ -e "$expected" ]; then echo "conflicting goldens"; return; fi
    if [ ! -f "$actual" ]; then echo "expected a checksummed file, but og did not write it"; return; fi
    want=$(cat "$expected.sha256")
    if ! [[ "$want" =~ ^[a-f0-9]{64}$ ]]; then echo "invalid golden checksum"; return; fi
    got=$(digest "$kind" "$actual") || { echo "cannot checksum output ($kind)"; return; }
    [ "$got" = "$want" ] || echo "checksum differs (expected $want, got $got)"
  elif [ -f "$expected" ]; then
    if [ ! -f "$actual" ]; then echo "expected a file, but og did not write it"; return; fi
    got=$("$OG" dev parity-compare "$kind" "$expected" "$actual" 2>&1) || status=$?
    case "$status" in
      0) ;;
      1) echo "$got" ;;
      *) echo "cannot compare ($got)" ;;
    esac
  else
    echo "no golden for this item"
  fi
}

# regen_item KIND GOLDEN ACTUAL MARK: write ACTUAL over GOLDEN in the form the
# golden has. A checksum stays a checksum. When og wrote nothing, the golden
# goes; it becomes an absence marker when MARK is set (the case names the item
# or already marks it absent). When og wrote a file, a plain copy.
regen_item() {
  local kind=$1 expected=$2 actual=$3 mark=$4
  mkdir -p "$(dirname "$expected")"
  if [ ! -e "$actual" ]; then
    rm -f "$expected" "$expected.sha256"
    if [ -n "$mark" ]; then : > "$expected.absent"; fi
  elif [ -f "$expected.sha256" ]; then
    rm -f "$expected" "$expected.absent"
    digest "$kind" "$actual" > "$expected.sha256"
  else
    rm -f "$expected.absent"
    cp "$actual" "$expected"
  fi
}

# The two Yleaf data-path messages report the staged working directory.
# Preserve the rest of each line, including the name under that directory.
normalize_path() {
  CASE_PATH=$1 awk '{
    s = $0; from = ENVIRON["CASE_PATH"]; result = ""
    while ((i = index(s, from))) {
      result = result substr(s, 1, i - 1) "<case-dir>"
      s = substr(s, i + length(from))
    }
    print result s
  }' "$2" > "$2.normalized"
  mv "$2.normalized" "$2"
}

FAILS=0
ITEMS=0
report() {
  printf '%-7s %s/%s %s%s\n' "$1" "$2" "$3" "$4" "${5:+: $5}"
  ITEMS=$((ITEMS + 1))
  if [ "$1" != ok ]; then FAILS=$((FAILS + 1)); fi
}

# kind_for ITEM SPEC: the compare kind of ITEM. SPEC is one kind, or a
# space-separated list of GLOB=KIND (the first glob ITEM matches, as in
# [[ ITEM == GLOB ]]) ending in the kind of every other item:
# "*.zip=zip-content bytes". A list starts with GLOB=KIND, whose text before
# the first = has no colon, so a kind such as mask:REGEX is never split.
kind_for() {
  local item=$1 spec=$2 el glob first=${2%% *}
  local -a els
  case "${first%%=*}" in *:*) printf '%s\n' "$spec"; return ;; esac
  [[ "$first" == *=* ]] || { printf '%s\n' "$spec"; return; }
  read -r -a els <<< "$spec"   # read, not word splitting: no file name expansion
  for el in "${els[@]}"; do
    if [[ "$el" == *=* && "${el%%=*}" != *:* ]]; then
      glob=${el%%=*}
      # shellcheck disable=SC2053  # the glob is meant to match
      if [[ "$item" == $glob ]]; then printf '%s\n' "${el#*=}"; return; fi
    else
      printf '%s\n' "$el"
      return
    fi
  done
  die "compare kinds '${spec}' end without the kind of every other item (${item})"
}

run_case() {
  local tool=$1 case=$2 inputs=$3 args=$4 outputs=$5 kind=$6 prefix=$7
  local work="$WORK/run/$tool/$case" expected="$GOLDEN/$tool/$case"
  local file actual item k override why mark input=/dev/null rc=0
  local -a argv prefixv named overrides
  if [ ! -d "$expected" ]; then
    report DIFF "$tool" "$case" goldens "missing case directory"
    return
  fi
  read -r -a argv <<< "$args"
  read -r -a prefixv <<< "$prefix"
  IFS=, read -r -a named <<< "$outputs"
  IFS=';' read -r -a overrides <<< "$kind"
  rm -rf "$work"
  mkdir -p "$work/files" "$work/result"
  stage "$work/files" "$inputs"
  (cd "$work/files" && find . -type f -print | sed 's|^\./||' | sort) > "$work/staged"
  [ ! -f "$work/files/stdin" ] || input="$work/files/stdin"
  (cd "$work/files" && "$OG" "${prefixv[@]}" "${argv[@]}") < "$input" \
    > "$work/result/stdout" 2> "$work/result/stderr" || rc=$?
  printf '%s\n' "$rc" > "$work/result/exit"
  case "$tool/$case" in
    y-yleaf-positions/data) normalize_path "$work/files" "$work/result/stdout" ;;
    y-yleaf-positions/no-tree) normalize_path "$work/files" "$work/result/stderr" ;;
  esac

  {
    printf '%s\n' exit stdout stderr "${named[@]}"
    new_files "$work/files" "$work/staged"
    (cd "$expected" && find . -type f -print | sed -e 's|^\./||' -e 's/\.absent$//' -e 's/\.sha256$//')
  } | sort -u > "$work/items"
  while IFS= read -r item; do
    case "$item" in
      -) continue ;;
      exit | stdout | stderr) actual="$work/result/$item"; k=bytes ;;
      *)
        actual="$work/files/$item"
        k=$(kind_for "$item" "${overrides[0]}")
        for override in "${overrides[@]:1}"; do
          # shellcheck disable=SC2053  # the left side is a glob on purpose
          if [[ "$item" == ${override%%=*} ]]; then k=${override#*=}; fi
        done ;;
    esac
    file="$expected/$item"
    why=$(difference "$k" "$file" "$actual")
    if [ -n "$why" ]; then
      report DIFF "$tool" "$case" "$item" "$why"
      if [ -n "${PARITY_REGEN:-}" ]; then
        mark=
        if [ -e "$file.absent" ] || [[ ",$outputs," == *",$item,"* ]]; then mark=1; fi
        regen_item "$k" "$file" "$actual" "$mark"
      fi
    else report ok "$tool" "$case" "$item"; fi
  done < "$work/items"
  if [ -z "${PARITY_WORK:-}" ]; then rm -rf "$work"; fi
}

# selected TOOL CASE: 0 when no CASE argument was given, or one names it.
selected() {
  [ "${#PICK[@]}" -eq 0 ] && return 0
  local p
  for p in "${PICK[@]}"; do [ "$p" = "$1" ] || [ "$p" = "$1/$2" ] && return 0; done
  return 1
}

find_og() {
  if [ -n "${OG:-}" ]; then [ -x "$OG" ] || die "OG=${OG} is not executable"; return; fi
  OG="${CARGO_TARGET_DIR:-${ROOT}/rust/target}/release/og"
  if [ ! -x "$OG" ] || [ -n "$(find "${ROOT}/rust" -path "${ROOT}/rust/target" -prune -o -newer "$OG" -type f -print -quit)" ]; then
    echo "Building og (cargo build --release) ..."
    (cd "${ROOT}/rust" && cargo build -q --release --locked -p og) || die "cargo build failed"
  fi
}

run_all() {
  find_og
  export OG OG_BIN_TABLES="$ROOT/bin"
  local tool case inputs args outputs kind prefix extra n=0
  while IFS=$'\t' read -r tool case inputs args outputs kind prefix extra; do
    selected "$tool" "$case" || continue
    [ -n "$prefix" ] && [ -z "$extra" ] || die "cases.tsv row $tool/$case: expected 7 columns"
    n=$((n + 1))
    run_case "$tool" "$case" "$inputs" "$args" "$outputs" "$kind" "$prefix"
  done < <(rows "$CASES")
  [ "$n" -gt 0 ] || die "no case matched: ${PICK[*]:-every case}"
  if [ "$FAILS" -gt 0 ]; then
    echo "oracle-diff: $FAILS of $ITEMS items in $n cases differ"
    return 1
  fi
  echo "oracle-diff: all $ITEMS items in $n cases agree"
}

# regen_self_test: scripts/ci/regen-goldens.sh in a throwaway repository with
# one fake case, whose fake og may write an extra.vcf, a name the top
# .gitignore leaves out. Uses st, real, n and found of self_test.
regen_self_test() {
  local r="$st/regen" id=(-c user.name=GeiserX -c user.email=9169332+GeiserX@users.noreply.github.com)
  mkdir -p "$r/scripts/ci" "$r/tests/parity/inputs" "$r/tests/parity/golden/fake/copy"
  cp "$ROOT/scripts/ci/oracle-diff.sh" "$ROOT/scripts/ci/regen-goldens.sh" "$r/scripts/ci/"
  cp "$ROOT/tests/parity/.gitignore" "$r/tests/parity/.gitignore"
  printf '*.vcf\n' > "$r/.gitignore"
  printf 'a\tb\n' > "$r/tests/parity/inputs/in.tsv"
  printf 'fake\tcopy\tin.tsv\t \tout.tsv\tbytes\tfake echo\n' > "$r/tests/parity/cases.tsv"
  cp "$r/tests/parity/inputs/in.tsv" "$r/tests/parity/golden/fake/copy/out.tsv"
  printf '0\n' > "$r/tests/parity/golden/fake/copy/exit"
  printf 'copied\n' > "$r/tests/parity/golden/fake/copy/stdout"
  : > "$r/tests/parity/golden/fake/copy/stderr"
  git -C "$r" init -q
  git -C "$r" add -A
  git "${id[@]}" -C "$r" commit -q -m main

  # regen LABEL PLANT WANT_RC [TEXT]: run it on a clean copy of main and
  # require exit WANT_RC and, when given, TEXT in its output.
  regen() {
    local label=$1 plant=$2 want=$3 text=${4:-}
    git -C "$r" reset -q --hard
    git -C "$r" clean -q -fdx
    rc=0
    log=$(cd "$r" && OG="$st/bin/og" OG_REAL="$real" OG_FAKE_PLANT="$plant" PARITY_DIR='' PARITY_WORK='' \
      bash scripts/ci/regen-goldens.sh HEAD HEAD car=HEAD 2>&1) || rc=$?
    n=$((n + 1))
    if [ "$rc" -eq "$want" ] && { [ -z "$text" ] || grep -qF -- "$text" <<< "$log"; }; then
      echo "ok      regen-goldens: $label"
    else
      printf 'WRONG   regen-goldens: %s (exit %s)\n%s\n' "$label" "$rc" "$log"
      found=$((found + 1))
    fi
  }
  regen "nothing changed passes" "" 0 "nothing to commit"
  regen "a new golden the top .gitignore names is unclaimed" vcf 1 '"fake/copy/extra.vcf"'
  git -C "$r" reset -q --hard
  git -C "$r" clean -q -fdx
  printf 'extra.vcf\nstray.vcf\n' > "$r/tests/parity/golden/fake/.gitignore"
  git -C "$r" add -f tests/parity/golden/fake/.gitignore
  git "${id[@]}" -C "$r" commit -q -m 'ignore inside the goldens'
  regen "a new golden a stray ignore rule hides is still unclaimed" vcf 1 '"fake/copy/extra.vcf"'
  git -C "$r" reset -q --hard
  : > "$r/tests/parity/golden/fake/copy/stray.vcf"
  rc=0
  log=$(cd "$r" && OG="$st/bin/og" OG_REAL="$real" PARITY_DIR='' PARITY_WORK='' \
    bash scripts/ci/regen-goldens.sh HEAD HEAD car=HEAD 2>&1) || rc=$?
  n=$((n + 1))
  if [ "$rc" -eq 2 ] && grep -qF "ignored files under" <<< "$log"; then
    echo "ok      regen-goldens: an ignored file under the goldens stops it at the start"
  else
    printf 'WRONG   regen-goldens: ignored file at the start (exit %s)\n%s\n' "$rc" "$log"
    found=$((found + 1))
  fi

  # Two cars edit one masked line in different characters, and the tip keeps
  # one car's text. Parity passes, so no case is regenerated, yet the claimed
  # text holds both edits: it must be offered, accepted, and committed.
  local m="$st/regen-mask" g=tests/parity/golden/fake/copy
  mkdir -p "$m/scripts/ci" "$m/tests/parity/inputs" "$m/$g"
  cp "$ROOT/scripts/ci/oracle-diff.sh" "$ROOT/scripts/ci/regen-goldens.sh" "$m/scripts/ci/"
  cp "$ROOT/tests/parity/.gitignore" "$m/tests/parity/.gitignore"
  printf 'masked: ab\n' > "$m/tests/parity/inputs/in.tsv"
  printf 'fake\tcopy\tin.tsv\t \tout.tsv\tmask:^masked:\tfake echo\n' > "$m/tests/parity/cases.tsv"
  printf 'masked: ab\n' > "$m/$g/out.tsv"
  printf '0\n' > "$m/$g/exit"
  printf 'copied\n' > "$m/$g/stdout"
  : > "$m/$g/stderr"
  git -C "$m" init -q
  git -C "$m" add -A
  git "${id[@]}" -C "$m" commit -q -m main
  git -C "$m" tag main-ref
  printf 'masked: aB\n' > "$m/$g/out.tsv"
  git "${id[@]}" -C "$m" commit -q -am 'car b'
  git -C "$m" tag car-b
  git -C "$m" checkout -q main-ref
  printf 'masked: Ab\n' > "$m/$g/out.tsv"
  git "${id[@]}" -C "$m" commit -q -am 'car a'
  rc=0
  log=$(cd "$m" && OG="$st/bin/og" OG_REAL="$real" PARITY_DIR='' PARITY_WORK='' \
    bash scripts/ci/regen-goldens.sh main-ref HEAD a=HEAD b=car-b 2>&1) || rc=$?
  n=$((n + 1))
  if [ "$rc" -eq 0 ] && [ "$(git -C "$m" show "HEAD:$g/out.tsv")" = 'masked: AB' ]; then
    echo "ok      regen-goldens: a passing case is offered the claimed text of two cars"
  else
    printf 'WRONG   regen-goldens: a passing case is offered the claimed text (exit %s)\n%s\n' "$rc" "$log"
    found=$((found + 1))
  fi
  # The same on a line no mask hides: the harness refuses the claimed text,
  # the tip's golden comes back, and the claim check reports the lost edit.
  printf 'x: Ab\n' > "$m/tests/parity/inputs/in.tsv"
  printf 'x: ab\n' > "$m/$g/out.tsv"
  git "${id[@]}" -C "$m" commit -q -am 'main 2'
  git -C "$m" tag main-ref2
  printf 'x: aB\n' > "$m/$g/out.tsv"
  git "${id[@]}" -C "$m" commit -q -am 'car b 2'
  git -C "$m" tag car-b2
  git -C "$m" checkout -q main-ref2
  printf 'x: Ab\n' > "$m/$g/out.tsv"
  git "${id[@]}" -C "$m" commit -q -am 'car a 2'
  rc=0
  log=$(cd "$m" && OG="$st/bin/og" OG_REAL="$real" PARITY_DIR='' PARITY_WORK='' \
    bash scripts/ci/regen-goldens.sh main-ref2 HEAD a=HEAD b=car-b2 2>&1) || rc=$?
  n=$((n + 1))
  if [ "$rc" -eq 1 ] && grep -qF "1 goldens offered the claimed text, 1 cases refused it" <<< "$log" &&
    grep -qF '"kind": "lost"' <<< "$log" && [ "$(cat "$m/$g/out.tsv")" = 'x: Ab' ]; then
    echo "ok      regen-goldens: a passing case that refuses the claimed text keeps its golden"
  else
    printf 'WRONG   regen-goldens: a passing case that refuses the claimed text (exit %s)\n%s\n' "$rc" "$log"
    found=$((found + 1))
  fi
}

self_test() {
  find_og
  local real=$OG st="$WORK/self" found=0 n=0 log rc
  local case_dir="$st/parity/golden/fake/copy"
  mkdir -p "$st/parity/inputs" "$case_dir" "$st/bin"
  printf 'a\tb\n' > "$st/parity/inputs/in.tsv"
  cp -p "$st/parity/inputs/in.tsv" "$case_dir/out.tsv"
  printf '0\n' > "$case_dir/exit"
  printf 'copied\n' > "$case_dir/stdout"
  : > "$case_dir/stderr"
  : > "$case_dir/never.absent"
  cat > "$st/bin/og" <<'FAKE'
#!/usr/bin/env bash
set -eu
if [ "$1" = dev ]; then exec "$OG_REAL" "$@"; fi
cp in.tsv out.tsv
case "${OG_FAKE_PLANT:-}" in
  byte) printf 'a\tc\n' > out.tsv ;;
  missing) rm out.tsv ;;
  extra) echo x > extra.txt ;;
  absent) echo x > never ;;
  vcf) echo x > extra.vcf ;;
  exit) exit 3 ;;
  stdout) echo changed; exit 0 ;;
  stderr) echo changed >&2 ;;
esac
echo copied
FAKE
  chmod 755 "$st/bin/og"
  printf 'fake\tcopy\tin.tsv\t \tout.tsv,never\t%s\tfake echo\n' '*.zip=zip-content out.*=tsv bytes' > "$st/parity/cases.tsv"

  expect() {
    local label=$1 plant=$2 reject=${3:-}
    rc=0
    log=$(OG="$st/bin/og" OG_REAL="$real" OG_FAKE_PLANT="$plant" PARITY_DIR="$st/parity" \
      PARITY_WORK='' bash "$0" 2>&1) || rc=$?
    n=$((n + 1))
    if { [ -z "$reject" ] && [ "$rc" -eq 0 ]; } ||
      { [ -n "$reject" ] && [ "$rc" -eq 1 ] && grep -qF "fake/copy $reject:" <<< "$log"; }; then
      echo "ok      $label"
    else
      printf 'WRONG   %s (exit %s)\n%s\n' "$label" "$rc" "$log"
      found=$((found + 1))
    fi
  }

  expect "matching outputs and an absent named file pass" ""
  expect "a changed field, using its own comparison kind, fails" byte out.tsv
  expect "a missing file fails" missing out.tsv
  expect "an unexpected file fails" extra extra.txt
  expect "a file with an absence marker fails if written" absent never
  expect "a changed exit code fails" exit exit
  expect "changed stdout fails" stdout stdout
  expect "changed stderr fails" stderr stderr
  printf 'fake\tcopy\tin.tsv\t \tout.tsv,never\tbytes\tfake echo\n' > "$st/parity/cases.tsv"
  digest bytes "$case_dir/out.tsv" > "$case_dir/out.tsv.sha256"
  rm -f "$case_dir/out.tsv"
  expect "a matching checksum passes" ""
  expect "a changed file fails its checksum" byte out.tsv
  printf 'fake\tcopy\tin.tsv\t \tout.tsv,never\t%s\tfake echo\n' 'mask:^masked:' > "$st/parity/cases.tsv"
  printf 'masked: expected\na\tb\n' > "$st/parity/inputs/in.tsv"
  digest 'mask:^masked:' "$st/parity/inputs/in.tsv" > "$case_dir/out.tsv.sha256"
  printf 'masked: actual\na\tb\n' > "$st/parity/inputs/in.tsv"
  expect "a changed masked line keeps the same checksum" ""
  printf 'masked: actual\na\tc\n' > "$st/parity/inputs/in.tsv"
  expect "a changed unmasked line fails its checksum" "" out.tsv
  echo x > "$case_dir/gone.txt"
  OG="$st/bin/og" OG_REAL="$real" PARITY_DIR="$st/parity" PARITY_WORK='' PARITY_REGEN=1 \
    bash "$0" > /dev/null 2>&1 || true
  n=$((n + 1))
  if [ -f "$case_dir/out.tsv" ] || [ ! -f "$case_dir/out.tsv.sha256" ]; then
    printf 'WRONG   %s\n' "PARITY_REGEN must keep a checksum golden a checksum"
    found=$((found + 1))
  else
    echo "ok      PARITY_REGEN keeps a checksum golden a checksum"
  fi
  n=$((n + 1))
  if [ -e "$case_dir/gone.txt" ] || [ -e "$case_dir/gone.txt.absent" ] || [ ! -f "$case_dir/never.absent" ]; then
    printf 'WRONG   %s\n' "PARITY_REGEN must drop an unnamed golden og no longer writes, with no absence marker"
    found=$((found + 1))
  else
    echo "ok      PARITY_REGEN drops an unnamed golden og no longer writes, with no absence marker"
  fi
  expect "PARITY_REGEN writes the changed result over its golden" ""
  dd if=/dev/zero of="$case_dir/cap-probe" bs=1000001 count=1 2>/dev/null
  n=$((n + 1))
  rc=0
  log=$(PARITY_DIR="$st/parity" bash "$0" --check-goldens 2>&1) || rc=$?
  if [ "$rc" -eq 1 ] && grep -qF "bytes exceeds 1000000" <<< "$log"; then
    echo "ok      an oversized case fails the cap check"
  else
    printf 'WRONG   oversized case (exit %s)\n%s\n' "$rc" "$log"
    found=$((found + 1))
  fi
  regen_self_test
  if "$real" dev parity-compare --self-test; then :; else found=$((found + 1)); fi
  n=$((n + 1))
  if "$real" dev golden-claims --self-test; then :; else found=$((found + 1)); fi
  n=$((n + 1))
  if [ "$found" -gt 0 ]; then
    echo "oracle-diff self-test: $found of $n checks went wrong"
    return 1
  fi
  echo "oracle-diff self-test: all $n checks came out as they must"
}

WORK=${PARITY_WORK:-}
if [ -z "$WORK" ]; then
  WORK=$(mktemp -d "${TMPDIR:-/tmp}/oracle-diff.XXXXXX")
  trap 'rm -rf "$WORK"' EXIT
fi
PICK=()
case "${1:-}" in
  --self-test) self_test ;;
  --check-goldens) check_goldens ;;
  -h | --help) sed -n '2,/^set -euo/p' "$0" | sed '$d; s/^# \{0,1\}//' ;;
  *) PICK=("$@"); run_all ;;
esac
