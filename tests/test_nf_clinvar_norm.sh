#!/usr/bin/env bash
# Listed case 2 of docs/design/cache-keys.md: the Nextflow ClinVar screen
# must not reuse a normalised ClinVar copy because it is newer than the file
# beside it. A ClinVar file replaced by one with an older modification time
# (a copy that kept its times, an older download put back) was screened with
# the previous release's copy.
#
# CLINVAR_NORM (modules/local/clinvar_norm/main.nf) now normalises the run's
# ClinVar file, and CLINVAR_SCREEN takes its output as a staged input. As in
# tests/test_vcf_precheck_samples.sh, each script: block is rendered as
# Nextflow would (Groovy escapes, the few ${...} it uses) and run under bash
# with a fake bcftools on PATH:
#
#   1. CLINVAR_NORM normalises the staged ClinVar file, on the contigs the
#      reference has;
#   2. CLINVAR_SCREEN's step 1, in a task whose ClinVar link points into a
#      folder that also holds an older release's normalised copy with a newer
#      time, uses the staged copy of this release (on main it took the old
#      copy);
#   3. ClinVar, the reference and their indexes are inputs of CLINVAR_NORM,
#      each with its digest from content_id, so a resumed run with another
#      release runs it again, and workflows/pgx.nf hands its output to
#      CLINVAR_SCREEN;
#   4. CLINVAR_NORM checks its staged bytes: og cache verify with each
#      input's digest before its first read, og cache verify --unchanged
#      after its last (tests/test_nf_clinvar_norm_resume.sh runs both on
#      files replaced after the launch).
#   5. ClinVar and the reference with no contig in common stop
#      CLINVAR_NORM before it normalises, as step 06 and CLINVAR_SCREEN do;
#   6. a contig only the conflicting subset has records on stays in the copy, as
#      in CLINVAR_SCREEN's own contig list, and workflows/pgx.nf gives the subset
#      and its index with their digests;
#   7. a remote file (its id is "remote") is left out of og cache verify, and
#      the local files are still checked.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

NORM_NF="${REPO}/modules/local/clinvar_norm/main.nf"
SCREEN_NF="${REPO}/modules/local/clinvar_screen/main.nf"

# render FILE PROCESS FROM TO VAR=VALUE...: the lines of PROCESS's script:
# block from the first line matching FROM up to the line before the first
# matching TO (an empty FROM or TO: the block's start or end), with Groovy's
# escapes and the ${...} given resolved. An unknown ${...} fails, so a new
# value in the block updates this test instead of running a script with a
# hole in it.
render() {
  local file=$1 proc=$2 from=$3 to=$4
  shift 4
  awk -v proc="$proc" -v from="$from" -v to="$to" -v vars="$*" '
    function die(m) { print m > "/dev/stderr"; bad = 1; exit 1 }
    BEGIN { n = split(vars, kv, " "); for (i = 1; i <= n; i++) { e = index(kv[i], "="); v[substr(kv[i], 1, e - 1)] = substr(kv[i], e + 1) } }
    $0 ~ "^process " proc " \\{" { inproc = 1; next }
    inproc && /^}/ { inproc = 0 }
    inproc && /^    script:/ { inscript = 1; next }
    inscript && /^    """/ { if (open) { inscript = 0; open = 0 } else open = 1; next }
    inscript && open {
      if (from != "" && !started) { if ($0 ~ from) started = 1; else next }
      if (to != "" && $0 ~ to) { inscript = 0; next }
      body = body $0 "\n"
    }
    END {
      if (bad) exit 1
      if (body == "") die("could not find the script: block of " proc)
      esc["\\"] = "\\"; esc["$"] = "$"; esc["n"] = "\n"; esc["t"] = "\t"; esc["\""] = "\""; esc["\047"] = "\047"
      out = ""; m = length(body)
      for (i = 1; i <= m; i++) {
        ch = substr(body, i, 1)
        if (ch == "\\" && i < m && substr(body, i + 1, 1) != "\n") {
          nx = substr(body, i + 1, 1)
          if (!(nx in esc)) die("unexpected Groovy escape \\" nx " in " proc)
          out = out esc[nx]; i++
        } else if (substr(body, i, 2) == "${" && (j = index(substr(body, i + 2), "}"))) {
          e = substr(body, i + 2, j - 1)
          if (e ~ /^task\.container/) out = out "test"
          else if (e in v) out = out v[e]
          else die("unknown Groovy value in " proc ": ${" e "}")
          i += j + 1
        } else out = out ch
      }
      printf "%s", out
    }' "$file"
}

# --- a fake bcftools over plain-text "VCFs" ------------------------------------
mkdir -p "${WORK}/bin"
export CALL_LOG="${WORK}/calls.log"
cat > "${WORK}/bin/bcftools" <<'FAKE'
#!/usr/bin/env bash
# The calls CLINVAR_NORM makes, over plain text: a header line per release,
# then CHROM POS REF ALT records.
printf 'bcftools %s\n' "$*" >> "$CALL_LOG"
case "$1 ${2:-}" in
  "query -f") awk -F'\t' '!/^#/ { print $1 }' "$4" ;;
  "index -t") : > "$3.tbi" ;;
  "view -T")
    # view -T TARGETS -Ou FILE: the records on the targets' contigs
    awk -F'\t' 'FNR == NR { keep[$1] = 1; next } /^#/ || ($1 in keep)' "$3" "$5" ;;
  "norm -m")
    # norm -m -any -c w -f REF -Oz -o OUT -: marks what it normalised
    [ "$3 $4 $5 $6 $8 $9 ${11}" = "-any -c w -f -Oz -o -" ] || { echo "fake bcftools: unexpected norm call: $*" >&2; exit 2; }
    { echo "##normalised"; cat; } > "${10}" ;;
  *) echo "fake bcftools: unexpected call: $*" >&2; exit 2 ;;
esac
FAKE
# og: the task's og cache verify calls, logged in order with bcftools's.
cat > "${WORK}/bin/og" <<'FAKE'
#!/usr/bin/env bash
printf 'og %s\n' "$*" >> "$CALL_LOG"
[ "$1 $2" = "cache verify" ] || { echo "fake og: unexpected call: $*" >&2; exit 2; }
FAKE
chmod +x "${WORK}/bin/bcftools" "${WORK}/bin/og"

# Literal dollar signs must survive Groovy before the rendered bash runs.
# shellcheck disable=SC2016  # Match literal dollar signs in the Groovy source.
if sed -n '/^    script:/,/^    stub:/p' "$NORM_NF" | grep -nE '(^|[^\\])\$([^[:alpha:]_{]|$)'; then
  fail "CLINVAR_NORM has an unescaped literal dollar in its Groovy script block"
fi

# --- 1. CLINVAR_NORM over this release -------------------------------------------
NT="${WORK}/norm-task"
mkdir -p "$NT" "${WORK}/release"
printf '##release=NEW\nchr1\t100\tA\tG\nchrUn_NT_1\t5\tC\tT\n' > "${WORK}/release/clinvar.vcf.gz"
: > "${WORK}/release/clinvar.vcf.gz.tbi"
printf 'chr1\t1000\t6\t1000\t1001\n' > "${NT}/ref.fa.fai"
: > "${NT}/ref.fa"
ln -s "${WORK}/release/clinvar.vcf.gz" "${NT}/clinvar.vcf.gz"
ln -s "${WORK}/release/clinvar.vcf.gz.tbi" "${NT}/clinvar.vcf.gz.tbi"
if render "$NORM_NF" CLINVAR_NORM '' '' clinvar=clinvar.vcf.gz reference=ref.fa reference_fai=ref.fa.fai \
     clinvar_index=clinvar.vcf.gz.tbi clinvar_id=ID_CV clinvar_index_id=ID_TBI reference_id=ID_REF \
     reference_fai_id=ID_FAI has_conflicting=no conflicting_pairs= task.process=CLINVAR_NORM > "${WORK}/norm.sh" &&
   (cd "$NT" && PATH="${WORK}/bin:${PATH}" bash -euo pipefail "${WORK}/norm.sh") > "${WORK}/norm.out" 2>&1; then
  if grep -q '##normalised' "${NT}/clinvar_norm.vcf.gz" && grep -q 'release=NEW' "${NT}/clinvar_norm.vcf.gz" &&
     grep -q $'^chr1\t100' "${NT}/clinvar_norm.vcf.gz" && ! grep -q chrUn_NT_1 "${NT}/clinvar_norm.vcf.gz" &&
     [ -e "${NT}/clinvar_norm.vcf.gz.tbi" ]; then
    pass "CLINVAR_NORM normalises the staged ClinVar file on the reference's contigs"
  else
    fail "CLINVAR_NORM wrote: $(tr '\n' '|' < "${NT}/clinvar_norm.vcf.gz")"
  fi
else
  fail "CLINVAR_NORM did not run: $(tr '\n' '|' < "${WORK}/norm.out" 2>/dev/null)"
fi

# --- 4. the task checks its staged bytes, before its first read and after its last --
first=$(sed -n 1p "$CALL_LOG" 2>/dev/null)
last=$(sed -n '$p' "$CALL_LOG" 2>/dev/null)
if [ "$first" = 'og cache verify ID_CV clinvar.vcf.gz ID_TBI clinvar.vcf.gz.tbi ID_REF ref.fa ID_FAI ref.fa.fai' ] &&
   [ "$last" = 'og cache verify --unchanged' ]; then
  pass "CLINVAR_NORM verifies each staged input's digest before it reads one, and that none changed after"
else
  fail "CLINVAR_NORM's calls: $(tr '\n' '|' < "$CALL_LOG" 2>/dev/null)"
fi

# --- 5. no contig in common stops the task before it normalises -------------------
# A ClinVar file named 1, 2... against a chr-named reference: the targets are
# empty, and an empty copy would give every screen no hits that look clean.
ET="${WORK}/empty-task"
mkdir -p "$ET" "${WORK}/unnamed"
printf '##release=NEW\n1\t100\tA\tG\n' > "${WORK}/unnamed/clinvar.vcf.gz"
: > "${WORK}/unnamed/clinvar.vcf.gz.tbi"
printf 'chr1\t1000\t6\t1000\t1001\n' > "${ET}/ref.fa.fai"
: > "${ET}/ref.fa"
ln -s "${WORK}/unnamed/clinvar.vcf.gz" "${ET}/clinvar.vcf.gz"
ln -s "${WORK}/unnamed/clinvar.vcf.gz.tbi" "${ET}/clinvar.vcf.gz.tbi"
rc=0
(cd "$ET" && CALL_LOG="${WORK}/empty-calls.log" PATH="${WORK}/bin:${PATH}" bash -euo pipefail "${WORK}/norm.sh") > "${WORK}/empty.out" 2>&1 || rc=$?
if [ "$rc" -ne 0 ] && grep -q 'have no contig name in common' "${WORK}/empty.out" &&
   grep -q 'not chr-named' "${WORK}/empty.out" &&
   ! grep -q 'bcftools view' "${WORK}/empty-calls.log" && [ ! -e "${ET}/clinvar_norm.vcf.gz" ]; then
  pass "CLINVAR_NORM stops, naming both files, when ClinVar and the reference share no contig"
else
  fail "CLINVAR_NORM with no contig in common: exit ${rc}, $(tr '\n' '|' < "${WORK}/empty.out"), calls $(tr '\n' '|' < "${WORK}/empty-calls.log" 2>/dev/null)"
fi

# --- 6. the conflicting subset's own contig ----------------------------------------
CT="${WORK}/conflicting-task"
mkdir -p "$CT"
printf 'chr2\t7\tC\tT\n' > "${CT}/clinvar_conflicting_plp.vcf.gz"
printf 'chr1\t1000\t6\t1000\t1001\nchr2\t1000\t6\t1000\t1001\nchr3\t1000\t6\t1000\t1001\n' > "${CT}/ref.fa.fai"
: > "${CT}/ref.fa"
printf '##release=NEW\nchr1\t100\tA\tG\n' > "${CT}/clinvar.vcf.gz"
: > "${CT}/clinvar.vcf.gz.tbi"
if render "$NORM_NF" CLINVAR_NORM '' '' clinvar=clinvar.vcf.gz reference=ref.fa reference_fai=ref.fa.fai \
     clinvar_index=clinvar.vcf.gz.tbi clinvar_id=ID_CV clinvar_index_id=ID_TBI reference_id=ID_REF \
     reference_fai_id=ID_FAI has_conflicting=yes conflicting_pairs=ID_CONF%f task.process=CLINVAR_NORM | sed 's/ID_CONF%f/ID_CONF f/' > "${WORK}/conf.sh" &&
   (cd "$CT" && CALL_LOG="${WORK}/conf-calls.log" PATH="${WORK}/bin:${PATH}" bash -euo pipefail "${WORK}/conf.sh") > "${WORK}/conf.out" 2>&1 &&
   [ "$(cut -f1 "${CT}/clinvar_targets.tsv" | paste -sd, -)" = chr1,chr2 ] &&
   grep -q '^og cache verify .* ID_CONF f$' "${WORK}/conf-calls.log"; then
  pass "CLINVAR_NORM keeps the contig only the conflicting subset has, and verifies the subset"
else
  fail "CLINVAR_NORM with a conflicting subset on chr2: targets $(cut -f1 "${CT}/clinvar_targets.tsv" 2>/dev/null | paste -sd, -), $(tr '\n' '|' < "${WORK}/conf.out" 2>/dev/null)"
fi

# --- 7. a remote ClinVar file has no digest to check -----------------------------------
RT="${WORK}/remote-task"
mkdir -p "$RT"
cp -P "${NT}/clinvar.vcf.gz" "${NT}/clinvar.vcf.gz.tbi" "${NT}/ref.fa" "${NT}/ref.fa.fai" "$RT"
for ids in "remote remote ID_REF ID_FAI" "remote remote remote remote"; do
  read -r c ci r ri <<<"$ids"
  rm -f "${WORK}/remote-calls.log"
  if render "$NORM_NF" CLINVAR_NORM '' '' clinvar=clinvar.vcf.gz reference=ref.fa reference_fai=ref.fa.fai \
       clinvar_index=clinvar.vcf.gz.tbi clinvar_id="$c" clinvar_index_id="$ci" reference_id="$r" \
       reference_fai_id="$ri" has_conflicting=no conflicting_pairs= task.process=CLINVAR_NORM > "${WORK}/remote.sh" &&
     (cd "$RT" && CALL_LOG="${WORK}/remote-calls.log" PATH="${WORK}/bin:${PATH}" bash -euo pipefail "${WORK}/remote.sh") > "${WORK}/remote.out" 2>&1; then
    got=$(grep '^og ' "${WORK}/remote-calls.log" | paste -sd'|' - || true)
    want='og cache verify ID_REF ref.fa ID_FAI ref.fa.fai|og cache verify --unchanged'
    [ "$r" != remote ] || want=''
    if [ "$got" = "$want" ]; then
      pass "with the ids ${ids}, CLINVAR_NORM checks the local files only"
    else
      fail "with the ids ${ids}, CLINVAR_NORM called: ${got}"
    fi
  else
    fail "CLINVAR_NORM with a remote file did not run: $(tr '\n' '|' < "${WORK}/remote.out" 2>/dev/null)"
  fi
done

# --- 2. CLINVAR_SCREEN's step 1 beside an older release's newer copy --------------
# The ClinVar link points into a folder that also holds the previous release's
# normalised copy, written after this release's file (its time is newer).
ST="${WORK}/screen-task"
mkdir -p "$ST"
printf '##normalised\n##release=OLD\nchr1\t200\tC\tT\n' > "${WORK}/release/clinvar.norm.vcf.gz"
: > "${WORK}/release/clinvar.norm.vcf.gz.tbi"
touch -t 202001010000 "${WORK}/release/clinvar.vcf.gz"
ln -s "${WORK}/release/clinvar.vcf.gz" "${ST}/clinvar.vcf.gz"
ln -s "${WORK}/release/clinvar.vcf.gz.tbi" "${ST}/clinvar.vcf.gz.tbi"
cp "${NT}/clinvar_norm.vcf.gz" "${ST}/clinvar_norm.vcf.gz" 2>/dev/null || : > "${ST}/clinvar_norm.vcf.gz"
: > "${ST}/clinvar_norm.vcf.gz.tbi"
: > "${ST}/ref.fa"
if render "$SCREEN_NF" CLINVAR_SCREEN '# Step 1' '# Step 1b' clinvar=clinvar.vcf.gz reference=ref.fa \
     clinvar_norm=clinvar_norm.vcf.gz > "${WORK}/step1.sh"; then
  used=$(cd "$ST" && PATH="${WORK}/bin:${PATH}" bash -euo pipefail -c 'source "$1"; cat "$CLINVAR_NORM"' _ "${WORK}/step1.sh" 2>&1) || true
  if grep -q 'release=NEW' <<<"$used" && ! grep -q 'release=OLD' <<<"$used"; then
    pass "case 2: the screen uses this run's normalised ClinVar, not an older release's copy with a newer time"
  else
    fail "case 2: the screen used: $(tr '\n' '|' <<<"$used")"
  fi
else
  fail "could not render CLINVAR_SCREEN's step 1"
fi

# --- 3. what Nextflow keys the copy on, and the wiring ------------------------------
inputs=$(awk '/^process CLINVAR_NORM/ { p = 1 } p && /^    input:/ { i = 1; next } p && i && /^    output:/ { exit } p && i' "$NORM_NF")
if grep -q 'path(clinvar)' <<<"$inputs" && grep -q 'path(reference)' <<<"$inputs"; then
  pass "ClinVar and the reference are CLINVAR_NORM's inputs, so a resumed run with another release normalises again"
else
  fail "CLINVAR_NORM does not take ClinVar and the reference as inputs: ${inputs}"
fi
# Each input with its digest, and workflows/pgx.nf gives each one from
# content_id: a file replaced at the same path, size and time is a new task
# (tests/test_nf_clinvar_norm_resume.sh runs it under -resume).
for f in clinvar clinvar_index reference reference_fai; do
  grep -q "tuple val(${f}_id), path(${f})" <<<"$inputs" || fail "CLINVAR_NORM takes ${f} without its digest: ${inputs}"
done
call=$(awk '/CLINVAR_NORM\(/ { c = 1 } c { print } c && /^        \)/ { exit }' "${REPO}/workflows/pgx.nf")
for ch in ch_clinvar ch_clinvar_index ch_reference ch_reference_fai; do
  grep -q "^ *${ch}\.map { f -> content_id(f) }" <<<"$call" || fail "workflows/pgx.nf gives CLINVAR_NORM ${ch} without content_id: ${call}"
done
# shellcheck disable=SC2016  # Groovy text
grep -qF 'ch_clinvar_conflicting.map { f, i -> f ? [content_id(f)[0], f, content_id(i)[0], i]' <<<"$call" ||
  fail "workflows/pgx.nf gives CLINVAR_NORM the conflicting subset without content_id: ${call}"
[ "$FAILS" -gt 0 ] || pass "every input of CLINVAR_NORM carries its digest, from content_id"
if awk '/CLINVAR_SCREEN\(/ { s = 1 } s && /CLINVAR_NORM\.out\.norm/ { ok = 1 } s && /^        \)/ { s = 0 } END { exit !ok }' "${REPO}/workflows/pgx.nf"; then
  pass "workflows/pgx.nf hands CLINVAR_NORM's output to CLINVAR_SCREEN"
else
  fail "workflows/pgx.nf does not hand CLINVAR_NORM.out.norm to CLINVAR_SCREEN"
fi

echo ""
if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
