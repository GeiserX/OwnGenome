#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# Step 41 reads blood-group genotypes from the companion gVCF when the primary
# VCF has one. One phased heterozygous call in the primary VCF, anywhere within
# 100 bp of a marker, used to switch the step to the primary VCF alone. A
# variant-only VCF has no reference blocks, so every homozygous-reference
# marker then read "not determined". Now the companion stays the evidence, and
# the primary's phased GT and PS are laid over a companion record only where
# CHROM, POS, REF and ALT are the same and the two genotypes hold the same
# alleles. Checked here:
#   - the overlay awk program (PHASE_AWK in scripts/41-bloodtype.sh, PHASE in
#     modules/local/bloodtype/main.nf) is the same program in both launchers,
#     and on a text VCF it phases only a record that matches in position,
#     alleles and genotype;
#   - with bcftools on PATH (else that part is skipped; the og-musl job of
#     guard.yml runs it with the pinned bcftools): the step's bcftools
#     commands from both launchers, on a phased variant-only VCF and a gVCF
#     with reference blocks at two markers, keep the reference blocks and
#     write the phased call with its PS; a primary '|' call without PS is not
#     read-backed phase, so the companion's unphased call stays;
#   - a bt_phased.tsv that an earlier run left in the step's folder is not
#     laid over the VCF of a run without a companion.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
SH="${REPO}/scripts/41-bloodtype.sh"
MOD="${REPO}/modules/local/bloodtype/main.nf"

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# render: the BLOODTYPE process's script block as Nextflow would run it for
# sample S, the companion at companion/c.g.vcf.gz. Groovy's \x becomes x and
# each ${...} its value.
render() {
  awk '
    function die(m) { print m > "/dev/stderr"; bad = 1; exit 1 }
    /^process BLOODTYPE [{]/ { inproc = 1; next }
    inproc && state == 0 && /^[ \t]*script:[ \t]*$/ { state = 1; next }
    state == 1 && /^[ \t]*"""[ \t]*$/ { state = 2; next }
    state == 1 { next }
    state == 2 && /^[ \t]*"""[ \t]*$/ { state = 3; exit }
    state == 2 { s = s (n++ ? "\n" : "") $0 }
    END {
      if (bad) exit 1
      if (state != 3) die("no script: block in process BLOODTYPE of " FILENAME)
      v["meta.id"] = "S"; v["vcf"] = "p.vcf.gz"; v["companion"] = "companion/c.g.vcf.gz"
      v["markers"] = "markers.tsv"; v["reference"] = "ref.fa"; v["reference_fai"] = "ref.fa.fai"
      v["depth_arg"] = ""; v["task.process"] = "BLOODTYPE"
      v["task.container.replaceFirst(/^[^:@]+[:@]/, '\'''\'')"] = "1.0"
      out = ""
      for (i = 1; i <= length(s); i++) {
        c = substr(s, i, 1)
        if (c == "\\" && i < length(s)) { out = out substr(s, i + 1, 1); i++ }
        else if (substr(s, i, 2) == "${") {
          j = index(substr(s, i), "}")
          if (!j) die("unclosed ${ in the script block")
          e = substr(s, i + 2, j - 3)
          if (!(e in v)) die("unknown Groovy expression ${" e "}")
          out = out v[e]; i += j - 1
        } else out = out c
      }
      print out
    }' "$MOD"
}

# --- the overlay program, from both launchers ----------------------------------------
# shellcheck disable=SC2016  # the sed scripts
SH_PHASE=$(sed -n '/^PHASE_AWK=/,/if (bad) print/p' "$SH" | sed '1s/^PHASE_AWK=.//')
if ! render > "${WORK}/nf.sh" 2> "${WORK}/render.err"; then
  fail "BLOODTYPE script block: $(cat "${WORK}/render.err")"
fi
# shellcheck disable=SC2016
NF_PHASE=$(sed -n "/^ *PHASE='/,/if (bad) print/p" "${WORK}/nf.sh" | sed "1s/^ *PHASE='//")
SH_PHASE=$(awk '{sub(/^ +/, "")} 1' <<<"$SH_PHASE")
NF_PHASE=$(awk '{sub(/^ +/, "")} 1' <<<"$NF_PHASE")
if [ -z "$SH_PHASE" ]; then fail "scripts/41-bloodtype.sh has no PHASE_AWK overlay program"
elif [ -z "$NF_PHASE" ]; then fail "modules/local/bloodtype/main.nf has no PHASE overlay program"
elif [ "$SH_PHASE" != "$NF_PHASE" ]; then fail "the two launchers carry different overlay programs"
else pass "both launchers carry the same overlay program"; fi
PROG=$(sed "\$s/'\$//" <<<"$SH_PHASE")

T=$'\t'
# The primary's phased heterozygous calls: CHROM POS REF ALT GT PS
printf '%s\n' "chrT${T}520${T}A${T}G${T}0|1${T}520" "chrT${T}530${T}C${T}T${T}1|0${T}." \
  "chrT${T}540${T}G${T}A${T}0|1${T}520" "chrT${T}550${T}T${T}C${T}1|0${T}520" > "${WORK}/phased.tsv"
H="#CHROM${T}POS${T}ID${T}REF${T}ALT${T}QUAL${T}FILTER${T}INFO${T}FORMAT${T}S"
printf '%s\n' "##fileformat=VCFv4.2" "$H" \
  "chrT${T}401${T}.${T}A${T}<NON_REF>${T}.${T}.${T}END=519${T}GT:DP${T}0/0:30" \
  "chrT${T}520${T}.${T}A${T}G,<NON_REF>${T}50${T}.${T}.${T}GT:DP${T}0/1:30" \
  "chrT${T}530${T}.${T}C${T}T,<NON_REF>${T}50${T}.${T}.${T}GT:PS:DP${T}0/1:9:30" \
  "chrT${T}540${T}.${T}G${T}A,<NON_REF>${T}50${T}.${T}.${T}GT:DP${T}1/1:30" \
  "chrT${T}550${T}.${T}T${T}G,<NON_REF>${T}50${T}.${T}.${T}GT:DP${T}0/1:30" > "${WORK}/c.vcf"
if [ -n "$PROG" ] && awk -F '\t' -v OFS='\t' "$PROG" "${WORK}/phased.tsv" - < "${WORK}/c.vcf" > "${WORK}/o.vcf" 2> "${WORK}/o.err"; then
  rec() { awk -F '\t' -v p="$1" '$2 == p {print $9 " " $10}' "${WORK}/o.vcf"; }
  # expect LABEL GOT WANT
  expect() { if [ "$2" = "$3" ]; then pass "$1"; else fail "$1: got '$2', want '$3'"; fi; }
  expect "a reference block passes unchanged" "$(rec 401)" "GT:DP 0/0:30"
  expect "a matching het takes the primary's phase and PS" "$(rec 520)" "GT:DP:PS 0|1:30:520"
  expect "a phased call without PS gets PS ." "$(rec 530)" "GT:PS:DP 1|0:.:30"
  expect "a record whose genotype disagrees stays unphased" "$(rec 540)" "GT:DP 1/1:30"
  expect "a record with another ALT stays unphased" "$(rec 550)" "GT:DP 0/1:30"
  expect "the disagreement is reported" "$(grep -c 'NOTICE: 1 phased record' "${WORK}/o.err")" 1
else
  fail "the overlay program did not run: $(cat "${WORK}/o.err" 2>/dev/null)"
fi

# --- the step's bcftools commands, from both launchers ----------------------------------
# shellcheck source=pinned-bcftools.sh
. "${REPO}/tests/pinned-bcftools.sh"
pinned_bcftools "$WORK"
if ! command -v bcftools > /dev/null 2>&1; then
  echo "SKIP: bcftools is not on PATH, so the launchers' commands are not run here (the og-musl job of guard.yml runs them)"
else
  D="${WORK}/data"
  mkdir -p "${D}/companion"
  # chrT, 2000 bases; markers at 501 and 1501
  awk 'BEGIN {b = "ACGT"; print ">chrT"; for (l = 0; l < 25; l++) {s = ""; for (i = 1; i <= 80; i++) s = s substr(b, (l * 80 + i) % 4 + 1, 1); print s}}' > "${D}/ref.fa"
  printf 'chrT\t2000\t6\t80\t81\n' > "${D}/ref.fa.fai"
  base() { awk -v p="$1" 'NR > 1 {s = s $0} END {print substr(s, p, 1)}' "${D}/ref.fa"; }
  printf '# test markers\nchrom\tstart\tend\nchrT\t500\t501\nchrT\t1500\t1501\n' > "${D}/markers.tsv"
  R520=$(base 520)
  A520=$([ "$R520" = G ] && echo A || echo G)
  R1501=$(base 1501)
  A1501=$([ "$R1501" = G ] && echo A || echo G)
  {
    printf '##fileformat=VCFv4.2\n##contig=<ID=chrT,length=2000>\n'
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n##FORMAT=<ID=PS,Number=1,Type=Integer,Description="p">\n'
    printf '%s\n' "$H"
    printf 'chrT\t520\t.\t%s\t%s\t50\tPASS\t.\tGT:PS\t0|1:520\n' "$R520" "$A520"
    printf 'chrT\t1501\t.\t%s\t%s\t50\tPASS\t.\tGT\t1|0\n' "$R1501" "$A1501"
  } | bcftools view -Oz -o "${D}/p.vcf.gz" - && bcftools index -t "${D}/p.vcf.gz"
  {
    printf '##fileformat=VCFv4.2\n##contig=<ID=chrT,length=2000>\n##ALT=<ID=NON_REF,Description="n">\n'
    printf '##INFO=<ID=END,Number=1,Type=Integer,Description="e">\n'
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n'
    printf '%s\n' "$H"
    printf 'chrT\t401\t.\t%s\t<NON_REF>\t.\t.\tEND=519\tGT:DP\t0/0:30\n' "$(base 401)"
    printf 'chrT\t520\t.\t%s\t%s,<NON_REF>\t50\t.\t.\tGT:DP\t0/1:30\n' "$R520" "$A520"
    printf 'chrT\t521\t.\t%s\t<NON_REF>\t.\t.\tEND=1500\tGT:DP\t0/0:30\n' "$(base 521)"
    printf 'chrT\t1501\t.\t%s\t%s,<NON_REF>\t50\t.\t.\tGT:DP\t0/1:30\n' "$R1501" "$A1501"
    printf 'chrT\t1502\t.\t%s\t<NON_REF>\t.\t.\tEND=1700\tGT:DP\t0/0:30\n' "$(base 1502)"
  } | bcftools view -Oz -o "${D}/companion/c.g.vcf.gz" - && bcftools index -t "${D}/companion/c.g.vcf.gz"

  # check LABEL NORM_VCF: the blocks at both markers, the phased call, and the
  # call at 1501 left unphased (its primary '|' has no PS)
  check() {
    local label=$1 out
    out=$(bcftools query -f '%POS\t[%GT]\t[%PS]\n' "$2" 2>&1 | tr '\t\n' ' ;')
    case "$out" in
      "401 0/0 .;520 0|1 520;521 0/0 .;1501 0/1 .;1502 0/0 .;") pass "${label}: the companion's reference blocks stay, the call at 520 is 0|1 with PS 520, the call at 1501 stays 0/1" ;;
      *) fail "${label}: want the blocks at 401, 521 and 1502, 0|1 PS 520 at 520 and 0/1 at 1501, got: ${out}" ;;
    esac
  }

  # scripts/41-bloodtype.sh: its programs, as the step passes them to bash in the image
  # shellcheck disable=SC2034  # set by the eval
  PHASE_AWK=
  eval "$(sed -n '/^NORM_PROG=/,/^run_in /p' "$SH" | sed '$d')"
  mkdir -p "${D}/w"
  # shellcheck disable=SC2154  # set by the eval
  if bash -euo pipefail -c "$NORM_PROG" _ "${D}/markers.tsv" "${D}/p.vcf.gz" "${D}/ref.fa" "${D}/w" "${D}/sh_norm.vcf.gz" \
       "$WINDOWS_AWK" "$MERGE_AWK" "$CONTIG_AWK" "$DECLARE_AWK" "${D}/companion/c.g.vcf.gz" no "$PHASE_AWK" > "${D}/sh.log" 2>&1; then
    check "scripts/41-bloodtype.sh" "${D}/sh_norm.vcf.gz"
  else
    fail "scripts/41-bloodtype.sh: its bcftools commands failed: $(tail -3 "${D}/sh.log")"
  fi

  # A run without a companion, in a folder where an earlier run left
  # bt_phased.tsv (its normalization failed before the cleanup): the stale
  # phase must not reach this run's VCF, which is read as written.
  mkdir -p "${D}/w2"
  printf 'chrT\t520\t%s\t%s\t0|1\t520\n' "$R520" "$A520" > "${D}/w2/bt_phased.tsv"
  if bash -euo pipefail -c "$NORM_PROG" _ "${D}/markers.tsv" "${D}/companion/c.g.vcf.gz" "${D}/ref.fa" "${D}/w2" "${D}/sh_stale.vcf.gz" \
       "$WINDOWS_AWK" "$MERGE_AWK" "$CONTIG_AWK" "$DECLARE_AWK" "" no "$PHASE_AWK" > "${D}/stale.log" 2>&1; then
    out=$(bcftools view -H -i 'POS == 520' "${D}/sh_stale.vcf.gz" 2>&1 | cut -f9,10 | tr '\t' ' ' || true)
    if [ "$out" = "GT:DP 0/1:30" ]; then pass "scripts/41-bloodtype.sh: a stale bt_phased.tsv is not laid over a run without a companion"
    else fail "scripts/41-bloodtype.sh: a stale bt_phased.tsv phased the call at 520 of a run without a companion: got '${out}', want 'GT:DP 0/1:30'"; fi
  else
    fail "scripts/41-bloodtype.sh: a run without a companion failed: $(tail -3 "${D}/stale.log")"
  fi

  # the BLOODTYPE process: its script block in a task folder, a fake og
  mkdir -p "${D}/task/companion" "${D}/bin"
  printf '#!/bin/sh\nexit 0\n' > "${D}/bin/og"
  chmod +x "${D}/bin/og"
  for f in p.vcf.gz p.vcf.gz.tbi markers.tsv ref.fa ref.fa.fai companion/c.g.vcf.gz companion/c.g.vcf.gz.tbi; do
    cp "${D}/${f}" "${D}/task/${f}"
  done
  cp "${WORK}/nf.sh" "${D}/task/.command.sh"
  if (cd "${D}/task" && PATH="${D}/bin:${PATH}" bash -euo pipefail .command.sh > run.log 2>&1); then
    check "the BLOODTYPE process" "${D}/task/bt_norm.vcf.gz"
  else
    fail "the BLOODTYPE process failed: $(tail -3 "${D}/task/run.log")"
  fi
fi

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed."
