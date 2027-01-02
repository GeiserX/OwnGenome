#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# The index og identity hashes is the index the pinned somalier opens.
#
# og identity's evidence fingerprint covers the index `somalier extract`
# loads. og does not link htslib, so evidence::index_of repeats htslib's
# lookup. rust/crates/og-identity/tests/htslib_index.rs holds it to og's own
# htslib (1.19); somalier 0.3.7 from Bioconda loads its own (1.25). This
# test runs that somalier on the made-up files of
# tests/fixtures/identity-index (tests/fixtures/identity-index/make.sh):
# a VCF with a TBI and with a CSI, a VCF with no extension in a folder that
# has one (htslib's bare stem), a BAM with a BAI and a CSI, a CRAM with a
# CRAI, and a CRAM named .bam. For each it puts a valid index at one name
# and an empty file, which htslib cannot load, at others, then asks
# `og identity evidence` which index it hashed. somalier succeeds exactly
# when the file it opened is the valid one, so:
#
#   1. somalier succeeds exactly when og names the valid index;
#   2. with no index at a name htslib tries, og names none (never a made-up
#      path) and somalier fails;
#   3. with a name htslib tries present, og names exactly the first one in
#      htslib's order, loadable or not: a corrupt first name is the index
#      somalier fails on, never "no index";
#   4. every kind and every case ran (a kind dropped from the list fails);
#   5. red controls: had og named another index than the one somalier took,
#      check 1 fails; had og named none while a tried name is present,
#      check 3 fails.
#
# CRAM cases give somalier the reference and its .fai (`--fasta`), as
# extraction does. somalier comes from $SOMALIER, else `somalier` on PATH,
# else SOMALIER_IMAGE through docker. og comes from $OG, else bin/og.
# Without og, or without somalier and docker, the test is skipped with a
# note; with OG_REQUIRED set (the og-musl job of guard.yml), a skip is a
# failure.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=../versions.env
. "${REPO}/versions.env"
FX="${REPO}/tests/fixtures/identity-index"
OG=${OG:-${REPO}/bin/og}
# Each case runs in its own folder, so a relative path is made absolute.
case "$OG" in /*) ;; */*) OG="${PWD}/${OG}" ;; esac
case "${SOMALIER:-}" in
  "" | /*) ;;
  */*) SOMALIER="${PWD}/${SOMALIER}" ;;
  *) SOMALIER=$(command -v "$SOMALIER" || echo "$SOMALIER") ;; # a name on PATH
esac
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }
skip() {
  if [ -n "${OG_REQUIRED:-}" ]; then echo "FAIL: $*"; exit 1; fi
  echo "skip: $*"
  exit 0
}

"$OG" version > /dev/null 2>&1 || skip "og is not built for this machine (scripts/setup.sh --og)"
if [ -n "${SOMALIER:-}" ]; then
  somalier() { "$SOMALIER" "$@"; }
elif command -v somalier > /dev/null 2>&1; then
  somalier() { command somalier "$@"; }
elif command -v docker > /dev/null 2>&1; then
  somalier() {
    docker run --rm --user "$(id -u):$(id -g)" -v "${WORK}:${WORK}" -w "$PWD" \
      "$SOMALIER_IMAGE" somalier "$@"
  }
else
  skip "somalier is not installed and docker is missing; set SOMALIER to the somalier 0.3.7 binary"
fi
version=$(somalier --version 2>&1 || true)
case "$version" in
  *"version: 0.3.7"*) pass "somalier 0.3.7" ;;
  *) fail "somalier is not 0.3.7: $(head -1 <<< "$version")" ;;
esac

# The kinds: tag, input fixture, the input's name in its case folder, the
# names htslib tries for its index in htslib's order, a name it never tries.
KINDS=(
  "vcf|s.vcf.gz|s.vcf.gz|s.vcf.gz.csi s.vcf.csi s.vcf.gz.tbi s.vcf.tbi|s.vcf.gz.bai"
  "bare|s.vcf.gz|d.v2/s|d.v2/s.csi d.csi d.v2/s.tbi d.tbi|d.v2/s.bai"
  "bam|s.bam|s.bam|s.bam.csi s.csi s.bam.bai s.bai|s.bam.tbi"
  "cram|s.cram|s.cram|s.cram.csi s.csi s.cram.crai s.crai|s.cram.bai"
  "cram-named-bam|s.cram|s.bam|s.bam.csi s.csi s.bam.crai s.crai|s.bam.bai"
)

# valid_bytes FIXTURE NAME: the fixture index of the type NAME says. htslib
# writes no CSI for a CRAM, so a CRAM's .csi names get its CRAI.
valid_bytes() {
  case "$1:$2" in
    s.cram:*) echo "${FX}/s.cram.crai" ;;
    s.vcf.gz:*.csi) echo "${FX}/s.vcf.gz.csi" ;;
    s.vcf.gz:*) echo "${FX}/s.vcf.gz.tbi" ;;
    s.bam:*.csi) echo "${FX}/s.bam.csi" ;;
    *) echo "${FX}/s.bam.bai" ;;
  esac
}

# agree OG_INDEX VALID SOMALIER_OK: check 1 and 2 for one case; prints why not.
agree() {
  local ours=$1 valid=$2 ok=$3
  if [ "$ours" = "-" ] && [ "$ok" = yes ]; then
    echo "somalier opened an index og does not name"
  elif [ "$ok" = yes ] && [ "$ours" != "$valid" ]; then
    echo "somalier opened ${valid}, og names ${ours}"
  elif [ "$ok" = no ] && [ "$valid" != "-" ] && [ "$ours" = "$valid" ]; then
    echo "og names the valid ${valid}, somalier did not open it"
  elif [ "$ours" != "-" ] && [ ! -e "$ours" ]; then
    echo "og names ${ours}, which does not exist"
  fi
}

# exact OG_INDEX TRIES PRESENT...: check 3 for one case; prints why not.
exact() {
  local ours=$1 tries=$2 want=- n p
  shift 2
  for n in $tries; do
    for p in "$@"; do
      if [ "$p" = "$n" ]; then want=$n; break 2; fi
    done
  done
  [ "$ours" = "$want" ] || echo "htslib opens ${want} first, og names ${ours}"
}

CASES=0
RAN=()
# one TAG FIXTURE NAME TRIES VALID PRESENT...: a case folder with the input,
# the reference, the sites, the valid index at VALID (or none: "-") and an
# empty file at each other PRESENT name; checks og against somalier.
one() {
  local tag=$1 fixture=$2 name=$3 tries=$4 valid=$5
  shift 5
  CASES=$((CASES + 1))
  local at="${WORK}/${tag}-${CASES}" n
  mkdir -p "$(dirname "${at}/${name}")"
  cp "${FX}/${fixture}" "${at}/${name}"
  cp "${FX}/ref.fa" "${FX}/ref.fa.fai" "${FX}/sites.vcf" "$at/"
  for n in "$@"; do
    if [ "$n" = "$valid" ]; then cp "$(valid_bytes "$fixture" "$n")" "${at}/${n}"; else : > "${at}/${n}"; fi
  done
  local ours ok=no why
  if ! ours=$(cd "$at" && "$OG" identity evidence --input "$name" --reference ref.fa --sites sites.vcf |
    awk -F'\t' '$1 == "index" { print $3 }'); then
    fail "${tag} [$*]: og identity evidence failed"
    return
  fi
  [ -n "$ours" ] || { fail "${tag} [$*]: og printed no index line"; return; }
  [ "$ours" = "-" ] || ours=${ours#"${at}/"}
  if (cd "$at" && somalier extract -d out -s sites.vcf -f ref.fa "$name" > log 2>&1) &&
    [ -s "${at}/out/S.somalier" ]; then
    ok=yes
  fi
  why=$(cd "$at" && agree "$ours" "$valid" "$ok")
  # Check 2: no name htslib tries is present, so there is no index.
  local tried=no
  for n in "$@"; do case " ${tries} " in *" ${n} "*) tried=yes ;; esac; done
  if [ "$tried" = no ] && { [ "$ours" != "-" ] || [ "$ok" = yes ]; }; then
    why="${why:+${why}; }no index is present, yet og names ${ours} and somalier opened one: ${ok}"
  fi
  local off
  off=$(exact "$ours" "$tries" "$@")
  [ -z "$off" ] || why="${why:+${why}; }${off}"
  if [ -n "$why" ]; then
    fail "${tag} [$*] valid ${valid}: ${why}"
  else
    pass "${tag} [$*] valid ${valid}: og ${ours}, somalier opened it: ${ok}"
  fi
  rm -rf "$at"
}

for k in "${KINDS[@]}"; do
  IFS='|' read -r tag fixture name tries foreign <<< "$k"
  read -r -a t <<< "$tries"
  RAN+=("$tag")
  one "$tag" "$fixture" "$name" "$tries" -
  one "$tag" "$fixture" "$name" "$tries" "$foreign" "$foreign"
  for n in "${t[@]}"; do one "$tag" "$fixture" "$name" "$tries" "$n" "$n"; done
  # Each pair in htslib's order: the earlier name wins, loadable or not.
  for i in 0 1 2 3; do
    for j in 0 1 2 3; do
      [ "$i" -lt "$j" ] || continue
      one "$tag" "$fixture" "$name" "$tries" "${t[$j]}" "${t[$i]}" "${t[$j]}"
      one "$tag" "$fixture" "$name" "$tries" "${t[$i]}" "${t[$i]}" "${t[$j]}"
    done
  done
done

# --- 4. every kind and every case ran -------------------------------------------
want_kinds="vcf bare bam cram cram-named-bam"
if [ "${RAN[*]}" = "$want_kinds" ]; then pass "every kind ran (${want_kinds})"; else fail "kinds ran: ${RAN[*]}, want ${want_kinds}"; fi
# Per kind: no index, a foreign name, each name alone (4), each pair both ways (12).
if [ "$CASES" -eq $((5 * 18)) ]; then pass "${CASES} cases ran"; else fail "${CASES} cases ran, want $((5 * 18))"; fi

# --- 5. red controls --------------------------------------------------------------
if [ -n "$(agree s.vcf.gz.tbi s.vcf.gz.csi yes)" ] && [ -n "$(agree - s.vcf.gz.csi yes)" ] &&
  [ -n "$(agree s.vcf.gz.csi s.vcf.gz.csi no)" ]; then
  pass "red control: another index than somalier's fails check 1"
else
  fail "red control: check 1 passed an index somalier did not take"
fi
vtries="s.vcf.gz.csi s.vcf.csi s.vcf.gz.tbi s.vcf.tbi"
if [ -n "$(exact - "$vtries" s.vcf.gz.csi s.vcf.gz.tbi)" ] &&
  [ -n "$(exact s.vcf.gz.tbi "$vtries" s.vcf.gz.csi s.vcf.gz.tbi)" ] &&
  [ -z "$(exact s.vcf.gz.csi "$vtries" s.vcf.gz.csi s.vcf.gz.tbi)" ] &&
  [ -z "$(exact - "$vtries" s.vcf.gz.bai)" ]; then
  pass "red control: no index, or a later one, while a tried name is present fails check 3"
else
  fail "red control: check 3 passed og naming no index, or a later one, while a tried name is present"
fi

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
