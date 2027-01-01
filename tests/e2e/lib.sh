# shellcheck shell=bash
# lib.sh — helpers shared by the e2e cases in tests/e2e/. Every case starts with
#   . "$(dirname "$0")/lib.sh"
# and ends with `finish`. scripts/ci/e2e-run.sh sets REPO, GENOME_DIR, SAMPLE,
# FIXTURE_DIR, E2E_WORK and E2E_NOTES before it runs a case.
#
# A case never stops at the first failed check: it runs them all, prints one
# [PASS] or [FAIL] line each, and `finish` exits 1 if any failed. Every check is
# a count, a column or a content match; an exit code alone is never enough.
# A case that ran no check at all fails too, unless it set NO_CHECKS_REASON
# before `finish` (a case that has nothing to do on this run says why).

set -uo pipefail
: "${REPO:?run the cases through scripts/ci/e2e-run.sh}"
: "${GENOME_DIR:?}" "${SAMPLE:?}" "${FIXTURE_DIR:?}" "${E2E_WORK:?}" "${E2E_NOTES:?}"
# shellcheck source=../../versions.env
. "${REPO}/versions.env"

CASE_NAME="$(basename "$0" .sh)"
CASE_TMP="${E2E_WORK}/tmp/${CASE_NAME}"
mkdir -p "$CASE_TMP"
FAILS=0
CHECKS=0
NO_CHECKS_REASON=""
EXTERNAL_SLOW_REASON=""
STEP_RC=""
STEP_LOG="${CASE_TMP}/step.log"

# panel_measure_on: case prs-3 measures the 1000 Genomes panel (and case
# prs-1 starts its download) only on a run dispatched on a branch: not on
# main, not on a release tag, not traced; or when PGSC_MEASURE=1. It must
# agree with E2E_SECONDS in .github/workflows/e2e.yml, which weights the case
# by the same rule (tests/test_release.sh checks both).
panel_measure_on() { [ "${PGSC_MEASURE:-}" = 1 ] || { [ "${GITHUB_EVENT_NAME:-}" = workflow_dispatch ] && [ "${GITHUB_REF:-}" != refs/heads/main ] && [[ "${GITHUB_REF:-}" != refs/tags/* ]] && [ "${E2E_TRACE:-false}" != true ]; }; }

pass() { echo "[PASS] $*"; CHECKS=$((CHECKS + 1)); }
fail() { echo "[FAIL] $*"; CHECKS=$((CHECKS + 1)); FAILS=$((FAILS + 1)); }

# check <description> <command...>: passes when the command succeeds.
check() {
  local desc=$1; shift
  if "$@"; then pass "$desc"; else fail "$desc"; fi
}
check_eq() {
  if [ "$2" = "$3" ]; then pass "$1 (${2})"; else fail "$1 (got '${2}', want '${3}')"; fi
}
check_ge() {
  if [[ "$2" =~ ^[0-9]+$ ]] && [ "$2" -ge "$3" ]; then pass "$1 (${2} >= ${3})"
  else fail "$1 (got '${2}', want >= ${3})"; fi
}
has()   { grep -Eq -- "$1" <<< "$2"; }
lacks() { ! grep -Eq -- "$1" <<< "$2"; }

# pinned_get URL SHA256 OUT: OUT is the file at URL, held to SHA256. On the
# e2e runner the copy in the mirror folder comes first (a fetch/sha256-SHA256
# row of tests/fixtures/mirrors.tsv, which scripts/ci/mirror.sh checked and put
# there for this case), so an outage at URL cannot fail the case; with no
# copy there URL is downloaded, with retries. Either way a file that does not
# match SHA256 is removed and the call fails.
pinned_get() {
  local url=$1 sha=$2 out=$3 m="${E2E_MIRROR_CACHE:-}/fetch/sha256-${2}" got
  rm -f "$out"
  if [ -n "${E2E_MIRROR_CACHE:-}" ] && [ -s "$m" ]; then
    cp "$m" "$out" && echo "  ${url##*/}: from the mirror folder (sha256 ${sha:0:12})" >&2
  else
    curl -fsSL --retry 5 --retry-all-errors --retry-delay 10 --connect-timeout 30 -o "$out" "$url"
  fi
  got=$( (sha256sum "$out" 2> /dev/null || shasum -a 256 "$out" 2> /dev/null) | cut -d' ' -f1)
  [ "$got" = "$sha" ] && return 0
  echo "  ${url}: sha256 ${got:-none}, pinned ${sha}" >&2
  rm -f "$out"
  return 1
}

# pypgx_bundle VERSION DEST: PyPGx's resource bundle at tag VERSION, unpacked
# in DEST: GitHub's archive of the tag, held to its sha256 (pinned_get: the
# runner's mirror folder first, tests/fixtures/mirrors.tsv). VERSION must be
# PYPGX_BUNDLE_VERSION: a new one needs its archive's sha256 here and a
# mirror row. The archive has no .git, and step 32 accepts only a bundle whose
# `git describe --tags` is PYPGX_BUNDLE_VERSION, so the checked files are
# committed into a fresh repository tagged VERSION: the tag stands for the
# sha256 just checked.
PYPGX_BUNDLE_SHA256=77de07c3da491fe1606491bc1b649201ace3b299c864df5df67c087c1aeb36b4
pypgx_bundle() {
  local v=$1 dest=$2 tgz
  [ "$v" = "$PYPGX_BUNDLE_VERSION" ] || { echo "  the pypgx image wants bundle ${v}, versions.env pins ${PYPGX_BUNDLE_VERSION}: move PYPGX_BUNDLE_VERSION and PYPGX_BUNDLE_SHA256 (tests/e2e/lib.sh)" >&2; return 1; }
  tgz="${dest}.tar.gz"
  mkdir -p "$(dirname "$dest")" && rm -rf "$dest" "${dest}.part" || return 1
  pinned_get "https://github.com/sbslee/pypgx-bundle/archive/refs/tags/${v}.tar.gz" "$PYPGX_BUNDLE_SHA256" "$tgz" || return 1
  mkdir -p "${dest}.part" && tar -xzf "$tgz" -C "${dest}.part" --strip-components 1 && rm -f "$tgz" || return 1
  git -C "${dest}.part" -c init.defaultBranch=main init -q \
    && git -C "${dest}.part" -c core.compression=1 add -A \
    && git -C "${dest}.part" -c user.name=og-e2e -c user.email=og-e2e@localhost -c commit.gpgsign=false \
      commit -q -m "pypgx-bundle ${v}, archive sha256 ${PYPGX_BUNDLE_SHA256}" \
    && git -C "${dest}.part" -c tag.gpgsign=false tag "$v" \
    && mv "${dest}.part" "$dest"
}

# run_step <script> [args...]: runs scripts/<script>, output to the case log and
# to STEP_LOG; the exit code lands in STEP_RC.
run_step() {
  echo "+ scripts/$*"
  "${REPO}/scripts/$1" "${@:2}" 2>&1 | tee "$STEP_LOG"
  STEP_RC=${PIPESTATUS[0]}
  echo "+ exit ${STEP_RC}"
}
run_setup_check() {
  echo "+ og setup check $*"
  "${REPO}/bin/og" setup check "$@" 2>&1 | tee "$STEP_LOG"
  STEP_RC=${PIPESTATUS[0]}
  echo "+ exit ${STEP_RC}"
}
check_step_exit() { check_eq "scripts/$1 exits 0" "$STEP_RC" 0; }

# manta_receipt SAMPLE: seal the calls a case planted as SAMPLE's diploidSV.raw.vcf.gz
# and .tbi, as step 04 does when Manta finished on SAMPLE's BAM, so that the step
# only converts them.
manta_receipt() {
  bash -euo pipefail -s "$REPO" "$1" <<'RECEIPT'
. "$1/scripts/lib/common.sh"
cache_at BAM "${GENOME_DIR}/$2/aligned/$2_sorted.bam"
cache_at REF "$REF_FASTA"
cache_at CALL_REGIONS ""
cache_at RAW "${GENOME_DIR}/$2/manta/results/variants/diploidSV.raw.vcf.gz"
CACHE_RECIPE=1
cache_step 04 call
cache_image "$MANTA_IMAGE"
cache_take RAW .tbi
cache_seal
RECEIPT
}

# Tools from the pinned images; paths are relative to GENOME_DIR.
in_genome() {
  local image=$1; shift
  docker run --rm -i -v "${GENOME_DIR}:/genome" -w /genome "$image" "$@"
}
bcf() { in_genome "$BCFTOOLS_IMAGE" bcftools "$@"; }

# A synthetic pipeline report from an unmarked VCF. Bind both files just
# as the PHARMCAT process does, so step 27 can verify the source comment.
pair_unmarked_pharmcat() {
  local prefix=${1%.json} ext
  printf '<html><body><!-- og-call-source: unmarked --></body></html>\n' > "${prefix}.html"
  {
    printf 'version\tpharmcat-pair-v1\n'
    for ext in json html; do
      printf '%s\t%s\t%s\n' "$ext" "$(wc -c < "${prefix}.${ext}" | tr -d ' ')" "$(_sha256 "${prefix}.${ext}")"
    done
  } > "${prefix}.pair.tsv"
}

# Paths, including the optional reference index, are relative to GENOME_DIR.
# PAIR_CALLER names the caller in the record (default synthetic).
bind_fixture_pair() {
  local sample=$1 evidence=$2 fai=${3:-reference/GRCh38_no_alt_analysis_set.fasta.fai}
  local vcf="${sample}/vcf/${sample}.vcf.gz" gvcf="${sample}/vcf/${sample}.g.vcf.gz"
  docker run --rm -v "${GENOME_DIR}:/genome:ro" -w /genome \
    -v "${REPO}/scripts/lib/input-validation.sh:/input-validation.sh:ro" \
    "$BCFTOOLS_IMAGE" bash /input-validation.sh bind-pair "$fai" "${PAIR_CALLER:-synthetic}" \
    "${CASE_NAME}/${sample}" "$evidence" "$vcf" "${vcf}.tbi" "$gvcf" "${gvcf}.tbi" \
    > "${GENOME_DIR}/${gvcf}.pair.tsv"
}

# Derive an indexed variants-only VCF from this case's synthetic gVCF.
fixture_variant_mate() {
  local sample=$1 vcf="$1/vcf/$1.vcf.gz" gvcf="$1/vcf/$1.g.vcf.gz"
  bcf view --trim-alt-alleles -i 'GT="alt"' -Oz -o "$vcf" --write-index=tbi "$gvcf" &&
    bind_fixture_pair "$sample" "$2" "${3:-reference/GRCh38_no_alt_analysis_set.fasta.fai}"
}
sam() { in_genome "$SAMTOOLS_IMAGE" samtools "$@"; }
vcf_ok()    { bcf view -h "$1" >/dev/null 2>&1; }
vcf_count() {
  local n rc=0
  n=$(bcf view -H "$@" 2>/dev/null | wc -l | tr -d ' '; exit "${PIPESTATUS[0]}") || rc=$?
  if [ "$rc" -ne 0 ]; then
    printf 'ERR\n'
    return "$rc"
  fi
  printf '%s\n' "$n"
}
# awk_count <file> <awk-args...>: count lines awk prints for <file>.
# Prints ERR and returns non-zero when <file> is missing/empty or awk fails,
# so check_eq ... "$(awk_count ...)" 0 cannot pass on a missing output.
awk_count() {
  local file=$1 n rc=0
  shift
  if [ ! -f "$file" ] || [ ! -s "$file" ]; then
    printf 'ERR\n'
    return 1
  fi
  n=$(awk "$@" "$file" 2>/dev/null | wc -l | tr -d ' '; exit "${PIPESTATUS[0]}") || rc=$?
  if [ "$rc" -ne 0 ]; then
    printf 'ERR\n'
    return "$rc"
  fi
  printf '%s\n' "$n"
}
nonempty()  { [ -s "${GENOME_DIR}/$1" ]; }

# planted <column>: a field of the planted ClinVar record (chrom pos ref alt gene clinvar_id).
planted() {
  awk -F'\t' -v k="$1" 'NR == 1 {for (i = 1; i <= NF; i++) col[$i] = i} NR == 2 {print $col[k]}' \
    "${FIXTURE_DIR}/planted.tsv"
}

# sample_side_hits <dir> <gene|"">: lines at the planted position in the files
# under <dir> that describe the sample, optionally only those naming <gene>.
# isec/0001.vcf and isec/0003.vcf are ClinVar's own records, and *_pass.vcf.gz
# is the sample's whole PASS call set, so none of them counts as a hit.
sample_side_hits() {
  local dir=$1 gene=$2
  [ -d "$dir" ] || { echo 0; return; }
  find "$dir" -type f \( -name '*.vcf' -o -name '*.vcf.gz' -o -name '*.tsv' -o -name '*.txt' \) \
      ! -path '*/isec/0001.vcf' ! -path '*/isec/0003.vcf' ! -name '*_pass.vcf.gz' -print0 \
    | xargs -0 -r -n1 gzip -cdf \
    | awk -F'\t' -v c="$(planted chrom)" -v p="$(planted pos)" '$1 == c && $2 == p' \
    | grep -c -- "$gene" || true
}

# pharmcat_called <report.json>: genes with a named diplotype (flat or nested
# `genes` map, sourceDiplotypes or recommendationDiplotypes), one per line.
pharmcat_called() {
  local genes rc=0
  genes=$("${OG:-${REPO}/bin/og}" dev pharmcat diplotypes "$1" --called-lines) || rc=$?
  if [ "$rc" -ne 0 ]; then
    echo "not assessed: PharmCAT report could not be read" >&2
    return "$rc"
  fi
  printf '%s\n' "$genes"
}

# An unreadable report is a failed assessment, even when a surrounding pipe
# would otherwise turn the missing output into a zero count.
check_pharmcat_called() {
  local genes rc=0
  genes=$(pharmcat_called "$2") || rc=$?
  if [ "$rc" -ne 0 ]; then fail "$1 (not assessed: unreadable PharmCAT report)"
  else check_ge "$1" "$(grep -c . <<< "$genes" || true)" 1; fi
}

# --- The ancestry panel, from the Actions cache or the mirror when it is there ---
# EBI's FTP server fails now and then (curl exit 7). The e2e workflow keeps the
# PGS Catalog's HAPNEST panel in the Actions cache (E2E_DATA_CACHE/hapnest,
# keyed on the pin below) for prs-2-ancestry and
# prs-scores-and-run-options-2-panel-chrx. The pin is the sha256 of the file
# EBI served on 2026-11-04 (281,185,251 bytes, md5
# 3630f2ec3343599f3c55827ddbe38f60 as EBI's md5s.txt lists it).
HAPNEST_SHA256=8ba05cffc4b816f8f8aafd78add52b90ab80315e930936277e09861c5d134aa3
# NET_BLOCKED: an env prefix that sends every HTTP(S) request to a closed port.
NET_BLOCKED=(env http_proxy=http://127.0.0.1:9 https_proxy=http://127.0.0.1:9 HTTP_PROXY=http://127.0.0.1:9
             HTTPS_PROXY=http://127.0.0.1:9 no_proxy= NO_PROXY= FETCH_TRIES=1 FETCH_WAIT=0)
_sha256() { sha256sum "$1" 2>/dev/null | cut -d' ' -f1; }
# setup_ancestry_panel NAME PANEL: setup.sh --ancestry-panel for panel NAME
# (installed at PANEL), its log in STEP_LOG, with checks. The HAPNEST panel
# comes from the Actions cache, an earlier install at PANEL, or else from
# E2E_DATA_MIRROR (the e2e-data-1 release, which holds a copy), each checked
# against HAPNEST_SHA256; then setup.sh runs with the network blocked. When
# none has it, setup.sh downloads it from EBI as a user's run does. With E2E_HAPNEST_KEEP=true a
# panel that matches the pin and did not come from the cache goes into it.
# With E2E_FETCH_ORDER=live-first (the scheduled runs) a panel not in the
# cache or installed comes from EBI first, as a user's does, and the mirror
# is tried only when that download fails, with a ::warning:: that says so.
# That download gets E2E_EBI_BUDGET seconds (default 1500): an EBI that
# trickles without stalling would else hold the case to its own timeout and
# leave the mirror no turn.
setup_ancestry_panel() {
  local name=$1 panel=$2 cached="${E2E_DATA_CACHE:-}/hapnest/${1}.tar.zst" from="" live=false rc
  if [ "$name" = GRCh38_HAPNEST_reference ] && [ -n "${E2E_DATA_CACHE:-}" ] && [ -s "$cached" ]; then
    if [ "$(_sha256 "$cached")" = "$HAPNEST_SHA256" ]; then
      mkdir -p "${panel%/*}"
      ln -f "$cached" "$panel" 2>/dev/null || cp -f "$cached" "$panel"
      from="the Actions cache"
    else
      echo "Data cache: ${cached} does not match its pin; trying the mirror, then setup.sh downloads it"
      rm -f "$cached"
    fi
  fi
  # A panel an earlier case installed, when it matches the pin, is used as it is.
  if [ -z "$from" ] && [ "$name" = GRCh38_HAPNEST_reference ] && [ -s "$panel" ] \
     && [ "$(_sha256 "$panel")" = "$HAPNEST_SHA256" ]; then
    from="an earlier install"
  fi
  if [ -z "$from" ] && [ "$name" = GRCh38_HAPNEST_reference ] && [ -n "${E2E_DATA_MIRROR:-}" ] \
     && [ "${E2E_FETCH_ORDER:-mirror-first}" = live-first ]; then
    echo "+ ANCESTRY_PANEL_NAME=${name} scripts/setup.sh --ancestry-panel (panel from: EBI first, the scheduled run's order)"
    ANCESTRY_PANEL_NAME="$name" timeout -k 30 "${E2E_EBI_BUDGET:-1500}" "${REPO}/bin/og" setup install --ancestry-panel "$GENOME_DIR" 2>&1 | tee "$STEP_LOG"
    rc=${PIPESTATUS[0]}
    if [ "$rc" -eq 0 ] && [ "$(_sha256 "$panel")" = "$HAPNEST_SHA256" ]; then
      live=true
      check_eq "setup.sh --ancestry-panel exits 0" "$rc" 0
      check_eq "the downloaded panel matches its pin" "$(_sha256 "$panel")" "$HAPNEST_SHA256"
    else
      if [ "$rc" -eq 124 ]; then
        echo "::warning::Ancestry panel: the download from EBI took more than E2E_EBI_BUDGET=${E2E_EBI_BUDGET:-1500} s; trying the mirror ${E2E_DATA_MIRROR}"
      else
        echo "::warning::Ancestry panel: the download from EBI failed (setup.sh exit ${rc}, or the panel does not match its pin); trying the mirror ${E2E_DATA_MIRROR}"
      fi
      # The sites list setup.sh derived from the rejected archive goes too:
      # with it left, the offline install below would keep it for the mirror's.
      rm -f "$panel" "${panel%/*}/${name}_GRCh38_sites.tsv"
    fi
  fi
  if ! $live && [ -z "$from" ] && [ "$name" = GRCh38_HAPNEST_reference ] && [ -n "${E2E_DATA_MIRROR:-}" ]; then
    mkdir -p "${panel%/*}"
    # Allow up to 15 minutes including retries, then fall back to EBI.
    if timeout 900 curl -fsSL --retry 5 --retry-delay 10 --retry-all-errors \
         --connect-timeout 30 --speed-limit 1024 --speed-time 120 \
         -o "${panel}.mirror" "${E2E_DATA_MIRROR%/}/${name}.tar.zst" \
       && [ "$(_sha256 "${panel}.mirror")" = "$HAPNEST_SHA256" ]; then
      mv -f "${panel}.mirror" "$panel"
      from="the mirror"
    else
      rm -f "${panel}.mirror"
      echo "Data cache: ${name} not on the mirror or not matching its pin; setup.sh downloads it from EBI"
    fi
  fi
  if $live; then
    from=EBI
  elif [ -n "$from" ]; then
    echo "+ ANCESTRY_PANEL_NAME=${name} scripts/setup.sh --ancestry-panel (panel from: ${from})"
    "${NET_BLOCKED[@]}" ANCESTRY_PANEL_NAME="$name" "${REPO}/bin/og" setup install --ancestry-panel "$GENOME_DIR" 2>&1 | tee "$STEP_LOG"
    check_eq "setup.sh --ancestry-panel exits 0 from the panel of ${from}, with EBI unreachable" "${PIPESTATUS[0]}" 0
    check "and downloads nothing" lacks 'Downloading' "$(cat "$STEP_LOG")"
  else
    echo "+ ANCESTRY_PANEL_NAME=${name} scripts/setup.sh --ancestry-panel (panel from: EBI, by setup.sh)"
    ANCESTRY_PANEL_NAME="$name" "${REPO}/bin/og" setup install --ancestry-panel "$GENOME_DIR" 2>&1 | tee "$STEP_LOG"
    check_eq "setup.sh --ancestry-panel exits 0" "${PIPESTATUS[0]}" 0
    if [ "$name" = GRCh38_HAPNEST_reference ]; then
      check_eq "the downloaded panel matches its pin" "$(_sha256 "$panel")" "$HAPNEST_SHA256"
    fi
  fi
  if [ "$name" = GRCh38_HAPNEST_reference ] && [ "$from" != "the Actions cache" ] && [ -n "${E2E_DATA_CACHE:-}" ] \
     && [ "${E2E_HAPNEST_KEEP:-false}" = true ] && [ "$(_sha256 "$panel")" = "$HAPNEST_SHA256" ]; then
    mkdir -p "${cached%/*}"
    ln -f "$panel" "$cached" 2>/dev/null || cp -f "$panel" "$cached"
    echo "Data cache: the panel is in ${cached} for the Actions cache"
  fi
  echo "${CASE_NAME}: ancestry panel from ${from:-EBI}" >> "$E2E_NOTES"
}

# keep_task_evidence DIR LABEL: once a check of this case has failed, keep
# how each nested Nextflow task under DIR ended, before the case removes DIR:
# its .command.err, .exitcode and pgsc_calc logs (pgsc_calc.log,
# pgsc_calc.nextflow.log; the last 64 KiB of each, at most 400 files; never
# a VCF, a score file or any other task input or output), and the runner's
# memory, disk and kernel log at that moment, which show an out-of-memory
# kill. They go to evidence/<case>/LABEL/ under E2E_WORK, which e2e.yml
# uploads only when the leg fails. The leading dot is dropped
# (.command.err -> command.err), because upload-artifact skips hidden files.
# A capture tool that is missing or refused never fails the case.
keep_task_evidence() {
  [ "$FAILS" -gt 0 ] || return 0
  local dir=$1 dest="${E2E_WORK}/evidence/${CASE_NAME}/$2" f
  mkdir -p "$dest" || return 0
  (cd "$dir" 2>/dev/null && find . -type f \( -name .command.err -o -name .exitcode -o -name 'pgsc_calc*.log' \)) \
    | head -n 400 | while IFS= read -r f; do
      mkdir -p "${dest}/${f%/*}" || true
      tail -c 65536 "${dir}/${f}" > "${dest}/${f%/*}/$(basename "$f" | sed 's/^\.//')" || true
    done
  {
    echo "== free -m"; free -m || true
    echo "== df -h"; df -h || true
    echo "== kernel log (OOM lines, last 50)"
    # Hosted runners need sudo for the kernel log.
    { sudo -n dmesg 2>/dev/null || sudo -n journalctl -k -n 50 --no-pager 2>/dev/null || dmesg 2>/dev/null; } | grep -iE 'oom|killed process|out of memory' | tail -n 50 || true
  } > "${dest}/runner.txt" 2>&1 || true
  echo "${CASE_NAME}: kept the task evidence of ${2} in evidence/${CASE_NAME}/${2}"
}

# finish: exit 1 when a check failed, or when no check ran and the case gave
# no NO_CHECKS_REASON; scripts/ci/e2e-run.sh reads the last line it prints.
finish() {
  if [ "$FAILS" -gt 0 ]; then
    echo "${CASE_NAME}: ${FAILS} check(s) failed"
    exit 1
  fi
  if [ -n "$EXTERNAL_SLOW_REASON" ]; then
    echo "${CASE_NAME}: external-slow: ${EXTERNAL_SLOW_REASON}"
    echo "${CASE_NAME}: external-slow: ${EXTERNAL_SLOW_REASON}" >> "$E2E_NOTES"
    exit 75
  fi
  if [ "$CHECKS" -eq 0 ]; then
    if [ -n "$NO_CHECKS_REASON" ]; then
      echo "${CASE_NAME}: no checks run: ${NO_CHECKS_REASON}"
      echo "${CASE_NAME}: no checks run: ${NO_CHECKS_REASON}" >> "$E2E_NOTES"
      exit 0
    fi
    echo "${CASE_NAME}: no check ran, so the case proves nothing (set NO_CHECKS_REASON when that is meant)"
    exit 1
  fi
  echo "${CASE_NAME}: all ${CHECKS} checks passed"
  exit 0
}
