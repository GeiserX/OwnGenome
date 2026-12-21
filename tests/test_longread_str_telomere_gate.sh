#!/usr/bin/env bash
# og-leg: OG_REQUIRED
# Steps 09 (ExpansionHunter), 09b (Stranger) and 10 (TelomereHunter) are
# for short reads. ExpansionHunter sizes a repeat from reads of one fixed
# length; TelomereHunter counts telomeric repeats per short read. On a BAM
# whose read groups say PL:PACBIO or PL:ONT they used to run anyway, and
# the report showed their sizes and telomere content as for short reads.
# Now og longread platform reads the header first: on long reads neither
# tool runs, the earlier results are removed, and each step writes a
# "not run: long reads" line that step 09b and the report read.
#
# A fake `docker` on PATH stands in for the containers: the og call runs
# the real og on the host (OG, else bin/og), with /genome rewritten to the
# test's genome folder; ExpansionHunter, TelomereHunter and Stranger write
# a small output and log their call.
#
# Control: the same steps on a PL:ILLUMINA BAM run every tool and write no
# not-run line, so the checks can fail.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }
check() { if "${@:2}"; then pass "$1"; else fail "$1"; fi; }

OG=${OG:-${REPO}/bin/og}
if ! "$OG" version > /dev/null 2>&1; then
  if [ -n "${OG_REQUIRED:-}" ]; then echo "FAIL: og is not built (scripts/setup.sh --og)"; exit 1; fi
  echo "skip: og is not built for this machine, and steps 09 and 10 run it (scripts/setup.sh --og)"
  exit 0
fi
export OG

mkdir -p "${WORK}/bin"
cat > "${WORK}/bin/docker" <<'FAKE'
#!/usr/bin/env bash
host() { printf '%s' "${GENOME_DIR}${1#/genome}"; }
args=("$@")
for ((i = 0; i < ${#args[@]}; i++)); do
  case "${args[i]}" in
    /pgp-bin/og)
      rest=()
      for a in "${args[@]:i+1}"; do
        case "$a" in /genome/*) rest+=("$(host "$a")") ;; *) rest+=("$a") ;; esac
      done
      exec "$OG" "${rest[@]}" ;;
    ExpansionHunter)
      echo ExpansionHunter >> "$FAKE_DOCKER_LOG"
      for ((j = i; j < ${#args[@]}; j++)); do
        if [ "${args[j]}" = --output-prefix ]; then p=$(host "${args[j + 1]}"); fi
      done
      printf '##fileformat=VCFv4.2\n' > "${p}.vcf"
      printf '{}\n' > "${p}.json"
      exit 0 ;;
    telomerehunter2)
      echo telomerehunter2 >> "$FAKE_DOCKER_LOG"
      for ((j = i; j < ${#args[@]}; j++)); do
        case "${args[j]}" in
          -o) o=$(host "${args[j + 1]}") ;;
          -p) s=${args[j + 1]} ;;
        esac
      done
      mkdir -p "${o}/${s}"
      printf 'PID\ttel_content\n%s\t100\n' "$s" > "${o}/${s}/${s}_summary.tsv"
      exit 0 ;;
    stranger)
      echo stranger >> "$FAKE_DOCKER_LOG"
      printf '##fileformat=VCFv4.2\n'
      exit 0 ;;
  esac
done
exit 0
FAKE
chmod +x "${WORK}/bin/docker"

# bam FILE HEADER: the start of a BAM (gzip of magic, l_text, the text),
# enough for og to read the header.
bam() {
  local text=$2 n
  n=${#text}
  { printf 'BAM\001'; printf '%b' "\\$(printf '%03o' "$n")\\000\\000\\000"; printf '%s' "$text"; head -c 64 /dev/zero; } | gzip -c > "$1"
  : > "${1}.bai"
}

GD="${WORK}/genome"
mkdir -p "${GD}/reference"
: > "${GD}/reference/GRCh38_no_alt_analysis_set.fasta"
: > "${GD}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
mkdir -p "${GD}/LR/aligned" "${GD}/SR/aligned"
bam "${GD}/LR/aligned/LR_sorted.bam" $'@HD\tVN:1.6\n@RG\tID:a\tPL:PACBIO\tSM:LR\n'
bam "${GD}/SR/aligned/SR_sorted.bam" $'@HD\tVN:1.6\n@RG\tID:a\tPL:ILLUMINA\tSM:SR\n'
check "og names the long-read platform" [ "$("$OG" longread platform "${GD}/LR/aligned/LR_sorted.bam")" = PACBIO ]
check "og prints nothing for short reads" [ -z "$("$OG" longread platform "${GD}/SR/aligned/SR_sorted.bam")" ]

# Results of an earlier run of the long-read sample, which must go.
mkdir -p "${GD}/LR/expansion_hunter" "${GD}/LR/telomere/LR/LR"
for f in LR_eh.vcf LR_eh.json LR_eh_stranger.vcf LR_eh_catalog.json; do echo old > "${GD}/LR/expansion_hunter/${f}"; done
echo old > "${GD}/LR/telomere/LR/LR/LR_summary.tsv"
# The summary the Nextflow module writes, one folder up; og summary reads it too.
echo old > "${GD}/LR/telomere/LR/LR_summary.tsv"
# A not-run line left by an earlier long-read run of the short-read sample.
mkdir -p "${GD}/SR/expansion_hunter" "${GD}/SR/telomere/SR"
echo "not run: long reads (PL:ONT); stale" > "${GD}/SR/expansion_hunter/SR_eh_not_run.txt"
echo "not run: long reads (PL:ONT); stale" > "${GD}/SR/telomere/SR/SR_telomere_not_run.txt"

# step SCRIPT SAMPLE [SEX]: run a step with the fake docker; its log in
# ${WORK}/SCRIPT-SAMPLE.log, the tools it ran in ${WORK}/SAMPLE.tools.
step() {
  local rc=0
  PATH="${WORK}/bin:${PATH}" GENOME_DIR="$GD" FAKE_DOCKER_LOG="${WORK}/${2}.tools" \
    "$BASH" "${REPO}/scripts/${1}" "${@:2}" > "${WORK}/${1}-${2}.log" 2>&1 || rc=$?
  [ "$rc" -eq 0 ] || { echo "--- ${1} ${2} exited ${rc}:"; cat "${WORK}/${1}-${2}.log"; }
  return "$rc"
}
ran() { grep -qx "$2" "${WORK}/${1}.tools" 2>/dev/null; }
not() { ! "$@"; }
gone() { local f; for f in "$@"; do [ ! -e "$f" ] || return 1; done; }
said() { grep -qF "$2" "$1"; }

# --- long reads -------------------------------------------------------------------------
EH="${GD}/LR/expansion_hunter"
check "09 on PL:PACBIO exits 0" step 09-expansion-hunter.sh LR male
check "09 on PL:PACBIO does not run ExpansionHunter" not ran LR ExpansionHunter
check "09 on PL:PACBIO writes the not-run line" \
  [ "$(cat "${EH}/LR_eh_not_run.txt" 2>/dev/null)" = "not run: long reads (PL:PACBIO); ExpansionHunter sizes repeats from short reads" ]
check "09 on PL:PACBIO says why in its log" said "${WORK}/09-expansion-hunter.sh-LR.log" "ExpansionHunter not run: long reads (PL:PACBIO)"
check "09 on PL:PACBIO removes the earlier results" gone "${EH}/LR_eh.vcf" "${EH}/LR_eh.json" "${EH}/LR_eh_stranger.vcf" "${EH}/LR_eh_catalog.json"
check "09b after it exits 0" step 09b-stranger.sh LR
check "09b after it does not run Stranger" not ran LR stranger
check "09b after it says not run, and why" said "${WORK}/09b-stranger.sh-LR.log" "Stranger not run: long reads (PL:PACBIO)"
check "09b after it writes no Stranger VCF" [ ! -e "${EH}/LR_eh_stranger.vcf" ]
check "10 on PL:PACBIO exits 0" step 10-telomere-hunter.sh LR
check "10 on PL:PACBIO does not run TelomereHunter" not ran LR telomerehunter2
check "10 on PL:PACBIO writes the not-run line" \
  [ "$(cat "${GD}/LR/telomere/LR/LR_telomere_not_run.txt" 2>/dev/null)" = "not run: long reads (PL:PACBIO); TelomereHunter measures telomere content on short reads" ]
check "10 on PL:PACBIO removes the earlier summary" [ ! -e "${GD}/LR/telomere/LR/LR/LR_summary.tsv" ]
check "10 on PL:PACBIO removes the earlier Nextflow summary" [ ! -e "${GD}/LR/telomere/LR/LR_summary.tsv" ]

# --- control: short reads --------------------------------------------------------------
check "09 on PL:ILLUMINA exits 0" step 09-expansion-hunter.sh SR female
check "09 on PL:ILLUMINA runs ExpansionHunter" ran SR ExpansionHunter
check "09 on PL:ILLUMINA writes the VCF" [ -s "${GD}/SR/expansion_hunter/SR_eh.vcf" ]
check "09 on PL:ILLUMINA removes an old not-run line" [ ! -e "${GD}/SR/expansion_hunter/SR_eh_not_run.txt" ]
step 09b-stranger.sh SR || fail "09b on PL:ILLUMINA exited non-zero"
check "09b on it runs Stranger" ran SR stranger
step 10-telomere-hunter.sh SR || fail "10 on PL:ILLUMINA exited non-zero"
check "10 on PL:ILLUMINA runs TelomereHunter" ran SR telomerehunter2
check "10 on PL:ILLUMINA writes the summary" [ -s "${GD}/SR/telomere/SR/SR/SR_summary.tsv" ]
check "10 on PL:ILLUMINA removes an old not-run line" [ ! -e "${GD}/SR/telomere/SR/SR_telomere_not_run.txt" ]

if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed."
