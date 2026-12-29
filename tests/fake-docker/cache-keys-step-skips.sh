#!/usr/bin/env bash
# The GATK, FreeBayes and Octopus callers (03a, 03b, 03d) and Mutect2 (29) skip
# their own finished result only while its receipt matches what the inputs hold
# now (scripts/lib/cache.sh). For each of the four:
# - a second run starts no container and says that the result is verified. On a
#   disk where og keeps no digest it says that the BAM was not read again;
# - the run record that the report and a run without the BAM read is there, and
#   it is written again after a run that was stopped before it wrote it;
# - a GENOME_DIR moved to another path keeps the result;
# - a reference or a .fai changed in place, with its size and time put back,
#   calls again, also when only bytes in the middle of the FASTA differ;
# - a result with no receipt whose record fits this run stays, on both kinds of
#   disk. Each run says that its inputs are unknown and gives the command that
#   makes it again. That command does call again. Where og keeps no digest it
#   gets no receipt and the BAM is not read whole;
# - a result with no receipt is called again when the reference changed;
# - a result that og adopts keeps its note in every run;
# - once the BAM is deleted, a result with a receipt stays and no container
#   runs, and the printed command calls again when the BAM is back.
# And: a repaired .dict calls 03a again; Octopus calls again for another sex, and
# step 29 for other INTERVALS; step 29 keeps the index and the filter statistics that GATK
# writes beside its VCF, and calls again when one of them is gone.
# cache-keys-run-folders.sh sources this file and runs the loop for 03c, 04 and 04b.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" THREADS=4
# Every step below removes its notes: nothing may be left here at the end.
export TMPDIR="${CASE_WORK}/tmp"; mkdir "$TMPDIR"
unset OG_CACHE_MEMO
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
REF="${G}/reference/GRCh38_no_alt_analysis_set"
# Longer than the first and the last MiB together, which the old check reads.
truncate -s 3000000 "${REF}.fasta"
printf 'chr1\t248956422\t6\t60\t61\nchrX\t156040895\t253105752\t60\t61\nchrY\t57227415\t411747563\t60\t61\nchrM\t16569\t469928629\t60\t61\n' > "${REF}.fasta.fai"
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${REF}.dict"
! type seed_run_folders > /dev/null 2>&1 || seed_run_folders
use_output_hook
cat > "${CASE_WORK}/caller-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
bgzf() {
  mkdir -p "$(dirname "$1")"
  { printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n' | gzip -c
    printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'; } > "$1"
}
case " ${*:2} " in
  *" freebayes "*) printf '##fileformat=VCFv4.2\n'; exit 0 ;;
  *" samtools view -H "*) printf '@HD\tVN:1.6\n@RG\tID:lane1\tSM:sample1\n'; exit 0 ;;
  *" bcftools index "*) printf 'TBI\001' > "$(host_path "${*: -1}").tbi"; exit 0 ;;
  *" bcftools stats "*) printf 'SN\t0\tnumber of records:\t1\n'; exit 0 ;;
  *" rm -rf /genome/sample1/"*) rm -rf "$(host_path "${*: -1}")"; exit 0 ;;
  *" --runDir "*)
    # Strelka2 and Manta refuse a folder that holds a workflow.
    d=$(host_path "${*: -1}")
    [ ! -e "${d}/runWorkflow.py" ] || { echo "already contains a workflow script file" >&2; exit 1; }
    mkdir -p "$d"; echo "$*" > "${d}/runWorkflow.py"; exit 0 ;;
  *"/runWorkflow.py "*)
    # As pyflow does: the finished tasks are on a list, and one that is there
    # writes nothing again.
    d=$(host_path "$2"); d=${d%/*}
    [ -z "${FAKE_STOP:-}" ] || exit 137
    [ ! -e "${d}/workspace/finished" ] || exit 0
    mkdir -p "${d}/workspace"; : > "${d}/workspace/finished"
    for f in variants diploidSV; do bgzf "${d}/results/variants/${f}.vcf.gz"; printf 'TBI\001' > "${d}/results/variants/${f}.vcf.gz.tbi"; done
    exit 0 ;;
esac
"${CASE_WORK}/hook-outputs" "$@"
# A VCF that a tool writes with -O or -o is a finished BGZF file. GATK and
# Octopus index it, and FilterMutectCalls writes its statistics.
read -r -a args <<<"${*:2}"
for ((i = 0; i + 1 < ${#args[@]}; i++)); do
  case "${args[i]}:${args[i+1]}" in
    -O:*.vcf.gz|-o:*.vcf.gz)
      f=$(host_path "${args[i+1]}"); bgzf "$f"
      case " ${*:2} " in *" bcftools "*) ;; *) printf 'TBI\001' > "${f}.tbi" ;; esac
      case " ${*:2} " in *" FilterMutectCalls "*) printf 'statistic\n' > "${f}.filteringStats.tsv" ;; esac ;;
  esac
done
HOOK
chmod +x "${CASE_WORK}/caller-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/caller-hook"
# An og that lists its cache calls, so a case can see that no token was taken.
OG_REAL=${OG:-${REPO_ROOT}/bin/og}
# shellcheck disable=SC2016  # the listing og expands them
printf '#!/usr/bin/env bash\n[ "$1" != cache ] || echo "$2" >> "%s"\nexec "%s" "$@"\n' "${CASE_WORK}/og-calls" "$OG_REAL" > "${CASE_WORK}/og-listed"
chmod +x "${CASE_WORK}/og-listed"
export OG="${CASE_WORK}/og-listed"
# Where og keeps digests from run to run (not in a container), both kinds of disk are tested here.
memo_disks "${REF}.fasta"

ran() { grep -qE -- "$1" "$FAKE_DOCKER_LOG"; }
# step NAME: run the step of this round, as the disk of this round.
step() {
  : > "$FAKE_DOCKER_LOG"; : > "${CASE_WORK}/og-calls"
  run_expect 0 "$1" env ${NO_MEMO:+OG_CACHE_MEMO=off} "${SCRIPTS}/${STEP}.sh" sample1 ${SEX:+"$SEX"}
}
VERIFIED='^Verified: made from these inputs and settings, by content\.$'
NOT_READ='^BAM not read again: same size, time, first and last MiB as when this result was made\.$'
UNKNOWN='^NOTE: kept, inputs unknown: step [0-9a-d]+ did not run\. .* To make this step and what reads it again \(it can take hours\): '
called() { step "$1"; ran "$CALL" || fail "$1: did not call again${2:+: $2}"; output_lacks "$1" "$VERIFIED|$NOT_READ|$UNKNOWN"; [ -n "$OLD_RECORD" ] || [ -s "$RUN" ] || fail "$1: left no run record"; }
# Step 04b writes its high-confidence file again with bcftools on a skip too.
kept() {
  local tool='^run '
  [ "$STEP" != 04b-gridss ] || tool=$CALL
  step "$1"; ! ran "$tool" || fail "$1: a container ran"; output_has "$1" "$2"
}
# in_place FILE OFFSET TEXT: write TEXT there and put the time back.
in_place() {
  touch -r "$1" "${CASE_WORK}/time"
  printf '%s' "$3" | dd of="$1" bs=1 seek="$2" conv=notrunc 2> /dev/null
  touch -r "${CASE_WORK}/time" "$1"
}
# command_of NAME: what the note of that run tells the user to run.
command_of() {
  local c
  c=$(sed -n 's/^NOTE: kept, inputs unknown.*(it can take hours): //p' "${CASE_WORK}/$1.out")
  [ -n "$c" ] || fail "$1: the note has no command"
  printf '%s' "$c"
}
# by_command NAME FROM: the command of FROM's note calls again.
by_command() {
  local c
  c=$(command_of "$2")
  : > "$FAKE_DOCKER_LOG"
  run_expect 0 "$1" env -u GENOME_DIR ${NO_MEMO:+OG_CACHE_MEMO=off} bash -c "$c"
  ran "$CALL" || fail "$1: the printed command did not make the step again: ${c}"
}

BAM="${G}/sample1/aligned/sample1_sorted.bam"
N=0
# STEP|the call of its tool|its VCF|its run record|the function that writes the
# record a step wrote before receipts, when it writes none now. A file that sources
# this one sets SPECS first. An empty list runs no loop, and ${SPECS+x} misses it.
declare -p SPECS > /dev/null 2>&1 || SPECS=(
  '03a-gatk-haplotypecaller| HaplotypeCaller |vcf_gatk/sample1|vcf_gatk/sample1.run|'
  '03b-freebayes| freebayes |vcf_freebayes/sample1|vcf_freebayes/sample1.run|'
  '03d-octopus| octopus -R |vcf_octopus/sample1|vcf_octopus/sample1.run|'
  '29-mutect2-somatic| Mutect2 |somatic/sample1_somatic_filtered|somatic/sample1_somatic_filtered.run|')
for spec in ${SPECS[@]+"${SPECS[@]}"}; do
  IFS='|' read -r STEP CALL OUT RECORD OLD_RECORD <<< "$spec"
  s=${STEP%%-*}
  SEX=male
  case "$s" in 04* | 29) SEX= ;; esac
  for disk in "${DISKS[@]}"; do
    NO_MEMO=
    [ "$disk" = on ] || NO_MEMO=yes
    t="${s}-${disk}"
    # og records a mark or a kept digest only of a file that nothing touched for
    # 2 s. The sleep on this PATH is a stand-in that waits 0.05 s.
    rm -rf "${G:?}/sample1/${OUT%%/*}"
    VCF="${G}/sample1/${OUT}.vcf.gz" RUN="${G}/sample1/${RECORD}"
    touch -t 202001010000 "$BAM" "${BAM}.bai"
    /bin/sleep 2.2
    called "${t}-first"
    [ -s "${VCF}.ogkey" ] || fail "${t}: no receipt"
    # What a skip on a receipt says on this disk, and never both.
    SKIP=$VERIFIED OTHER=$NOT_READ
    if [ -n "$NO_MEMO" ]; then SKIP=$NOT_READ OTHER=$VERIFIED; fi
    kept "${t}-again" "$SKIP"
    output_lacks "${t}-again" "$OTHER"

    if [ -z "$OLD_RECORD" ]; then
      cp "$RUN" "${CASE_WORK}/run"
      rm -f "$RUN"
      kept "${t}-no-record" "$SKIP"
      cmp "$RUN" "${CASE_WORK}/run" || fail "${t}: the run record was not written again"
    fi

    mv "$G" "${CASE_WORK}/moved"
    GENOME_DIR="${CASE_WORK}/moved" kept "${t}-moved" "$SKIP"
    mv "${CASE_WORK}/moved" "$G"

    N=$((N + 1))
    in_place "${REF}.fasta" 1500000 "edit${N}"
    called "${t}-middle-of-the-reference" "bytes in the middle of the reference changed"
    kept "${t}-new-reference" "$SKIP"
    in_place "${REF}.fasta.fai" 15 "$((N % 10))"  # where chr1 starts, not its length
    called "${t}-fai" "the .fai changed"

    # The BAM is deleted to save disk space. Step 04 needs it, as before.
    if [ "$s" != 04 ]; then
    mkdir -p "${CASE_WORK}/away"
    mv "$BAM" "${BAM}.bai" "${CASE_WORK}/away/"
    kept "${t}-no-bam" '^NOTE: kept, inputs unknown: there is no BAM, so step '
    [ -s "$VCF" ] && [ -s "${VCF}.ogkey" ] || fail "${t}-no-bam: the result or its receipt is gone"
    mv "${CASE_WORK}/away/"* "$(dirname "$BAM")/"
    /bin/sleep 2.2
    by_command "${t}-bam-is-back" "${t}-no-bam"
    fi

    # A result from before receipts whose record fits, as the upgrade finds
    # it: og has recorded nothing of this folder yet.
    rm -rf "${G}/.owngenome-upgrade" "${G}/sample1/.owngenome-upgrade"
    find "${G}/sample1/${OUT%%/*}" -name '*.ogkey' -delete
    [ -z "$OLD_RECORD" ] || "$OLD_RECORD"
    for n in 1 2; do
      kept "${t}-old-${n}" "$UNKNOWN"
      output_lacks "${t}-old-${n}" "$VERIFIED|$NOT_READ"
      [ -z "$NO_MEMO" ] || [ "$(cat "${CASE_WORK}/og-calls")" = memo ] || fail "${t}-old-${n}: og took a token, which reads the whole BAM: $(cat "${CASE_WORK}/og-calls")"
      [ -z "$NO_MEMO" ] || [ ! -e "${VCF}.ogkey" ] || fail "${t}-old-${n}: a result nobody can check got a receipt"
    done
    by_command "${t}-old-command" "${t}-old-2"
    kept "${t}-after-command" "$SKIP"
    if [ "$s" != 29 ] && [ -z "$OLD_RECORD" ]; then
      rm -f "${VCF}.ogkey" "${VCF}.tbi.ogkey"
      in_place "${REF}.fasta" 0 ">${N}"
      called "${t}-old-other-reference" "the reference changed after a result without a receipt"
    fi
  done
done
[ "${0##*/}" = cache-keys-step-skips.sh ] || return 0

# Without a file that ships with OwnGenome among the inputs, og can adopt such a
# result: it gets a receipt, and still no run calls it verified.
if [ "${#DISKS[@]}" -eq 2 ]; then
  STEP=03a-gatk-haplotypecaller CALL=' HaplotypeCaller ' SEX='' NO_MEMO='' OLD_RECORD='' RUN="${G}/sample1/vcf_gatk/sample1.run"
  VCF="${G}/sample1/vcf_gatk/sample1.vcf.gz"
  called adopt-first
  rm -rf "${G}/.owngenome-upgrade" "${G}/sample1/.owngenome-upgrade"
  rm -f "${VCF}.ogkey" "${VCF}.tbi.ogkey"
  for n in 1 2; do
    kept "adopted-${n}" "$UNKNOWN"
    output_lacks "adopted-${n}" "$VERIFIED"
    [ -s "${VCF}.ogkey" ] || fail "adopted-${n}: no receipt"
  done
  by_command adopted-command adopted-2
  kept adopted-after-command "$VERIFIED"
fi

# 03a reads the dictionary too.
STEP=03a-gatk-haplotypecaller CALL=' HaplotypeCaller ' SEX=male NO_MEMO=yes RUN="${G}/sample1/vcf_gatk/sample1.run"
step dict-before
printf '@SQ\tSN:chrX\tLN:156040895\n' >> "${REF}.dict"
called dict-repaired "the dictionary was repaired"

# The sex is a setting: Octopus leaves chrY out for a female sample.
STEP=03d-octopus CALL=' octopus -R ' RUN="${G}/sample1/vcf_octopus/sample1.run"
step sex-male
SEX=female
called sex-female "the sample is female now"
[[ "$(head -n 1 "$RUN")" == *" sex=female "* ]] || fail "the record of 03d does not name the sex"
kept sex-female-again "$NOT_READ"
# With no sex chrY is called, and nothing but the setting tells the two apart.
SEX=''
called sex-none "the sample has no recorded sex now"

# Two calls of step 29 that read no interval BED differ only by the setting.
STEP=29-mutect2-somatic CALL=' Mutect2 ' SEX='' RUN="${G}/sample1/somatic/sample1_somatic_filtered.run"
export INTERVALS=chr1
called intervals-one
INTERVALS=chrX
called intervals-other "other INTERVALS were asked for"
unset INTERVALS

# What GATK writes beside the VCF of step 29 is part of its result.
VCF="${G}/sample1/somatic/sample1_somatic_filtered.vcf.gz"
for f in "${VCF}.tbi" "${VCF}.filteringStats.tsv"; do
  step side-file
  [ -s "$f" ] || fail "step 29 lost ${f##*/}, which GATK wrote beside its VCF"
  rm -f "$f"
  called "side-file-gone" "${f##*/} is gone"
  [ -s "$f" ] || fail "step 29 did not write ${f##*/} again"
done

left=$(find "$TMPDIR" -mindepth 1 -maxdepth 1 -name "owngenome-notes.*")
[ -z "$left" ] || fail "a step left its notes behind: ${left}"

echo "03a, 03b, 03d and 29 skip on a receipt, keep an old result with a note, and call again after a change."
