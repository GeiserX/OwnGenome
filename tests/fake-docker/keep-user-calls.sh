#!/usr/bin/env bash
# Steps 02 and 03 and chip-to-vcf.sh, run by hand, never replace a BAM, a VCF,
# a gVCF or an index that they cannot prove they wrote: a vendor's file, a
# file the user edited, or a link. They stop before any container starts, name
# the file, say how to keep both, and leave every file as it was. A record
# beside the file (read count, call pair) is no proof. A rerun on the step's
# own files goes on as before, also after a run killed between two renames,
# and never writes into a hard link of an earlier output.
# Every case is counted, so one run names all that fail.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" THREADS=2
G=$GENOME_DIR S="${GENOME_DIR}/s1"
seed_reference "$G"
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:248956422\n' > "${G}/reference/GRCh38_no_alt_analysis_set.dict"
mkdir -p "${S}/fastq" "${S}/raw" "${G}/reference_hg19" "${G}/liftover"
for r in R1 R2; do printf '@r\nACGT\n+\nIIII\n' | gzip -c > "${S}/fastq/s1_${r}.fastq.gz"; done
printf 'placeholder\n' > "${G}/reference_hg19/human_g1k_v37.fasta"
printf '1\t1000\t0\t50\t51\n' > "${G}/reference_hg19/human_g1k_v37.fasta.fai"
printf 'chain\n' | gzip -c > "${G}/liftover/hg19ToHg38.over.chain.gz"
printf '# human assembly build 37\n# rsid\tchromosome\tposition\tgenotype\nrs1\t1\t100\tAG\n' > "${S}/raw/s1_raw.txt"

use_output_hook
cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
args=" $* " last=${!#}
eq() { sed -n "s/.* --$1=\([^ ]*\) .*/\1/p" <<<"$args"; }
bgzf() {
  { printf '##fileformat=VCFv4.2\n##run=%s\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n' "${FAKE_TAG:-1}" | gzip -c
    printf '\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'; } > "$1"
  printf 'TBI\001 run %s\n' "${FAKE_TAG:-1}" > "${1}.tbi"
}
case "$args" in
  *" minimap2 "*" -d "*) while [ "$1" != -d ]; do shift; done; : > "$(host_path "$2")" ;;
  *" minimap2 "*) printf '@HD\tVN:1.6\n' ;;
  *markdup*) cat > /dev/null; out=$(host_path "$last")
    printf 'BAI run %s\n' "${FAKE_TAG:-1}" > "${out}.bai"; printf 'BAM run %s\n' "${FAKE_TAG:-1}" > "$out" ;;
  *" samtools flagstat "*)
    printf '2 + 0 in total (QC-passed reads + QC-failed reads)\n2 + 0 primary\n2 + 0 paired in sequencing\n' ;;
  *" samtools view -c -F 0x901 "*) echo 0 ;;
  *" samtools view -c "*) echo 2 ;;
  *" samtools quickcheck "*|*/pgp-input-validation.sh*) ;;
  *"/opt/deepvariant/bin/run_deepvariant "*) bgzf "$(host_path "$(eq output_vcf)")"; bgzf "$(host_path "$(eq output_gvcf)")" ;;
  *" bcftools stats "*) printf 'SN\t0\tnumber of records:\t1\n' ;;
  *"bcftools convert --tsv2vcf"*) exit 7 ;;   # the chip run stops here, after its first work
  *) exec "${CASE_WORK}/hook-outputs" image "$@" ;;
esac
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

bad=0
wrong() { echo "WRONG: $*"; bad=$((bad + 1)); }
good() { echo "ok: $*"; }
A="${S}/aligned" V="${S}/vcf"
fresh() { rm -rf "$A" "$V" "${S}/qc" "${S}/logs"; mkdir -p "$A" "$V" "${S}/qc"; }
bam() { printf 'BAM input\n' > "${A}/s1_sorted.bam"; printf 'BAI input\n' > "${A}/s1_sorted.bam.bai"; }
# state: every file of the sample's result folders, with its content (links as links)
state() { find "$A" "$V" "${S}/qc" \( -type f -o -type l \) | sort | while IFS= read -r f; do printf '%s %s %s\n' "$f" "$(readlink "$f" || true)" "$(cksum < "$f" 2>/dev/null || true)"; done; }
STEP02=("${SCRIPTS}/02-alignment.sh" s1) STEP03=("${SCRIPTS}/03-deepvariant.sh" s1 female) CHIP=("${SCRIPTS}/chip-to-vcf.sh" s1 23andme)
# refused NAME HINT FILE COMMAND...: exit 1, FILE named, HINT given, no container, nothing changed
refused() {
  local name=$1 hint=$2 f=$3 before out
  shift 3
  before=$(state); : > "$FAKE_DOCKER_LOG"
  run_rc "$name" "$@"
  out="${CASE_WORK}/${name}.out"
  if [ "$RC" = 1 ] && [ "$(state)" = "$before" ] && ! grep -q '^run ' "$FAKE_DOCKER_LOG" \
    && grep -qF "  ${f}" "$out" && grep -qF -- "$hint" "$out"; then good "$name"; else wrong "${name}: exit ${RC}; $(tail -n 1 "$out")"; fi
}

for f in s1_sorted.bam s1_sorted.bam.bai s1_sorted.bam.csi s1_sorted.bai; do
  fresh; echo HAND > "${A}/${f}"
  refused "02-${f}" ALIGN_DIR=aligned_earlier "${A}/${f}" "${STEP02[@]}"
done
fresh; echo MASTER > "${CASE_WORK}/master"; ln -s "${CASE_WORK}/master" "${A}/s1_sorted.bam"
refused 02-link ALIGN_DIR=aligned_earlier "${A}/s1_sorted.bam" "${STEP02[@]}"
fresh; ln -s "${CASE_WORK}/not-mounted" "${A}/s1_sorted.bam"
refused 02-dead-link ALIGN_DIR=aligned_earlier "${A}/s1_sorted.bam" "${STEP02[@]}"
fresh; echo HAND > "${A}/s1_sorted.bam"; printf 'status\tok\n' > "${S}/qc/s1_read_count.tsv"
refused 02-read-count ALIGN_DIR=aligned_earlier "${A}/s1_sorted.bam" "${STEP02[@]}"

for f in s1.vcf.gz s1.vcf.gz.tbi s1.vcf.gz.csi s1.g.vcf.gz s1.g.vcf.gz.tbi s1.g.vcf.gz.csi; do
  fresh; bam; echo HAND > "${V}/${f}"
  refused "03-${f}" VCF_OUT_DIR=vcf_deepvariant "${V}/${f}" "${STEP03[@]}"
done
fresh; bam; ln -s "${CASE_WORK}/master" "${V}/s1.vcf.gz"
refused 03-link VCF_OUT_DIR=vcf_deepvariant "${V}/s1.vcf.gz" "${STEP03[@]}"
fresh; bam; echo HAND > "${V}/s1.g.vcf.gz"; printf 'step03\tDeepVariant\n' > "${V}/s1.g.vcf.gz.pair.tsv"
refused 03-pair-record VCF_OUT_DIR=vcf_deepvariant "${V}/s1.g.vcf.gz" "${STEP03[@]}"
for f in s1.vcf.gz s1.vcf.gz.tbi s1.vcf.gz.csi s1_chip_sites.vcf.gz s1_chip_sites.vcf.gz.tbi; do
  fresh; echo HAND > "${V}/${f}"
  refused "chip-${f}" s1_chip "${V}/${f}" "${CHIP[@]}"
done
fresh; ln -s "${CASE_WORK}/not-mounted" "${V}/s1.vcf.gz"
refused chip-dead-link s1_chip "${V}/s1.vcf.gz" "${CHIP[@]}"

# A working file in raw/ that is a link: the file behind it is not written
for f in tsv2vcf.tsv{,.snv,.rcrs,.ploidy,.sorted,.dedup} indel_sites.tsv{,.rcrs}; do
  fresh; echo MASTER > "${CASE_WORK}/master"; ln -sf "${CASE_WORK}/master" "${S}/raw/s1_${f}"
  run_rc "chip-raw-link-${f}" "${CHIP[@]}"
  if [ "$(cat "${CASE_WORK}/master")" = MASTER ] && [ "$RC" = 7 ]; then good "chip: the file behind the link raw/s1_${f}"; else wrong "chip: exit ${RC}, the file behind the link raw/s1_${f} holds: $(head -n 1 "${CASE_WORK}/master")"; fi
  rm -rf "${S}/raw/s1_${f}" "${S}/raw/previous"
done

# The way out that the message names works: the user's VCF stays beside step 03's.
fresh; bam; echo HAND > "${V}/s1.vcf.gz"
run_expect 0 03-both env VCF_OUT_DIR=vcf_deepvariant "${STEP03[@]}"
if [ "$(cat "${V}/s1.vcf.gz")" = HAND ] && [ -s "${S}/vcf_deepvariant/s1.vcf.gz" ]; then good "VCF_OUT_DIR keeps both"; else wrong "VCF_OUT_DIR does not keep both"; fi

# has FILE TEXT, also in a gzip file
has() { if [[ "$1" == *.gz ]]; then grep -qF -- "$2" < <(gzip -dc "$1" 2>/dev/null); else grep -qF -- "$2" "$1"; fi; }
for s in 02 03; do
  fresh
  if [ "$s" = 02 ]; then cmd=("${STEP02[@]}") files=("${A}/s1_sorted.bam" "${A}/s1_sorted.bam.bai")
  else bam; cmd=("${STEP03[@]}") files=("${V}/s1.vcf.gz" "${V}/s1.g.vcf.gz" "${V}/s1.vcf.gz.tbi" "${V}/s1.g.vcf.gz.tbi"); fi
  run_expect 0 "${s}-first" "${cmd[@]}"
  ln "${files[0]}" "${CASE_WORK}/hard-${s}.gz"; was=$(cksum < "${CASE_WORK}/hard-${s}.gz")
  run_rc "${s}-again" env FAKE_TAG=2 "${cmd[@]}"
  n=0; for f in "${files[@]}"; do ! has "$f" 'run 2' && ! has "$f" 'run=2' || n=$((n + 1)); done
  if [ "$RC" = 0 ] && [ "$n" = "${#files[@]}" ]; then good "${s}: a rerun replaces its own files"; else wrong "${s}: a rerun of its own files: exit ${RC}, ${n} new"; fi
  if [ "$(cksum < "${CASE_WORK}/hard-${s}.gz")" = "$was" ]; then good "${s}: a hard link keeps the earlier output"; else wrong "${s}: the rerun wrote into a hard link"; fi
  # Killed after the first rename, so the first new file stands beside the older ones. The rename (mv, or og setup
  # take-name) stops the run.
  mkdir -p "${CASE_WORK}/killbin"
  cat > "${CASE_WORK}/killbin/og" <<'KILL'
#!/usr/bin/env bash
if [ "${0##*/}" = mv ]; then /bin/mv "$@" || exit; else "${REAL_OG:?}" "$@" || exit; fi
case "${0##*/} $*" in "mv "*s1*.bam | "mv "*s1.g.vcf.gz | "og setup take-name "*s1*.bam | "og setup take-name "*s1.g.vcf.gz) kill -9 "$PPID" ;; esac
KILL
  cp "${CASE_WORK}/killbin/og" "${CASE_WORK}/killbin/mv"; chmod +x "${CASE_WORK}/killbin/og" "${CASE_WORK}/killbin/mv"
  run_rc "${s}-killed" env FAKE_TAG=3 REAL_OG="${OG:-${REPO_ROOT}/bin/og}" OG="${CASE_WORK}/killbin/og" PATH="${CASE_WORK}/killbin:${PATH}" "${cmd[@]}"
  [ "$RC" != 0 ] || wrong "${s}: the run was not killed"
  run_rc "${s}-after-kill" env FAKE_TAG=4 "${cmd[@]}"
  if [ "$RC" = 0 ] && { has "${files[0]}" 'run 4' || has "${files[0]}" 'run=4'; }; then good "${s}: a rerun after a kill between two renames"; else wrong "${s}: after a kill: exit ${RC}; $(tail -n 2 "${CASE_WORK}/${s}-after-kill.out")"; fi
  # An edit makes the file the user's.
  echo EDITED >> "${files[0]}"
  refused "${s}-edited" "$([ "$s" = 02 ] && echo ALIGN_DIR || echo VCF_OUT_DIR)" "${files[0]}" "${cmd[@]}"
done

[ "$bad" -eq 0 ] || fail "${bad} case(s) wrong"
echo "steps 02 and 03 and the chip converter keep what is not theirs"
