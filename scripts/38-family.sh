#!/usr/bin/env bash
# Step 38: family analysis of two or more processed samples (opt-in)
# Usage: ./scripts/38-family.sh <family_name> [pedigree.tsv | families.tsv]
# Input: a pedigree (assets/pedigree.example.tsv: sample, sex, father, mother,
#        partner, tab separated; default $GENOME_DIR/<family_name>/pedigree.tsv),
#        or a families file (assets/families.example.tsv: the same with a
#        leading family column) holding the family <family_name>,
#        naming two or more samples that have a DeepVariant gVCF in
#        $GENOME_DIR/<sample>/vcf/<sample>.g.vcf.gz (step 03), and somalier's
#        sites (setup.sh --sample-qc-data)
# Output: $GENOME_DIR/<family_name>/, a folder of its own (the name may not be
#   a sample's):
#   pedigree.tsv           the pedigree the step read (the family's rows of a
#                          families file, copied beside it as families.tsv);
#                          a file with other content goes to previous/<time>/
#   family_plan.tsv        which family analyses ran and why (og family plan's table)
#   family.vcf.gz          the members joint-called by GLnexus
#   somalier/              somalier relate over the members' gVCFs
#   relationships.tsv      each pair's declared and measured relatedness, verdict
#   sex_check.tsv          each sequenced member: the sex from the reads against
#                          the pedigree's, verdict
#   family.phased.vcf.gz   WhatsHap's phasing by inheritance (complete trios only)
#   <child>_inheritance.tsv.gz  the allele from each parent, site by site
#   <child>_segments.tsv   the chromosome map: the stretches from each parent
#                          (and from which grandparent, when one is sequenced)
#   <child>_dnapainter.csv the same stretches in DNA Painter's import format
#   <child>_segments.svg   the map drawn
#   de_novo.tsv            de novo candidates (children with both parents sequenced)
#   compound_het.tsv       pairs of a child's clinical-filter candidates (step 23)
#                          in one gene, in trans or in cis
#   trio_sites.tsv         per child, the sites the de novo screen compared
#   family_report.md       all of it in words
#   ibd_pairs.tsv          the DNA each pair shares by descent (hap-ibd on the joint
#                          call phased by Beagle): total and longest cM, share of
#                          the analysed map, degree; only with the phasing panel
#   ibd_segments.tsv       each shared stretch: chromosome, start, end, cM
#   ibd_report.md          the shared segments in words
#   ibd/                   Beagle's phased VCF and hap-ibd's output, per chromosome
#   previous/              the joint calls, tables, maps and reports of an earlier
#                          run, moved here once this run's pedigree is accepted
#
# The step stops (exit 1) when a pair's measured relatedness disagrees with
# the pedigree, or a member's sex from the reads (somalier's chrX and chrY)
# differs from the pedigree's, before any phasing: a sample swap or a wrong
# pedigree line. relationships.tsv says which pair and why; the message names
# the member and the likely swap. The joint call and the results of an earlier
# run stay in the folder then, so FAMILY_IBD_ONLY runs the same check again
# before it reads the joint call. The rules are og family's
# (rust/crates/og-steps/src/family), the code the Nextflow FAMILY workflow (--pedigree) runs too.
#
# Env: SOMALIER_SITES  sites VCF (default reference/somalier/sites.hg38.vcf.gz),
#                      inside GENOME_DIR
#      THREADS         CPUs of GLnexus, Beagle and hap-ibd (default 8)
#      GLNEXUS_PRESET  required for a joint call. Use DeepVariantWES for verified exome
#                      or targeted capture gVCFs, or DeepVariantWGS for verified WGS gVCFs.
#      GLNEXUS_MEM     memory of GLnexus's container in GiB (default 32)
#                      Its --mem-gbytes budget is a quarter of this, rounded down (at least 1).
#      ANCESTRY_FINE_DIR  the phased reference panel and genetic maps the shared
#                      segments need: step 26b's panel folder (setup.sh
#                      --ancestry-fine-panel; default
#                      reference/ancestry_fine/<ANCESTRY_FINE_PANEL>). Without
#                      it, or with none, the step skips the shared segments
#      FAMILY_IBD_ONLY true: only the shared segments, on the family.vcf.gz an
#                      earlier run of this step wrote (after installing the
#                      panel, without joint-calling again), with the pedigree
#                      of that run
set -euo pipefail

FAMILY=${1:?Usage: $0 <family_name> [pedigree.tsv | families.tsv]}
PEDIGREE=${2:-}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# No one sample's folder is writable here: run_in mounts only the family folder.
unset SAMPLE
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/companion-input.sh
. "$(dirname "$0")/lib/companion-input.sh"
# shellcheck source=lib/family-check.sh
. "$(dirname "$0")/lib/family-check.sh"
# shellcheck source=lib/keep-user-files.sh
. "$(dirname "$0")/lib/keep-user-files.sh"
trap cleanup_input_validation EXIT
# The family name names its folder, so it follows the sample-name rule.
validate_sample "$FAMILY"
IBD_ONLY=${FAMILY_IBD_ONLY:-false}
if [ "$IBD_ONLY" = true ]; then
  require_image BCFTOOLS_IMAGE BEAGLE_IMAGE HAP_IBD_IMAGE OG_IMAGE
else
  case "${GLNEXUS_PRESET:-}" in
    DeepVariantWES|DeepVariantWGS) ;;
    *)
      echo "ERROR: Set GLNEXUS_PRESET to DeepVariantWES or DeepVariantWGS according to the assay for the family's gVCFs." >&2
      exit 2 ;;
  esac
  require_image GLNEXUS_IMAGE BCFTOOLS_IMAGE SOMALIER_IMAGE WHATSHAP_IMAGE OG_IMAGE
fi
GLNEXUS_MEM=${GLNEXUS_MEM:-32}
if [ "$IBD_ONLY" != true ]; then
  # shellcheck source=lib/resource-preflight.sh
  . "$(dirname "$0")/lib/resource-preflight.sh"
  check_step_memory "$CONTAINER_ENGINE" GLnexus GLNEXUS_MEM "$GLNEXUS_MEM"
fi
OUT="${GENOME_DIR}/${FAMILY}"
OUT_C="/genome/${FAMILY}"
PEDIGREE=${PEDIGREE:-${OUT}/pedigree.tsv}
SITES=${SOMALIER_SITES:-${GENOME_DIR}/reference/somalier/sites.hg38.vcf.gz}
case "$SITES" in /*) ;; *) SITES="${GENOME_DIR}/${SITES}" ;; esac
IBD_PANEL=${ANCESTRY_FINE_DIR:-${GENOME_DIR}/reference/ancestry_fine/${ANCESTRY_FINE_PANEL}}

# ibd_segments: the DNA each pair of members shares by descent, from
# ${OUT}/family.vcf.gz. On each autosome with the panel's SNVs and genetic
# map: the joint call's genotypes at the panel's SNVs (same position and
# alleles), phased by Beagle against the panel, then hap-ibd's segments, then
# og family ibd's tables. The Nextflow FAMILY_IBD_* processes
# (modules/local/ibd) run the same commands. Returns 1 when a tool fails.
ibd_segments() {
  local P C chroms
  P=$(cpath "$IBD_PANEL") || return 1
  C="${OUT_C}/ibd"
  results_aside "${OUT}/ibd" "${OUT}"/ibd_{pairs,segments}.tsv "${OUT}/ibd_report.md" || return 1
  mkdir -p "${OUT}/ibd"
  echo ""
  echo "--- shared segments (Beagle against ${IBD_PANEL#"${GENOME_DIR}"/}, then hap-ibd)"
  # shellcheck disable=SC2016  # $1 to $3 belong to the inner bash
  run_in --rw "$OUT" --cpus 2 --memory 4g "$BCFTOOLS_IMAGE" bash -euo pipefail -c '
      for c in $(bcftools index -s "$2/family.vcf.gz" | cut -f1); do
        case "$c" in chr[1-9]|chr1[0-9]|chr2[0-2]) ;; *) continue ;; esac
        [ -s "$1/panel/$c.vcf.gz" ] && [ -s "$1/maps/$c.map" ] || continue
        bcftools isec --no-version -n=2 -w1 -r "$c" "$2/family.vcf.gz" "$1/panel/$c.vcf.gz" \
          | bcftools annotate --no-version -x ID,INFO,^FORMAT/GT -Ou \
          | bcftools +setGT --no-version -Oz -o "$3/$c.in.vcf.gz" -- -t . -n . > /dev/null
        n=$(bcftools view -H "$3/$c.in.vcf.gz" | wc -l)
        if [ "$n" -ge 100 ]; then echo "$c" >> "$3/chroms.txt"; else rm -f "$3/$c.in.vcf.gz"; fi
        echo "$c: $n of the panel SNVs in the joint call"
      done
      touch "$3/chroms.txt"' _ "$P" "$OUT_C" "$C" || return 1
  chroms=$(tr '\n' ' ' < "${OUT}/ibd/chroms.txt")
  if [ -z "$chroms" ]; then
    echo "No autosome has 100 of the panel's SNVs in the joint call: no shared segments looked for."
  else
    # $5 is the -Xmx scripts/lib/jvm-heap.sh allows in the 8 GiB container.
    # shellcheck disable=SC2016  # $1 to $5 belong to the inner bash
    run_in --rw "$OUT" --cpus "$THREADS" --memory 8g "$BEAGLE_IMAGE" bash -euo pipefail -c '
        for c in $4; do
          beagle "$5" -XX:+ExitOnOutOfMemoryError gt="$2/$c.in.vcf.gz" chrom="$c" ref="$1/panel/$c.vcf.gz" map="$1/maps/$c.map" \
            out="$2/$c" impute=false seed=1 nthreads="$3" > "$2/$c.beagle.out" 2>&1 \
            || { rc=$?; tail -n 20 "$2/$c.beagle.out"; exit "$rc"; }
          mv -f "$2/$c.log" "$2/$c.beagle.log"
        done' _ "$P" "$C" "$THREADS" "$chroms" "$(jvm_xmx 8g)" || { echo "ERROR: Beagle failed (log above)" >&2; return 1; }
    # shellcheck disable=SC2016  # $1 to $5 belong to the inner bash
    run_in --rw "$OUT" --cpus "$THREADS" --memory 8g "$HAP_IBD_IMAGE" bash -euo pipefail -c '
        for c in $4; do
          hap-ibd "$5" -XX:+ExitOnOutOfMemoryError gt="$2/$c.vcf.gz" map="$1/maps/$c.map" out="$2/$c" nthreads="$3" > "$2/$c.hapibd.out" 2>&1 \
            || { rc=$?; tail -n 20 "$2/$c.hapibd.out"; exit "$rc"; }
        done' _ "$P" "$C" "$THREADS" "$chroms" "$(jvm_xmx 8g)" || { echo "ERROR: hap-ibd failed (log above)" >&2; return 1; }
  fi
  # A joint call this step did not make has no members.tsv, so no run to name.
  local members=()
  [ ! -e "${OUT}/members.tsv" ] || members=(--members "${OUT_C}/members.tsv")
  run_in --rw "$OUT" --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" \
    /pgp-bin/og family ibd --pedigree "${OUT_C}/pedigree.tsv" --chroms "${C}/chroms.txt" \
      --maps "${P}/maps" --phased "$C" --ibd "$C" --observed "$C" ${members[@]+"${members[@]}"} --out-dir "$OUT_C" || return 1
  wrote "${OUT}"/ibd/* "${OUT}"/ibd_{pairs,segments}.tsv "${OUT}/ibd_report.md" || return 1
  echo "Shared segments: ${OUT}/ibd_pairs.tsv, ${OUT}/ibd_segments.tsv"
}

echo "=== Step 38: family analysis ==="
echo "Pedigree: ${PEDIGREE}"
echo "Somalier sites: ${SITES}"
echo "Output: ${OUT}/"

# The shared segments alone read only the pedigree and the earlier joint call.
NEED=("$PEDIGREE")
[ "$IBD_ONLY" = true ] || NEED+=("$REF_FASTA" "${REF_FASTA}.fai" "$SITES")
for f in "${NEED[@]}"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    [ "$f" = "$SITES" ] && echo "  Install it with: ./scripts/setup.sh --sample-qc-data ${GENOME_DIR}" >&2
    exit 1
  fi
done
[ "$IBD_ONLY" = true ] || SITES_C=$(cpath "$SITES") || exit 1

# The step reads a copy of the pedigree, and the files in ${OUT} change only once
# the inputs are accepted (place_pedigree). A families file (a family column:
# assets/families.example.tsv) holds several families: og family plan checks the
# whole file and writes this family's rows. A pedigree without the column is read
# as it is.
PED_STAGE=$(mktemp -d "${GENOME_DIR}/.og-family.XXXXXX")
trap 'rm -rf "$PED_STAGE"; cleanup_input_validation' EXIT
# One run at a time writes the family's folder: steps 38 and 39 take the same lock, beside the folder and not in the results.
FAMILY_LOCK="${GENOME_DIR}/.og-family-lock.${FAMILY}"
CONTAINER_LOCK=$FAMILY_LOCK
lock_acquire "$FAMILY_LOCK"
NEW_OUT=""   # yes: this run made ${OUT}, which goes again when nothing came into it
trap 'rm -rf "$PED_STAGE"; cleanup_input_validation; [ -z "$NEW_OUT" ] || rmdir "$OUT" 2>/dev/null || true; lock_release "$FAMILY_LOCK"' EXIT
# bash runs these once the container it waits for has ended, so the lock stays while that container writes.
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM
PED_STAGE_C=$(cpath "$PED_STAGE") || exit 2
PED_INPUT="${PED_STAGE}/input.tsv" FAMILIES_COPY="" PED_FROM=$PEDIGREE
cp "$PEDIGREE" "$PED_INPUT"
PEDIGREE=$PED_INPUT PEDIGREE_C="${PED_STAGE_C}/input.tsv"
if awk -F'\t' '{ sub(/\r+$/, "") } /^[ \t]*$/ { next }
     { sub(/^#+/, ""); for (i = 1; i <= NF; i++) { f = tolower($i); gsub(/^[ \t]+|[ \t]+$/, "", f); if (f == "family") found = 1 }; exit }
     END { exit !found }' "$PEDIGREE"; then
  if [ -d "${OUT}/vcf" ] || [ -d "${OUT}/aligned" ]; then
    echo "ERROR: ${OUT} holds a sample's vcf/ or aligned/ folder; give the family a name of its own." >&2
    exit 2
  fi
  if ! run_in --rw "$PED_STAGE" --cpus 1 --memory 1g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" \
      /pgp-bin/og family plan --families "$PEDIGREE_C" --family "$FAMILY" --write-pedigree "${PED_STAGE_C}/selected" \
      > /dev/null; then
    echo "  (${PEDIGREE_C} is the step's copy of ${PED_FROM})" >&2
    exit 2
  fi
  FAMILIES_COPY=$PED_INPUT
  PEDIGREE="${PED_STAGE}/selected/${FAMILY}/pedigree.tsv" PEDIGREE_C="${PED_STAGE_C}/selected/${FAMILY}/pedigree.tsv"
fi
# Another pedigree.tsv or families.tsv there can be the user's own: place_copy keeps it in previous/.
place_pedigree() {
  if [ -n "$FAMILIES_COPY" ]; then
    place_copy "$FAMILIES_COPY" "${OUT}/families.tsv" || return 1
    echo "Family ${FAMILY} of ${PED_FROM}: its rows are ${OUT}/pedigree.tsv"
  fi
  place_copy "$PEDIGREE" "${OUT}/pedigree.tsv"
}

# The samples the pedigree names (its sample column; the first non-blank
# line is the header), and which of them have a gVCF here. Read as
# og family reads it: CRLF line ends, whitespace-only lines and spaces
# around a column name are allowed. og family prepare checks
# everything else.
mapfile -t NAMED < <(awk -F'\t' '
  { sub(/\r+$/, "") }
  /^[ \t]*$/ { next }
  !h { sub(/^#+/, ""); for (i = 1; i <= NF; i++) { f = tolower($i); gsub(/^[ \t]+|[ \t]+$/, "", f); if (f == "sample") c = i }; h = 1; next }
  /^#/ || !c { next }
  { s = $c; gsub(/^[ \t]+|[ \t]+$/, "", s); if (s != "") print s }' "$PEDIGREE")
MEMBERS=()
for s in ${NAMED[@]+"${NAMED[@]}"}; do
  validate_sample "$s"
  [ "$IBD_ONLY" = true ] && continue
  g="${GENOME_DIR}/${s}/vcf/${s}.g.vcf.gz"
  if [ -f "$g" ] && [ -f "${g}.tbi" ] && [ -s "${g}.pair.tsv" ]; then
    MEMBERS+=("$s")
  else
    echo "  ${s}: no gVCF with its index and pair provenance at ${g#"${GENOME_DIR}"/}; left out (run step 03 for it)"
  fi
done
for s in ${NAMED[@]+"${NAMED[@]}"}; do
  if [ "$s" = "$FAMILY" ]; then
    echo "ERROR: the family name '${FAMILY}' is also a sample of the pedigree; its folder would be the sample's." >&2
    echo "  Give the family another name." >&2
    exit 2
  fi
done
if [ -d "${OUT}/vcf" ] || [ -d "${OUT}/aligned" ]; then
  echo "ERROR: ${OUT} holds a sample's vcf/ or aligned/ folder; give the family a name of its own." >&2
  exit 2
fi
# The shared segments need the panel's phased SNVs and genetic maps.
ibd_panel_ok() { [ "$IBD_PANEL" != none ] && [ -s "${IBD_PANEL}/panel/DONE" ] && [ -d "${IBD_PANEL}/maps" ]; }
if [ "$IBD_ONLY" = true ]; then
  for f in "${OUT}/family.vcf.gz" "${OUT}/family.vcf.gz.tbi"; do
    [ -s "$f" ] || { echo "ERROR: FAMILY_IBD_ONLY=true reads ${f}, which an earlier run of this step writes; it is not there." >&2; exit 1; }
  done
  if ! ibd_panel_ok; then
    echo "ERROR: the shared segments need a phasing panel at ${IBD_PANEL} (panel/DONE and maps/)." >&2
    echo "  Install it with: ./scripts/setup.sh --ancestry-fine-panel ${GENOME_DIR}" >&2
    exit 1
  fi
  place_pedigree || exit 1
  # The check may write these again. One that was edited, or that no step is known to have written, is copied to
  # previous/ first, so a run that is stopped leaves the only copy of nothing in its own temporary folder.
  KEPT="" WRITTEN=()
  for f in relationships.tsv sex_check.tsv family_report.md; do
    if [ -f "${OUT}/${f}" ] && ! ours "${OUT}/${f}"; then
      [ -n "$KEPT" ] || KEPT=$(previous_dir "$OUT") || exit 1
      cp -p "${OUT}/${f}" "${KEPT}/${f}" || exit 1
    fi
  done
  rc=0
  joint_call_checked "$OUT" || rc=$?
  for f in relationships.tsv sex_check.tsv family_report.md; do
    # Still the same as its copy: the check did not write it, so it is not recorded as the step's.
    if [ -n "$KEPT" ] && cmp -s "${KEPT}/${f}" "${OUT}/${f}"; then rm -f "${KEPT}/${f}"; else WRITTEN+=("${OUT}/${f}"); fi
  done
  if [ -n "$KEPT" ] && ! rmdir "$KEPT" 2>/dev/null; then echo "NOTE: the check replaced files that this step had not written. They are in ${KEPT}/."; fi
  rmdir "${OUT}/previous" 2>/dev/null || true
  wrote ${WRITTEN[@]+"${WRITTEN[@]}"}
  [ "$rc" -ne 3 ] || family_results_aside "$OUT"
  [ "$rc" -eq 0 ] || exit 1
  rm -rf "$PED_STAGE"
  ibd_segments || exit 1
  own_aside_done
  echo ""
  echo "=== Step 38 complete (shared segments only) ==="
  echo "Shared segments: ${OUT}/ibd_report.md"
  exit 0
fi
if [ "${#MEMBERS[@]}" -lt 2 ]; then
  echo "ERROR: the pedigree names ${#MEMBERS[@]} sample(s) with a gVCF (${MEMBERS[*]:-none}); the family analysis" >&2
  echo "  needs two or more. Run steps 02 and 03 for the others first." >&2
  exit 1
fi
echo "Members: ${MEMBERS[*]}"

[ -d "$OUT" ] || NEW_OUT=yes
mkdir -p "$OUT"
GVCFS_C=()
for s in "${MEMBERS[@]}"; do
  callset="${GENOME_DIR}/${s}/vcf/${s}"
  prepare_variant_inputs "${callset}.vcf.gz" "${callset}.g.vcf.gz" required "$OUT"
  GVCFS_C+=("$(cpath "$CHECKED_GVCF")")
done
OG=(run_in --rw "$OUT" --cpus 2 --memory 4g -v "${PGP_ROOT}/bin:/pgp-bin:ro" -v "${PGP_ROOT}/assets/par_grch38.bed:/pgp/par_grch38.bed:ro"
    "$OG_IMAGE" /pgp-bin/og family)

# --- 1. The pedigree, and each gVCF's sample name --------------------------------------
GVCF_ARGS=()
for i in "${!MEMBERS[@]}"; do
  GVCF_ARGS+=(--gvcf "${MEMBERS[i]}=${GVCFS_C[i]}")
done
# family_plan.tsv: the same decision run-all.sh's plan makes, from the members' ClinVar hits and the panel
CLINVAR_HAVE=()
for s in ${NAMED[@]+"${NAMED[@]}"}; do [ ! -f "${GENOME_DIR}/${s}/clinvar/${s}_clinvar_hits.vcf" ] || CLINVAR_HAVE+=("$s"); done
# prepare writes into the run's own folder, so a pedigree it refuses changes nothing in ${OUT}.
# --run: this run's id, so a verdict of another run is never taken for this one's
mkdir "${PED_STAGE}/prepared"
run_in --rw "$PED_STAGE" --cpus 2 --memory 4g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" /pgp-bin/og family \
  prepare --run "$(date -u +%Y%m%dT%H%M%SZ)-$$-${RANDOM}" --pedigree "$PEDIGREE_C" --family "$FAMILY" "${GVCF_ARGS[@]}" \
  --have-clinvar ${CLINVAR_HAVE[@]+"${CLINVAR_HAVE[@]}"} --ibd-panel "$(ibd_panel_ok && echo yes || echo no)" --out-dir "${PED_STAGE_C}/prepared" \
  || { rc=$?; echo "  (${PEDIGREE_C} is the step's copy of ${PED_FROM})" >&2; exit "$rc"; }
# What an earlier run wrote is set aside, so a run that stops leaves none of it as
# its own. members.tsv, family.vcf.gz and somalier's tables belong to one run, and
# FAMILY_IBD_ONLY checks the call by the other two, so they move together. The
# couple screen stays: it reads each partner's own calls.
rm -rf "${OUT}/glnexus_db"
results_aside "${OUT}"/{somalier,ibd,family.bcf,family.bcf.tmp,members.tsv,family.ped,trios.ped} \
  "${OUT}"/{relationships,sex_check,de_novo,compound_het,trio_sites,ibd_pairs}.tsv "${OUT}"/{family,ibd}_report.md \
  "${OUT}"/family.{vcf.gz,vcf.gz.tbi,phased.vcf.gz,phased.vcf.gz.tbi} \
  "${OUT}"/*_inheritance.tsv.gz "${OUT}"/*_segments.{tsv,svg} "${OUT}"/*_dnapainter.csv \
  || { echo "ERROR: cannot move the earlier results of ${OUT} into its folder previous/" >&2; exit 1; }
place_pedigree || exit 1
for f in "${PED_STAGE}"/prepared/*; do
  [ -e "$f" ] || continue
  # run-all.sh writes family_plan.tsv too, so that one is replaced.
  if [ "${f##*/}" = family_plan.tsv ]; then mv -f "$f" "${OUT}/"; else put_new "$f" "${OUT}/${f##*/}"; fi
done
rm -rf "$PED_STAGE"

# --- 2. Joint call (GLnexus) --------------------------------------------------------------
echo ""
echo "--- joint call (GLnexus, ${GLNEXUS_PRESET})"
rm -rf "${OUT}/glnexus_db"
# --mem-gbytes sizes only GLnexus's RocksDB (block cache and bulk-load write
# buffers). Leave the rest for the allele and site tables. The quarter rule
# keeps the database budget at 8 GiB as the default container grows to 32 GiB.
run_in --rw "$OUT" --cpus "$THREADS" --memory "${GLNEXUS_MEM}g" "$GLNEXUS_IMAGE" \
  glnexus_cli --config "$GLNEXUS_PRESET" --dir "${OUT_C}/glnexus_db" --threads "$THREADS" \
    --mem-gbytes "$((GLNEXUS_MEM / 4 > 1 ? GLNEXUS_MEM / 4 : 1))" "${GVCFS_C[@]}" > "${OUT}/family.bcf.tmp"
rm -rf "${OUT}/glnexus_db"
mv -f "${OUT}/family.bcf.tmp" "${OUT}/family.bcf"
# The call gets its name only when it is whole, then its index: step 48 may be
# reading the call before. While family.bcf is here, step 48 does not read it.
NEW="${OUT}/family.new.vcf.gz"
input_validation_dirs+=("$NEW" "${NEW}.tbi")   # removed when the step ends early
run_in --rw "$OUT" --cpus 2 --memory 4g "$BCFTOOLS_IMAGE" bcftools view -Oz -o "${OUT_C}/family.new.vcf.gz" "${OUT_C}/family.bcf"
run_in --rw "$OUT" --cpus 2 --memory 4g "$BCFTOOLS_IMAGE" bcftools index -f -t "${OUT_C}/family.new.vcf.gz"
have_output "$NEW" || { echo "ERROR: no ${NEW}" >&2; exit 1; }
mv -f "$NEW" "${OUT}/family.vcf.gz"
mv -f "${NEW}.tbi" "${OUT}/family.vcf.gz.tbi"
rm -f "${OUT}/family.bcf"

# --- 3. Relationships (somalier) ----------------------------------------------------------
echo ""
echo "--- relationships (somalier)"
mkdir -p "${OUT}/somalier/extract" "${OUT}/somalier/gvcf"
EXTRACTED=()
for i in "${!MEMBERS[@]}"; do
  # Only reference blocks and records with the site's own two alleles reach
  # somalier: it reads the first two AD values of any record with <*> at a
  # site, and DeepVariant writes <*> on its calls of another ALT too
  # (scripts/lib/somalier-gvcf-sites.awk). No process substitutions: their
  # exit status is lost, so a truncated file would pass.
  SITE_GVCF="${OUT_C}/somalier/gvcf/${MEMBERS[i]}.g.vcf.gz"
  # shellcheck disable=SC2016  # $1 to $3 belong to the inner bash
  run_in --rw "$OUT" --cpus 2 --memory 2g \
    -v "${PGP_ROOT}/scripts/lib/somalier-gvcf-sites.awk:/somalier-gvcf-sites.awk:ro" \
    "$BCFTOOLS_IMAGE" bash -euo pipefail -c \
      'gzip -dcf "$1" > "$3.sites.vcf"; gzip -dc "$2" | awk -f /somalier-gvcf-sites.awk "$3.sites.vcf" - | bcftools view -Oz -o "$3"; bcftools index -f -t "$3"' \
      _ "$SITES_C" "${GVCFS_C[i]}" "$SITE_GVCF"
  run_in --rw "$OUT" --cpus 2 --memory 4g "$SOMALIER_IMAGE" \
    somalier extract -d "${OUT_C}/somalier/extract" --sites "$SITES_C" -f "$REF_FASTA_C" "$SITE_GVCF"
  EXTRACTED+=("${OUT_C}/somalier/extract/${MEMBERS[i]}.somalier")
done
run_in --rw "$OUT" --cpus 1 --memory 2g "$SOMALIER_IMAGE" \
  somalier relate --ped "${OUT_C}/family.ped" -o "${OUT_C}/somalier/family" "${EXTRACTED[@]}"
# extract/ goes only now: while it is there, FAMILY_IBD_ONLY takes the tables as not finished.
rm -rf "${OUT}/somalier/extract" "${OUT}/somalier/gvcf"
wrote "${OUT}"/somalier/* "${OUT}"/family.vcf.gz "${OUT}"/family.vcf.gz.tbi
rc=0
relationship_check "$OUT" || rc=$?
if [ "$rc" -ne 0 ]; then
  wrote "${OUT}"/{relationships,sex_check}.tsv "${OUT}/family_report.md"
  [ "$rc" -ne 1 ] || family_results_aside "$OUT"
  exit "$rc"
fi

# --- 4. Phasing by inheritance (WhatsHap), complete trios only -------------------------------
echo ""
echo "--- phasing by inheritance (WhatsHap)"
PHASED=()
if [ -s "${OUT}/trios.ped" ]; then
  run_in --rw "$OUT" --cpus 4 --memory 8g "$WHATSHAP_IMAGE" \
    whatshap phase --ped "${OUT_C}/trios.ped" --use-ped-samples -o "${OUT_C}/family.phased.vcf.gz" "${OUT_C}/family.vcf.gz"
  run_in --rw "$OUT" --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" \
    /pgp-bin/og vcf index -f "${OUT_C}/family.phased.vcf.gz"
  PHASED=(--phased "${OUT_C}/family.phased.vcf.gz")
else
  echo "No child has both parents sequenced: nothing to phase by inheritance."
fi

# --- 5. The report ------------------------------------------------------------------------
echo ""
echo "--- report"
CANDS=()
for s in "${MEMBERS[@]}"; do
  c="${GENOME_DIR}/${s}/clinical/${s}_clinical.vcf.gz"
  [ -f "$c" ] && CANDS+=(--candidates "${s}=/genome/${s}/clinical/${s}_clinical.vcf.gz")
done
"${OG[@]}" report --members "${OUT_C}/members.tsv" --relationships "${OUT_C}/relationships.tsv" \
  --vcf "${OUT_C}/family.vcf.gz" ${PHASED[@]+"${PHASED[@]}"} ${CANDS[@]+"${CANDS[@]}"} \
  --par-bed /pgp/par_grch38.bed --out-dir "$OUT_C"
wrote "${OUT}"/{relationships,sex_check,de_novo,compound_het,trio_sites}.tsv "${OUT}/family_report.md" \
  "${OUT}"/family.phased.vcf.gz{,.tbi} "${OUT}"/*_inheritance.tsv.gz "${OUT}"/*_segments.{tsv,svg} "${OUT}"/*_dnapainter.csv

# --- 6. Shared segments (Beagle, hap-ibd), with the phasing panel only ------------------------
if ibd_panel_ok; then
  require_image BEAGLE_IMAGE HAP_IBD_IMAGE
  ibd_segments || exit 1
else
  echo ""
  echo "Shared segments skipped: no phasing panel at ${IBD_PANEL} (install it with ./scripts/setup.sh --ancestry-fine-panel ${GENOME_DIR})."
fi
own_aside_done

echo ""
echo "=== Step 38 complete ==="
echo "Report: ${OUT}/family_report.md"
echo "Relationships: ${OUT}/relationships.tsv"
