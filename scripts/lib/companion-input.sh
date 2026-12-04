# shellcheck shell=bash
# common.sh supplies the image, reference and repo path. Callers read CHECKED_VCF.
# shellcheck disable=SC2034,SC2154
# Bash adapters for input-validation.sh. Source after lib/common.sh.

input_validation_dirs=()
cleanup_input_validation() {
  local dir
  for dir in ${input_validation_dirs[@]+"${input_validation_dirs[@]}"}; do
    rm -rf -- "$dir"
  done
}

# Prepare the supplied VCF and, when recorded, its indexed companion.
# The caller installs cleanup_input_validation in its EXIT trap.
# The fourth argument optionally gives a writable workspace parent.
# Keep CHECKED_VCF and CHECKED_GVCF available until the step's EXIT trap.
prepare_variant_inputs() {
  local vcf=$1 gvcf=${2:-} mode=${3:-optional}
  local proof work work_abs validator=/pgp-input-validation.sh vcf_c gvcf_c dir_c source
  local -a scratch_mount
  CHECKED_VCF=$vcf
  CHECKED_GVCF=
  work=$(mktemp -d "${4:-${vcf%/*}}/.input-check.XXXXXX") || return
  input_validation_dirs+=("$work")
  CHECKED_INPUT_DIR=$work
  if dir_c=$(cpath "$work" 2>/dev/null); then
    scratch_mount=(--rw "$work")
  else
    work_abs=$(cd "$work" && pwd) || return
    dir_c=/pgp-input-check
    scratch_mount=(-v "${work_abs}:${dir_c}")
  fi
  CHECKED_INPUT_CONTAINER=$dir_c
  vcf_c=$(cpath "$vcf") || return
  local -a checker=(run_in "${scratch_mount[@]}" -v "${PGP_ROOT}/scripts/lib/input-validation.sh:$validator:ro"
                    "$BCFTOOLS_IMAGE" bash "$validator")
  if [ "${COMPANION_GVCF:-}" != none ] && [ -n "$gvcf" ] && [ -f "$gvcf" ]; then
    proof="${gvcf}.pair.tsv"
    if [ ! -f "${gvcf}.tbi" ]; then
      printf 'WARNING: ignoring companion %s because its index is missing. Step 03 writes the gVCF and its index.\n' "$gvcf" >&2
    elif [ ! -s "$proof" ]; then
      printf 'WARNING: ignoring companion %s because it has no pair provenance. Rerun step 03 or record a verified pair (docs/nextflow.md).\n' "$gvcf" >&2
    else
      # Keep the checked files even if a caller publishes a new pair at
      # the original paths while this step runs.
      mkdir "$work/raw" || return
      for source in "$vcf" "${vcf}.tbi" "$gvcf" "${gvcf}.tbi"; do
        ln -L "$source" "$work/raw/${source##*/}" 2>/dev/null ||
          cp -p "$source" "$work/raw/${source##*/}" || return
      done
      CHECKED_VCF="$work/raw/${vcf##*/}"
      CHECKED_GVCF="$work/raw/${gvcf##*/}"
      vcf_c="$dir_c/raw/${vcf##*/}"
      gvcf_c="$dir_c/raw/${gvcf##*/}"
      "${checker[@]}" check-pair "${REF_FASTA_C}.fai" "$(cpath "$proof")" \
        "$vcf_c" "${vcf_c}.tbi" "$gvcf_c" "${gvcf_c}.tbi" || return
      "${checker[@]}" normalize "$gvcf_c" "${REF_FASTA_C}.fai" gVCF "${dir_c}/${gvcf##*/}" tbi || return
      if [ -f "$work/${gvcf##*/}" ]; then CHECKED_GVCF="$work/${gvcf##*/}"; fi
    fi
  fi
  if [ "$mode" = required ] && [ -z "$CHECKED_GVCF" ]; then
    printf 'ERROR: a validated companion gVCF and index are required for %s. Step 03 writes the gVCF and its index, or record a verified pair (docs/nextflow.md).\n' "$vcf" >&2
    return 1
  fi
  "${checker[@]}" normalize "$vcf_c" "${REF_FASTA_C}.fai" VCF "${dir_c}/${vcf##*/}" tbi || return
  if [ -f "$work/${vcf##*/}" ]; then CHECKED_VCF="$work/${vcf##*/}"; fi
}
