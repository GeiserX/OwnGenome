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

variant_input_index() {
  local file=$1 kind
  for kind in tbi csi; do
    if [ -f "$file.$kind" ]; then
      printf '%s\n' "$file.$kind"
      return
    fi
  done
  return 1
}

# Select a companion gVCF only when it meets the prerequisites required by
# prepare_variant_inputs: COMPANION_GVCF != none, gVCF file present, index
# (.tbi or .csi) present, and non-empty .pair.tsv provenance present.
# Sets SELECTED_GVCF, SELECTED_GVCF_INDEX, and SELECTED_GVCF_PAIR on success.
# Pass "warn" as the second argument to log why a present gVCF was ignored.
select_companion_gvcf() {
  local gvcf=${1:-} warn=${2:-} index proof
  SELECTED_GVCF=
  SELECTED_GVCF_INDEX=
  SELECTED_GVCF_PAIR=
  if [ "${COMPANION_GVCF:-}" = none ] || [ -z "$gvcf" ] || [ ! -f "$gvcf" ]; then
    return 1
  fi
  proof="${gvcf}.pair.tsv"
  if ! index=$(variant_input_index "$gvcf"); then
    if [ "$warn" = warn ]; then
      printf 'WARNING: ignoring companion %s because its index is missing. Step 03 writes the gVCF and its index.\n' "$gvcf" >&2
    fi
    return 1
  fi
  if [ ! -s "$proof" ]; then
    if [ "$warn" = warn ]; then
      printf 'WARNING: ignoring companion %s because it has no pair provenance. Rerun step 03 or record a verified pair (docs/nextflow.md).\n' "$gvcf" >&2
    fi
    return 1
  fi
  SELECTED_GVCF=$gvcf
  SELECTED_GVCF_INDEX=$index
  SELECTED_GVCF_PAIR=$proof
  return 0
}

stage_variant_input() {
  local source=$1 destination=$2
  if [ -e "$destination" ] || [ -L "$destination" ]; then
    printf 'ERROR: staging destination already exists: %s\n' "$destination" >&2
    return 1
  fi
  ln -L "$source" "$destination" 2>/dev/null || cp -p -n "$source" "$destination"
}

# canonical_vcf INPUT DIR DIR_C KIND RUN_IN_OPTION...: write a bgzip copy of
# the VCF INPUT into DIR (container path DIR_C), with a KIND index built from
# its own bytes, and point CHECKED_VCF at it. Any index beside INPUT is never
# read: bcftools reads a link or copy of INPUT alone in a folder of its own,
# since htslib adds the contigs of an index beside the file it reads to the
# header. bcftools reads plain text, plain gzip, bgzip and BCF, and stops on
# a truncated or corrupt file.
canonical_vcf() {
  local input=$1 dir=$2 dir_c=$3 kind=$4 name=${1##*/} source=${1##*/} rc=0
  shift 4
  case "$name" in
    *.vcf.gz) ;;
    *) name="${name%.*}.vcf.gz" ;;
  esac
  mkdir -p "$dir/source" || return
  stage_variant_input "$input" "$dir/source/$source" || return
  run_in "$@" "$BCFTOOLS_IMAGE" bcftools view --no-version -Oz -o "$dir_c/$name" "--write-index=$kind" "$dir_c/source/$source" || rc=$?
  rm -rf "$dir/source"
  if [ "$rc" -ne 0 ]; then
    printf 'ERROR: could not read %s to build a private indexed copy. It may be truncated or corrupt.\n' "$input" >&2
    return 1
  fi
  CHECKED_VCF="$dir/$name"
}

# Steps that read one input directly must keep its original chromosome
# names and must not select a companion. Their workspace is under GENOME_DIR.
# A VCF without an index is read as supplied. An index beside it is never
# read: the step reads a private copy indexed from its own bytes.
prepare_region_vcf() {
  local input=$1 parent=$2 index work
  cpath "$input" > /dev/null || return
  CHECKED_VCF=$input
  if index=$(variant_input_index "$input"); then
    work=$(mktemp -d "$parent/.input-check.XXXXXX") || return
    input_validation_dirs+=("$work")
    canonical_vcf "$input" "$work" "$(cpath "$work")" "${index##*.}" --rw "$work" || return
  fi
  own_names_copy "$CHECKED_VCF" "$parent"
}

# own_names_copy VCF PARENT: point CHECKED_VCF at VCF, or, when it carries
# PGP_ names of its own (own_filter in input-validation.sh), at a private
# indexed copy below PARENT without them. For a step that reads the user's VCF
# and does not go through prepare_variant_inputs.
own_names_copy() {
  local input=$1 parent=$2 index kind=tbi work name=${1##*/}
  CHECKED_VCF=$input
  if index=$(variant_input_index "$input"); then kind=${index##*.}; fi
  work=$(mktemp -d "$parent/.input-check.XXXXXX") || return
  input_validation_dirs+=("$work")
  run_in --rw "$work" --cpus 2 --memory 2g -v "${PGP_ROOT}/scripts/lib/input-validation.sh:/pgp-input-validation.sh:ro" \
    "$BCFTOOLS_IMAGE" bash /pgp-input-validation.sh own-names "$(cpath "$input")" "$(cpath "$work")/$name" "$kind" || return
  if [ -f "$work/$name" ]; then CHECKED_VCF="$work/$name"; fi
}

# own_vcf_index FILE RUN_IN_OPTION...: og builds the index of FILE, a private
# copy, and the marker beside it that lets og read through that index
# (og vcf index --own, rust/crates/og-io/src/owned_index.rs). og reads no other
# index. Returns non-zero when FILE cannot be indexed; og then reads it whole.
own_vcf_index() {
  local file=$1
  shift
  run_in "$@" -v "${PGP_ROOT}/bin:/pgp-bin:ro" --cpus 2 --memory 1g "$OG_IMAGE" \
    /pgp-bin/og vcf index --own "$file" 2>/dev/null
}

# Prepare the supplied VCF and, when recorded, its indexed companion.
# The fourth argument is a writable workspace parent. The fifth can name
# a reference index outside GENOME_DIR for a read-only lookup.
# The caller retains the checked paths until its EXIT trap cleans them.
prepare_variant_inputs() {
  local vcf=$1 gvcf=${2:-} mode=${3:-optional} ref_index=${5:-}
  local proof work work_abs validator=/pgp-input-validation.sh vcf_c gvcf_c dir_c
  local vcf_index gvcf_index vcf_raw gvcf_raw vcf_index_kind=tbi ref_index_c="${REF_FASTA_C}.fai"
  local -a scratch_mount ref_mount=()
  CHECKED_VCF=$vcf
  CHECKED_GVCF=
  CHECKED_INPUT_DIR=
  CHECKED_INPUT_CONTAINER=
  if vcf_index=$(variant_input_index "$vcf"); then vcf_index_kind=${vcf_index##*.}; fi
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
  if [ -n "$ref_index" ]; then
    if [ ! -f "$ref_index" ]; then
      if [ "$mode" != lookup ]; then
        printf 'ERROR: reference index not found: %s\n' "$ref_index" >&2
        return 1
      fi
      ref_index_c=
    elif ! ref_index_c=$(cpath "$ref_index" 2>/dev/null); then
      ref_index_c=/pgp-reference.fai
      ref_mount=(-v "$ref_index:$ref_index_c:ro")
    fi
  fi
  vcf_c=$(cpath "$vcf") || return
  mkdir -p "$work/normalized/vcf" "$work/normalized/gvcf" || return
  local -a checker=(run_in "${scratch_mount[@]}" "${ref_mount[@]+"${ref_mount[@]}"}"
                    -v "${PGP_ROOT}/scripts/lib/input-validation.sh:$validator:ro"
                    "$BCFTOOLS_IMAGE" bash "$validator")
  # Lookup can stream a variants-only VCF. A companion still requires
  # provenance for both indexed inputs.
  if [ "$mode" = lookup ] && [ -z "$vcf_index" ]; then
    "${checker[@]}" own-names "$vcf_c" "$dir_c/normalized/vcf/${vcf##*/}" tbi || return
    if [ -f "$work/normalized/vcf/${vcf##*/}" ]; then CHECKED_VCF="$work/normalized/vcf/${vcf##*/}"; fi
    return 0
  fi
  if select_companion_gvcf "$gvcf" warn; then
    gvcf_index=$SELECTED_GVCF_INDEX
    proof=$SELECTED_GVCF_PAIR
    if [ -z "$vcf_index" ]; then
      printf 'ERROR: companion validation requires the index for %s.\n' "$vcf" >&2
      return 1
    fi
    if [ -z "$ref_index_c" ]; then
      printf 'ERROR: reference index not found: %s\n' "$ref_index" >&2
      return 1
    fi
    # Stage each pair in a private directory, even when the input names
    # match. Pin the source files until this step has finished reading.
    vcf_raw="$work/raw/vcf"
    gvcf_raw="$work/raw/gvcf"
    mkdir -p "$vcf_raw" "$gvcf_raw" "$work/supplied/vcf" "$work/supplied/gvcf" || return
    stage_variant_input "$vcf" "$vcf_raw/${vcf##*/}" || return
    stage_variant_input "$vcf_index" "$work/supplied/vcf/${vcf_index##*/}" || return
    stage_variant_input "$gvcf" "$gvcf_raw/${gvcf##*/}" || return
    stage_variant_input "$gvcf_index" "$work/supplied/gvcf/${gvcf_index##*/}" || return
    CHECKED_VCF="$vcf_raw/${vcf##*/}"
    CHECKED_GVCF="$gvcf_raw/${gvcf##*/}"
    vcf_c="$dir_c/raw/vcf/${vcf##*/}"
    gvcf_c="$dir_c/raw/gvcf/${gvcf##*/}"
    # The pair record binds the supplied indexes, even if they were already
    # stale when recorded. Only fresh indexes belong beside the staged data.
    run_in "${scratch_mount[@]}" "$BCFTOOLS_IMAGE" bcftools index "--$vcf_index_kind" "$vcf_c" || return
    run_in "${scratch_mount[@]}" "$BCFTOOLS_IMAGE" bcftools index "--${gvcf_index##*.}" "$gvcf_c" || return
    "${checker[@]}" check-pair "$ref_index_c" "$(cpath "$proof")" \
      "$vcf_c" "$dir_c/supplied/vcf/${vcf_index##*/}" "$gvcf_c" "$dir_c/supplied/gvcf/${gvcf_index##*/}" || return
    "${checker[@]}" normalize "$gvcf_c" "$ref_index_c" gVCF "$dir_c/normalized/gvcf/${gvcf##*/}" "${gvcf_index##*.}" || return
    if [ -f "$work/normalized/gvcf/${gvcf##*/}" ]; then CHECKED_GVCF="$work/normalized/gvcf/${gvcf##*/}"; fi
  fi
  if [ "$mode" = required ] && [ -z "$CHECKED_GVCF" ]; then
    printf 'ERROR: a validated companion gVCF and index are required for %s. Step 03 writes the gVCF and its index, or record a verified pair (docs/nextflow.md).\n' "$vcf" >&2
    return 1
  fi
  # An unpaired VCF can have a valid but incomplete index. Never read it:
  # every reader below uses a private copy and an index built from its bytes.
  if [ -z "$CHECKED_GVCF" ] && [ -n "$vcf_index" ]; then
    mkdir -p "$work/raw/vcf" || return
    canonical_vcf "$vcf" "$work/raw/vcf" "$dir_c/raw/vcf" "$vcf_index_kind" "${scratch_mount[@]}" || return
    vcf_c="$dir_c/raw/vcf/${CHECKED_VCF##*/}"
  fi
  if [ -z "$ref_index_c" ]; then
    # A standalone lookup needs chromosome names and lengths for intake.
    # Only an actual reference index can be used to check a companion.
    awk -F '\t' -v OFS='\t' '$1 ~ /^chr/ {print $1, $3}' \
      "${PGP_ROOT}/assets/ownhealth/grch38_refget.tsv" > "$work/grch38.fai" || return
    ref_index_c="$dir_c/grch38.fai"
  fi
  # normalize lists contigs from the index beside the file it is given, so
  # it only gets files indexed from their own bytes: the staged pair or the
  # private copy (tests/test_poisoned_index_routes.sh checks this).
  "${checker[@]}" normalize "$vcf_c" "$ref_index_c" VCF "$dir_c/normalized/vcf/${vcf##*/}" "$vcf_index_kind" || return
  if [ -f "$work/normalized/vcf/${vcf##*/}" ]; then CHECKED_VCF="$work/normalized/vcf/${vcf##*/}"; fi
}
