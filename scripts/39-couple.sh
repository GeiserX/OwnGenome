#!/usr/bin/env bash
# Step 39: couple carrier screen for two partners (opt-in)
# Usage: ./scripts/39-couple.sh <family_name> [pedigree.tsv | families.tsv]
# Input: the pedigree of step 38 (assets/pedigree.example.tsv: sample, sex,
#        father, mother, partner, tab separated; default
#        $GENOME_DIR/<family_name>/pedigree.tsv), or a families file
#        (assets/families.example.tsv) holding the family <family_name>,
#        with partner pairs, one per sample, and for each partner step 06's ClinVar hits
#        ($GENOME_DIR/<sample>/clinvar/<sample>_clinvar_hits.vcf). Read when
#        they are there: step 06's cDNA read check of those hits
#        (<sample>/clinvar/<sample>_clinvar_cdna_check.tsv: a flagged hit is
#        kept, marked, and not modelled; without the table, or without a
#        clear row in it, a hit keeps only a conditional chance that says it
#        was not checked), Delly's calls (step 19, <sample>/delly/<sample>_sv.vcf.gz),
#        ExpansionHunter's (step 09, <sample>/expansion_hunter/<sample>_eh.vcf),
#        Parascopy's SMN1 table (step 35, <sample>/paralogs/<sample>_smn_copy_number.tsv),
#        step 35's interval table (<sample>/paralogs/<sample>_cn_intervals.tsv:
#        the carrier deletion alleles and a male partner's AZF regions), step
#        35's CYP21A2 table (<sample>/paralogs/<sample>_cyp21a2_psv.tsv: the 30 kb
#        chimeric deletion and pseudogene conversions) and
#        CNVpytor's calls, its cross-check (step 18, <sample>/cnvpytor/<sample>_cnvs.vcf.gz),
#        the sex the reads show, which checks the pedigree's before any X-linked
#        line (step 33, <sample>/qc/<sample>_sample_qc.tsv, else step 16,
#        <sample>/indexcov/indexcov-indexcov.ped),
#        GENCODE's exons (setup.sh: reference/gencode.v<release>.basic.exons.bed)
#        and AnnotSV's benign loss set (setup.sh --annotsv-data, with gnomAD-SV's
#        common deletions): a Delly deletion matching a common one is set aside.
#        Step 38 does not have to run first; when it has, its relationships.tsv
#        and members.tsv ($GENOME_DIR/<family_name>/) give the relatedness
#        somalier measured, and the report says what a related couple adds.
# Output: $GENOME_DIR/<family_name>/, the family's folder, for each couple A and B:
#   couple_A_B.tsv   one row per gene of assets/carrier_genes.tsv where either
#                    partner has a finding: shared (both carry a change in one
#                    recessive gene), x_linked, or one_partner, with the chance
#                    for a child and a plain explanation
#   couple_A_B.md    the same in words, what was not assessed, and the residual risk
# and $GENOME_DIR/<sample>/couple/<sample>_couple_carrier.tsv, the same table,
# for each partner's own reports (steps 24 and generate-report.sh).
#
# A screen, not a diagnosis: docs/39-couple.md says what it does not see. The
# rules are og couple screen's, the code the Nextflow COUPLE_CARRIER
# process (--pedigree with partners) runs too.
#
# Env: CARRIER_GENES  the carrier list (default assets/carrier_genes.tsv)
#      CARRIER_EXONS  exon BED (default the GENCODE exons setup.sh installs),
#                     inside GENOME_DIR; without it deletions are not used
#      CARRIER_BENIGN_SV  benign loss BED (default AnnotSV's,
#                     annotsv_annotations/.../BenignSV/GRCh38/benign_Loss_SV_GRCh38.sorted.bed),
#                     inside GENOME_DIR; without it common deletions are not
#                     filtered and the report says so
set -euo pipefail

FAMILY=${1:?Usage: $0 <family_name> [pedigree.tsv | families.tsv]}
PEDIGREE=${2:-}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# The planner and screen get writable mounts for their own folders only.
unset SAMPLE
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
# shellcheck source=lib/keep-user-files.sh
. "$(dirname "$0")/lib/keep-user-files.sh"
# The family name names its folder, so it follows the sample-name rule.
validate_sample "$FAMILY"
require_image OG_IMAGE
OUT="${GENOME_DIR}/${FAMILY}"
OUT_C="/genome/${FAMILY}"
PEDIGREE=${PEDIGREE:-${OUT}/pedigree.tsv}
GENES=${CARRIER_GENES:-${PGP_ROOT}/assets/carrier_genes.tsv}
EXONS=${CARRIER_EXONS:-${GENOME_DIR}/reference/gencode.v${GENCODE_RELEASE}.basic.exons.bed}
case "$EXONS" in /*) ;; *) EXONS="${GENOME_DIR}/${EXONS}" ;; esac
BENIGN=${CARRIER_BENIGN_SV:-${GENOME_DIR}/annotsv_annotations/Annotations_Human/SVincludedInFt/BenignSV/GRCh38/benign_Loss_SV_GRCh38.sorted.bed}
case "$BENIGN" in /*) ;; *) BENIGN="${GENOME_DIR}/${BENIGN}" ;; esac

echo "=== Step 39: couple carrier screen ==="
echo "Pedigree: ${PEDIGREE}"
echo "Carrier list: ${GENES}"
echo "Output: ${OUT}/"

for f in "$PEDIGREE" "$GENES"; do
  if [ ! -f "$f" ]; then
    echo "ERROR: File not found: ${f}" >&2
    exit 1
  fi
done
if [ -d "${OUT}/vcf" ] || [ -d "${OUT}/aligned" ]; then
  echo "ERROR: ${OUT} holds a sample's vcf/ or aligned/ folder; give the family a name of its own." >&2
  exit 2
fi

# Validate a snapshot of either input format before replacing results. For a
# families file, the planner also extracts the selected family's pedigree.
PED_STAGE=$(mktemp -d "${GENOME_DIR}/.og-couple.XXXXXX")
trap 'rm -rf "$PED_STAGE"' EXIT
# One run at a time writes the family's folder: step 38 takes the same lock.
FAMILY_LOCK="${GENOME_DIR}/.og-family-lock.${FAMILY}"
CONTAINER_LOCK=$FAMILY_LOCK
lock_acquire "$FAMILY_LOCK"
trap 'rm -rf "$PED_STAGE"; lock_release "$FAMILY_LOCK"' EXIT
# bash runs these once the container it waits for has ended, so the lock stays while that container writes.
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM
PED_STAGE_C=$(cpath "$PED_STAGE") || exit 2
PED_INPUT="${PED_STAGE}/input.tsv"
cp -f "$PEDIGREE" "$PED_INPUT"
PLAN_ARGS=(--which)
SCREEN_PEDIGREE=$PED_INPUT
FAMILIES_COPY=""
if awk -F'\t' '{ sub(/\r+$/, "") } /^[ \t]*$/ { next }
     { sub(/^#+/, ""); for (i = 1; i <= NF; i++) { f = tolower($i); gsub(/^[ \t]+|[ \t]+$/, "", f); if (f == "family") found = 1 }; exit }
     END { exit !found }' "$PED_INPUT"; then
  PLAN_ARGS=(--write-pedigree "${PED_STAGE_C}/selected")
  SCREEN_PEDIGREE="${PED_STAGE}/selected/${FAMILY}/pedigree.tsv"
  FAMILIES_COPY=$PED_INPUT
fi
run_in --rw "$PED_STAGE" --cpus 1 --memory 1g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" \
    /pgp-bin/og family plan --families "${PED_STAGE_C}/input.tsv" --family "$FAMILY" "${PLAN_ARGS[@]}" > /dev/null || {
  rc=$?
  printf 'ERROR: Step 39 could not validate %s (exit %s). See the error above.\n' "$PEDIGREE" "$rc" >&2
  exit 2
}

# The samples the pedigree names, read as step 38 reads them (CRLF line ends,
# whitespace-only lines and spaces around a column name are allowed).
mapfile -t NAMED < <(awk -F'\t' '
  { sub(/\r+$/, "") }
  /^[ \t]*$/ { next }
  !h { sub(/^#+/, ""); for (i = 1; i <= NF; i++) { f = tolower($i); gsub(/^[ \t]+|[ \t]+$/, "", f); if (f == "sample") c = i }; h = 1; next }
  /^#/ || !c { next }
  { s = $c; gsub(/^[ \t]+|[ \t]+$/, "", s); if (s != "") print s }' "$SCREEN_PEDIGREE")
# mtime FILE: its modification time in seconds (GNU stat, else BSD stat).
mtime() { stat -c '%Y' "$1" 2>/dev/null || stat -f '%m' "$1" 2>/dev/null; }
ARGS=()
for s in ${NAMED[@]+"${NAMED[@]}"}; do
  validate_sample "$s"
  if [ "$s" = "$FAMILY" ]; then
    echo "ERROR: the family name '${FAMILY}' is also a sample of the pedigree; its folder would be the sample's." >&2
    exit 2
  fi
  [ -d "${GENOME_DIR}/${s}" ] || continue
  other_hits=false
  if hits_of_other_calls "$s" "${GENOME_DIR}/${s}/clinvar/${s}_clinvar_hits.vcf"; then
    other_hits=true
    echo "WARNING: ${s}: the ClinVar hits were made from other calls than those in ${s}'s folder now, and are left out. Run step 06 for ${s} again." >&2
  fi
  for kind in "clinvar:06:clinvar/${s}_clinvar_hits.vcf" "cdna:06:clinvar/${s}_clinvar_cdna_check.tsv" \
              "delly:19:delly/${s}_sv.vcf.gz" \
              "eh:09:expansion_hunter/${s}_eh.vcf" "smn:35:paralogs/${s}_smn_copy_number.tsv" \
              "cn-intervals:35:paralogs/${s}_cn_intervals.tsv" "cyp21a2:35:paralogs/${s}_cyp21a2_psv.tsv" \
              "cnvpytor:18:cnvpytor/${s}_cnvs.vcf.gz" "smn1-marker:35:paralogs/${s}_smn1_marker.tsv" \
              "sample-qc:33:qc/${s}_sample_qc.tsv" "sex-check:16:indexcov/indexcov-indexcov.ped"; do
    IFS=: read -r k step rel <<< "$kind"
    if $other_hits && [ "$step" = 06 ]; then continue; fi
    if [ -f "${GENOME_DIR}/${s}/${rel}" ]; then
      ARGS+=("--${k}" "${s}=/genome/${s}/${rel}")
      echo "  ${s}: ${rel} (step ${step})"
    fi
  done
  # Step 06 writes the cDNA read check after the hits, so an older check can be
  # another run's. The hour allows for a copy that sets new times (cp -r, a
  # restore), where the order of the two files means nothing.
  hits="${GENOME_DIR}/${s}/clinvar/${s}_clinvar_hits.vcf" check="${GENOME_DIR}/${s}/clinvar/${s}_clinvar_cdna_check.tsv"
  if [ -f "$hits" ] && [ -f "$check" ] && hits_time=$(mtime "$hits") && check_time=$(mtime "$check") \
    && [ $((hits_time - check_time)) -gt 3600 ]; then
    echo "WARNING: ${s}: the cDNA read check is older than the ClinVar hits, so it may be from another run. Run step 06 again to check these hits." >&2
  fi
done
if [ -f "$EXONS" ]; then
  EXONS_C=$(cpath "$EXONS") || exit 1
  ARGS+=(--exons "$EXONS_C")
  echo "Exons: ${EXONS}"
else
  echo "No exon list at ${EXONS}: deletions are not used (./scripts/setup.sh installs it)."
fi
if [ -f "$BENIGN" ]; then
  BENIGN_C=$(cpath "$BENIGN") || exit 1
  ARGS+=(--benign-sv "$BENIGN_C")
  echo "Common deletions: ${BENIGN}"
else
  echo "No benign SV set at ${BENIGN}: common deletions are not filtered (./scripts/setup.sh --annotsv-data installs it)."
fi

mkdir -p "$OUT"
# og reads the check of step 38 there, and the report says when there is none that passed.
ARGS+=(--family-dir "$OUT_C")
if [ -f "${OUT}/relationships.tsv" ]; then
  echo "Relatedness: ${OUT}/relationships.tsv (step 38)"
else
  echo "No relationships.tsv in ${OUT}: the partners' relatedness is not measured (run step 38 first)."
fi

# partners_of TABLE: the two people of its rows, with a tab between them; nothing
# when it has no row. Fails with 1 for a file that is no couple's table, and
# with 2 for one whose rows are not all of the same two people.
partners_of() {
  awk -F'\t' '
    { sub(/\r+$/, "") }
    NR == 1 { sub(/^#+/, ""); for (i = 1; i <= NF; i++) { if ($i == "partner_a") a = i; if ($i == "partner_b") b = i }
              if (!a || !b) exit; next }
    /^[ \t]*$/ || /^#/ { next }
    { who = $a "\t" $b; if ($a == "" || $b == "" || (said != "" && who != said)) mixed = 1; said = who }
    END { if (!(a && b)) exit 1; if (mixed) exit 2; if (said != "") print said }' "$1"
}
# there FILE: set_previous_aside would move FILE. That is so for a link that leads nowhere too.
there() { [ -e "$1" ] || [ -L "$1" ]; }
# couples_of BASE: the couple that BASE.tsv or BASE.md is the report of, in the
# form of partners_of. A name with a `_` can be read in more than one way; then
# the rows of the table or the heading of the report decide. Fails when the two
# files, or the rows, are not of one couple of that name, and for such a name
# also when a file that is there cannot be read or does not say whose it is, or
# when a table without a row has no report.
couples_of() {
  local base=$1 pair=${1##*/couple_} list="" said="" heading="" rc=0 ways=0 i
  for ((i = 1; i < ${#pair} - 1; i++)); do
    if [ "${pair:i:1}" = _ ]; then list+="${pair:0:i}"$'\t'"${pair:i+1}"$'\n'; ways=$((ways + 1)); fi
  done
  # No couple has a file of such a name.
  [ -n "$list" ] || return 0
  for i in tsv md; do
    if [ "$ways" -gt 1 ] && there "${base}.${i}" && [ ! -f "${base}.${i}" ]; then return 1; fi
  done
  if [ -f "${base}.tsv" ]; then
    said=$(partners_of "${base}.tsv") || rc=$?
    [ "$rc" -lt 2 ] || return 1
    [ "$rc" -eq 0 ] || [ "$ways" -eq 1 ] || return 1
  fi
  if [ -f "${base}.md" ]; then
    heading=$(sed -n $'1s/^# Couple carrier screen: \\([^ ]*\\) and \\([^ ]*\\)$/\\1\t\\2/p' "${base}.md") || return 1
    [ -n "$heading" ] || [ "$ways" -eq 1 ] || return 1
    [ -z "$said" ] || [ -z "$heading" ] || [ "$said" = "$heading" ] || return 1
  fi
  said=${said:-$heading}
  if [ -n "$said" ]; then
    grep -qxF -- "$said" <<< "$list" || return 1
    list="${said}"$'\n'
  elif [ "$ways" -gt 1 ]; then
    return 1
  fi
  printf '%s' "$list"
}
# Two people who left the pedigree keep no copy of the couple report that goes
# below. Nothing goes while it is not known whose a copy is: the report's name
# is then the last word that this couple was in the family.
COPIES=()
for base in "${OUT}"/couple_*.tsv "${OUT}"/couple_*.md; do
  there "$base" || continue
  case "$base" in *.md) ! there "${base%.md}.tsv" || continue ;; esac
  base=${base%.*}
  couples=$(couples_of "$base") || {
    echo "ERROR: step 39 cannot tell whose couple screen ${base##*/} is, so it moved nothing. Move its files out of the family's folder, and its copies out of the folders of the people it names, then run step 39 again." >&2
    exit 1
  }
  while IFS=$'\t' read -r a b; do
    for s in ${a:+"$a" "$b"}; do
      copy="${GENOME_DIR}/${s}/couple/${s}_couple_carrier.tsv"
      # A person of this pedigree loses the copy below in any case.
      case " ${NAMED[*]-} " in *" ${s} "*) continue ;; esac
      there "$copy" || continue
      if cmp -s "${base}.tsv" "$copy"; then COPIES+=("$copy"); continue; fi
      for t in "${GENOME_DIR}"/*/"${base##*/}.tsv"; do
        # The same couple in another family's folder.
        if [ "$t" != "${base}.tsv" ] && cmp -s "$t" "$copy"; then continue 2; fi
      done
      who=$(partners_of "$copy") || who="?"
      # A table without a row is this couple's when the report names just one.
      if [ -z "$who" ] && [ "$couples" = "${a}"$'\t'"${b}" ]; then who=$couples; fi
      case "$who" in
        "${a}"$'\t'"${b}" | "${b}"$'\t'"${a}") COPIES+=("$copy") ;;
        "" | "?")
          echo "ERROR: step 39 cannot tell whose couple screen ${copy} is, so it moved nothing. Move that file out of the sample's folder, then run step 39 again." >&2
          exit 1 ;;
      esac
    done
  done <<< "$couples"
done

if [ -n "$FAMILIES_COPY" ]; then
  place_copy "$FAMILIES_COPY" "${OUT}/families.tsv"
  echo "Family ${FAMILY} of ${PEDIGREE}: its rows are ${OUT}/pedigree.tsv"
fi
place_copy "$SCREEN_PEDIGREE" "${OUT}/pedigree.tsv"
for copy in ${COPIES[@]+"${COPIES[@]}"}; do results_aside "$copy"; done
results_aside "${OUT}"/couple_*.tsv "${OUT}"/couple_*.md "${OUT}"/*_couple_carrier.tsv
# and each named sample's copy, so a failed screen or a sample no longer
# paired leaves no stale table for its own reports to read.
for s in ${NAMED[@]+"${NAMED[@]}"}; do results_aside "${GENOME_DIR}/${s}/couple/${s}_couple_carrier.tsv"; done
run_in --rw "$OUT" --cpus 1 --memory 2g -v "${PGP_ROOT}/bin:/pgp-bin:ro" \
  -v "${PGP_ROOT}/assets/par_grch38.bed:/pgp/par_grch38.bed:ro" -v "${GENES}:/pgp/carrier_genes.tsv:ro" \
  "$OG_IMAGE" /pgp-bin/og couple screen --pedigree "${OUT_C}/pedigree.tsv" \
    --genes /pgp/carrier_genes.tsv --par-bed /pgp/par_grch38.bed ${ARGS[@]+"${ARGS[@]}"} --out-dir "$OUT_C"

# Each partner's copy, where its own reports read it.
for t in "${OUT}"/*_couple_carrier.tsv; do
  [ -f "$t" ] || continue
  s=$(basename "$t" _couple_carrier.tsv)
  mkdir -p "${GENOME_DIR}/${s}/couple"
  put_new "$t" "${GENOME_DIR}/${s}/couple/${s}_couple_carrier.tsv"
done
wrote "${OUT}"/couple_*.tsv "${OUT}"/couple_*.md
own_aside_done

echo ""
echo "=== Step 39 complete ==="
for m in "${OUT}"/couple_*.md; do echo "Report: ${m}"; done
