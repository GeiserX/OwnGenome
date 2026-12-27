#!/usr/bin/env bash
# Steps 23 and 31. An explicit source is a contract. Interactive runs
# without one still protect a fresh step 13 from older derived files.
select_clinical_input() {
  : "${VEP_VCF:?}" "${VEP_VCF_GZ:?}" "${ANNOTATED_VCF:?}"
  local scores=$1 vep_src=''
  case "${OG_CLINICAL_INPUT:-auto}" in
    annotated) INPUT=$ANNOTATED_VCF ;;
    vep)
      # Explicit fixtures take precedence regardless of timestamps. Step 13
      # leaves only gzip. An empty plain file is still an input error.
      INPUT=$VEP_VCF
      if [[ ! -e $VEP_VCF && ! -L $VEP_VCF ]]; then
        INPUT=$VEP_VCF_GZ
      fi ;;
    auto)
      if [[ -s $VEP_VCF && ( ! -s $VEP_VCF_GZ || $VEP_VCF -nt $VEP_VCF_GZ ) ]]; then
        vep_src=$VEP_VCF
      elif [[ -s $VEP_VCF_GZ ]]; then
        vep_src=$VEP_VCF_GZ
      fi
      if [[ -s $ANNOTATED_VCF ]] && { [[ -z $vep_src ]] || same_calls "$vep_src" "$ANNOTATED_VCF"; }; then
        INPUT=$ANNOTATED_VCF
        [[ -n $vep_src ]] || echo "NOTE: the VEP output of step 13 is not there, so ${ANNOTATED_VCF} was not checked against it."
      elif [[ -n $vep_src ]]; then
        INPUT=$vep_src
        if [[ -f $ANNOTATED_VCF ]]; then
          echo "NOTICE: ${ANNOTATED_VCF} does not hold the calls of ${vep_src}; ignoring it. Run step 30 again for the score ${scores}."
        fi
      else
        echo "ERROR: No annotated VCF found. Run step 13 (VEP) first."
        echo "  Expected: ${ANNOTATED_VCF} or ${VEP_VCF_GZ} or ${VEP_VCF}"
        return 1
      fi
      return 0 ;;
    *) echo 'ERROR: OG_CLINICAL_INPUT must be annotated, vep or auto.' >&2; return 1 ;;
  esac
  if [[ ! -f $INPUT || ! -s $INPUT ]]; then
    echo "ERROR: required ${OG_CLINICAL_INPUT} input is missing or empty." >&2
    return 1
  fi
}

# select_call_filter VCF OUTPUT_PREFIX: set CALL_FILTER, the FILTER values the
# step reads from its annotated VCF, for every `bcftools view -f` of it.
# Without one PASS record every tier would come out empty and read as "nothing
# found", so the step stops. FILTER '.' (no filter ran) counts as PASS only for
# a genotyping array VCF, which never carries a filter, or when
# ALLOW_UNFILTERED=true says so: the rule VCF_PRECHECK applies in Nextflow. So
# an array VCF with even one record that failed a filter is not such a file:
# a filter ran, and passed nothing.
select_call_filter() {
  : "${PGP_ROOT:?}" "${BCFTOOLS_IMAGE:?}"
  local vcf=$1 ledger="$2_filter_ledger.tsv" rc=0 said header failed why=''
  CALL_FILTER=PASS
  # Every record counts for "failed", as in VCF_PRECHECK; the ledger leaves out the rows with no variant.
  run_in --cpus 2 --memory 2g "$BCFTOOLS_IMAGE" \
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\n' "$(cpath "$vcf")" \
    | awk -F'\t' -v out="${ledger}.failed" '{ print } $5 != "PASS" && $5 != "." { n++ } END { print n + 0 > out }' \
    | "${PGP_ROOT}/bin/filter-ledger" PASS > "$ledger" \
    || { rm -f "$ledger" "${ledger}.failed"; echo "ERROR: cannot count the FILTER values of ${vcf}" >&2; return 1; }
  # What it says is for a file that is refused, or read by its PASS records.
  said=$("${PGP_ROOT}/bin/filter-ledger" --need-pass "$ledger" "$vcf" 2>&1) || rc=$?
  failed=$(cat "${ledger}.failed")
  rm -f "$ledger" "${ledger}.failed"
  if [ "$rc" -eq 3 ]; then
    header=$(run_in "$BCFTOOLS_IMAGE" bcftools view -h "$(cpath "$vcf")") || return 1
    if [ "${ALLOW_UNFILTERED:-false}" = true ]; then
      why='ALLOW_UNFILTERED=true'
    elif [ "$failed" = 0 ] && awk '
        $0 == "##source=OwnGenome-chip-to-vcf" || $0 == "##PGP_SOURCE=genotyping_array" { found = 1 }
        index($0, "##bcftools_convertCommand=convert --tsv2vcf ") == 1 && index($0, "/raw/") && index($0, "_tsv2vcf.tsv") { found = 1 }
        END { exit !found }' <<< "$header"; then
      why='a genotyping array VCF'
    fi
    if [ -n "$why" ]; then
      # shellcheck disable=SC2034  # steps 23 and 31 read it
      CALL_FILTER='.,PASS'
      echo "NOTICE: ${vcf} has no PASS record: FILTER '.' is read as PASS (${why}). No filter vouches for these calls; each keeps FILTER '.' in this step's output." >&2
      return 0
    fi
  fi
  [ -z "$said" ] || printf '%s\n' "$said" >&2
  [ "$rc" -ne 0 ] || return 0
  if [ "$rc" -eq 3 ]; then
    echo "  Filter the VCF with your caller's recommended filters and annotate it again, or run this step with ALLOW_UNFILTERED=true to read FILTER '.' as PASS." >&2
  elif [ "$rc" -eq 4 ]; then
    echo "  Check the caller's filters: a VCF with no accepted variant has nothing for this step to read." >&2
  fi
  return 1
}
