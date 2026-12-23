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
