# shellcheck shell=bash
# The relationship check of a family's joint call, for the steps that read
# it: step 38, and step 48 with EXOMISER_FAMILY. Sourced after common.sh.
: "${PGP_ROOT:?source common.sh first}" "${OG_IMAGE:?source common.sh first}" "${GENOME_DIR:?}"

# relationship_check DIR [ARG...]: og family check on somalier's tables of the
# joint call in the family folder DIR. Writes relationships.tsv and
# sex_check.tsv, and fails when the data disagree with the pedigree, after it
# wrote both. family_report.md then says so too. The caller then sets the
# members' results that rest on this family aside (family_results_aside). With
# another pedigree than the joint call's it fails before it compares anything:
# only family_report.md says so (no_verdict). Exit 1 is og's verdict only with a
# report that og has just written: always a new file, with another inode. Without
# one the check was not made (exit 2), and family_report.md is an earlier run's.
relationship_check() {
  local d=$1 c rc=0 before
  shift
  c=$(cpath "$d") || return 2
  before=$(ls -diL "${d}/family_report.md" 2>/dev/null || true)
  run_in --rw "$d" --cpus 2 --memory 4g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" \
    /pgp-bin/og family check --members "${c}/members.tsv" --pairs "${c}/somalier/family.pairs.tsv" \
      --samples "${c}/somalier/family.samples.tsv" --out "${c}/relationships.tsv" \
      --sex-out "${c}/sex_check.tsv" --refused-report "${c}/family_report.md" "$@" || rc=$?
  if [ "$rc" -eq 1 ] && [ "$(ls -diL "${d}/family_report.md" 2>/dev/null || true)" = "$before" ]; then
    echo "ERROR: the relationship check stopped before it gave a verdict (exit 1, above)." >&2
    return 2
  fi
  return "$rc"
}

# family_results_aside DIR: the refused family in DIR has no couple result and no
# family ranking. Each member's copies leave the folders the reports read, for
# <sample>/couple.refused-family/ and <sample>/exomiser.refused-family/. They
# are kept, because a typing error in the pedigree refuses a family too
# (refused_aside). A result that names a person outside this family stays.
family_results_aside() {
  move_family_results "$1" || echo "WARNING: could not set aside every earlier result of the family in ${1} (above)." >&2
}
move_family_results() {
  local d=$1 s f kind column aside
  while IFS= read -r s; do
    for kind in couple exomiser; do
      aside="${GENOME_DIR}/${s}/${kind}.refused-family"
      if [ "$kind" = couple ]; then
        f="${GENOME_DIR}/${s}/couple/${s}_couple_carrier.tsv" column='^partner_[ab]$'
        refused_aside_mend "$aside" "${f##*/}" || return 1
        [ -f "$f" ] || continue
      else
        f="${GENOME_DIR}/${s}/exomiser/${s}_exomiser.ped" column=
        refused_aside_mend "$aside" "${s}_exomiser_top.tsv" || return 1
        [ -s "$f" ] || continue
      fi
      # The people the result names: the partner columns, or the PED's second field
      awk -F'\t' -v column="$column" '
        NR == FNR { if (FNR > 1) member[$1] = 1; next }
        column != "" && FNR == 1 { for (i = 1; i <= NF; i++) if ($i ~ column) c[i] = 1; next }
        column != "" { for (i in c) if (!($i in member)) other = 1; next }
        NF && !($2 in member) { other = 1 }
        END { exit other }' "${d}/members.tsv" "$f" || continue
      if [ "$kind" = couple ]; then refused_aside 'couple screen' "$aside" "$f" "$f"; else refused_ranking_aside "${GENOME_DIR}/${s}"; fi || return 1
    done
  done < <(awk -F'\t' 'NR > 1 && $1 != "" { print $1 }' "${d}/members.tsv")
}

# no_verdict DIR: whether og family check, which has just exited 1, compared nothing, because the pedigree changed
# since the joint call. Its report says so. The members' results then stay where they are.
no_verdict() { grep -qF '**Not checked.**' "${1}/family_report.md" 2>/dev/null; }

# refused_aside WHAT ASIDE PROOF RESULT FILE...: move the FILEs of a refused
# family's result (WHAT: ranking or couple screen) out of the folder the reports
# read. RESULT is the table the reports show: with it the result is complete and
# replaces the one in ASIDE/. Without it the run stopped before its end: its files
# go to ASIDE.unfinished/, and ASIDE/ stays. PROOF is the file that tells the
# caller whose result this is. The next call finishes one that was interrupted:
# the new ASIDE/ is built beside the old one, RESULT last, while the FILEs are
# still there, and then RESULT leaves first and PROOF last.
refused_aside() {
  local what=$1 aside=$2 proof=$3 result=$4 f moved=0 order=()
  shift 4
  refused_aside_mend "$aside" "${result##*/}" || return 1
  for f in "$@"; do [ "$f" = "$proof" ] || [ "$f" = "$result" ] || order+=("$f"); done
  if [ -s "$result" ]; then
    mkdir -p "${aside}.new" || return 1
    for f in ${order[@]+"${order[@]}"} "$proof" "$result"; do
      [ -e "$f" ] && [ ! -e "${aside}.new/${f##*/}" ] || continue
      # A copy, not a hard link: a run that writes into the old file must not change this one
      cp -pL "$f" "${aside}.new/.part" && mv "${aside}.new/.part" "${aside}.new/${f##*/}" || return 1
    done
    refused_aside_mend "$aside" "${result##*/}" || return 1
  fi
  for f in "$result" ${order[@]+"${order[@]}"} "$proof"; do
    [ -e "$f" ] || continue
    if cmp -s "$f" "${aside}/${f##*/}"; then
      rm -f "$f" || return 1
    else
      mkdir -p "${aside}.unfinished" && mv -f "$f" "${aside}.unfinished/" || return 1
      moved=1
    fi
  done
  if [ "$moved" -eq 1 ]; then
    echo "  An earlier family run stopped before its ${what} was complete: its files are now in ${aside}.unfinished/." >&2
  else
    echo "  The ${what} of an earlier family run is now in ${aside}/, so a new report does not show it." >&2
  fi
}

# refused_aside_mend ASIDE NAME: ASIDE.new/ takes the place of ASIDE/ when it is
# complete (it holds the table NAME). One that is not complete goes: its files
# are still where they came from.
refused_aside_mend() {
  local aside=$1
  if [ -s "${aside}.new/$2" ]; then
    if [ -e "$aside" ]; then rm -rf "${aside}.old" && mv "$aside" "${aside}.old" || return 1; fi
    mv "${aside}.new" "$aside" || return 1
  elif [ -d "${aside}.new" ]; then
    rm -rf "${aside}.new" || return 1
  fi
  [ -d "${aside}.old" ] || return 0
  if [ -e "$aside" ]; then rm -rf "${aside}.old"; else mv "${aside}.old" "$aside"; fi
}

# refused_ranking_aside DIR [interrupted]: the family ranking of step 48 in the
# sample's folder DIR (its PED names people; one person's own ranking has no PED
# or an empty one, and stays) goes to DIR/exomiser.refused-family/. With
# interrupted, only what an earlier call had begun.
refused_ranking_aside() {
  local aside="$1/exomiser.refused-family" p="$1/exomiser/${1##*/}" begun=""
  # Not complete yet: the ranking itself is still in DIR/exomiser/
  [ ! -d "${aside}.new" ] || [ -s "${aside}.new/${1##*/}_exomiser_top.tsv" ] || begun=1
  refused_aside_mend "$aside" "${1##*/}_exomiser_top.tsv" || return 1
  [ -s "${p}_exomiser.ped" ] || return 0
  [ "${2:-}" != interrupted ] || [ -n "$begun" ] || return 0
  refused_aside ranking "$aside" "${p}_exomiser.ped" "${p}_exomiser_top.tsv" "${p}_exomiser"* "${p}_analysis.yml"
}

# other_members_warning DIR: warn, and return 1, when the samples of DIR/family.vcf.gz are not
# the sequenced members of DIR/members.tsv. In earlier versions a full run that stopped
# in GLnexus left its new members.tsv beside the joint call and the somalier
# tables of the run before, so the check would read the old call by the new
# list. No file times are compared: a copy of the folder changes them.
other_members_warning() {
  local d=$1 called named
  called=$( (gzip -dc "${d}/family.vcf.gz" 2>/dev/null || true) \
    | awk -F'\t' '/^#CHROM/ && !n { n = 1; for (i = 10; i <= NF; i++) print $i } !/^#/ && n { exit }' | LC_ALL=C sort | paste -sd, -)
  named=$(awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next } $c["sequenced"] == "yes" { print $c["sample"] }' \
    "${d}/members.tsv" | LC_ALL=C sort | paste -sd, -)
  if [ -n "$called" ] && [ "$called" != "$named" ]; then
    echo "WARNING: ${d}/family.vcf.gz holds the samples ${called}, but members.tsv names ${named:-nobody} as sequenced:" >&2
    echo "  a family run of an earlier version was probably interrupted. Run step 38 again in full before you use this call." >&2
    return 1
  fi
}

# joint_call_checked DIR [same-members]: whether an analysis may read DIR/family.vcf.gz, which
# an earlier run of step 38 wrote. That run may have stopped at the
# relationship check, or before it, so the check runs again, from the members
# and somalier's tables that run left (none of them, when a later run did not
# finish its own). Older versions left them too, whatever their own check
# compared. With same-members, a call of other samples than members.tsv names is
# not read. Says why on stderr when the joint call may not be read, and returns
# 3 when the check refused it (og's exit 1), 1 when the check could not be made.
joint_call_checked() {
  local d=$1 rc=0
  if [ ! -e "${d}/somalier/extract" ] && [ -s "${d}/somalier/family.pairs.tsv" ] \
     && [ -s "${d}/somalier/family.samples.tsv" ] && [ -s "${d}/members.tsv" ]; then
    if [ ! -w "$d" ]; then
      echo "ERROR: the relationship check writes relationships.tsv and sex_check.tsv in ${d}, which you cannot write to: ${d}/family.vcf.gz is not used." >&2
      return 1
    fi
    echo ""
    echo "--- relationships (somalier's tables of the joint call)"
    other_members_warning "$d" || [ "${2:-}" != same-members ] || return 1
    relationship_check "$d" --pedigree "$(cpath "$d")/pedigree.tsv" || rc=$?
    [ "$rc" -ne 0 ] || return 0
    if [ "$rc" -ne 1 ]; then
      echo "ERROR: the relationship check of ${d}/family.vcf.gz did not finish (exit ${rc}, above): it is not used." >&2
      return 1
    fi
    if no_verdict "$d"; then
      echo "ERROR: ${d}/family.vcf.gz was not checked against the changed pedigree (above): it is not used." >&2
      return 1
    fi
    echo "ERROR: ${d}/family.vcf.gz did not pass the relationship check (above): it is not used." >&2
    return 3
  elif [ -e "${d}/members.tsv" ]; then
    echo "ERROR: ${d}/family.vcf.gz was never checked against the pedigree: somalier's tables of it are not in" >&2
    echo "  ${d}/somalier/ (a full run stopped before the check). Run step 38 again without FAMILY_IBD_ONLY." >&2
    return 1
  fi
  echo "WARNING: ${d}/family.vcf.gz is not a joint call of step 38 (no members.tsv): its samples were not checked against the pedigree." >&2
}

# family_copy DIR INTO: the joint call of DIR with its index (as hard links, or
# copies where a link cannot be made), pedigree.tsv and members.tsv, in the
# folder INTO. Step 38 replaces these files and never writes into them, so INTO
# keeps one version of each. Fails when a run of step 38 has not finished.
family_copy() {
  local d=$1 into=$2 f
  [ ! -e "${d}/family.bcf" ] || return 1
  for f in family.vcf.gz family.vcf.gz.tbi; do
    { [ ! -L "${d}/${f}" ] && ln "${d}/${f}" "${into}/${f}" 2>/dev/null; } || cp -p "${d}/${f}" "${into}/${f}" || return 1
  done
  for f in pedigree.tsv members.tsv; do
    [ ! -e "${d}/${f}" ] || cp "${d}/${f}" "${into}/${f}" || return 1
  done
}

# family_unchanged DIR INTO: whether DIR still holds what family_copy put in
# INTO, with the tables of its check, and no run of step 38 is replacing it.
# Call it after the check: then the check, the call and its index belong together.
family_unchanged() {
  local d=$1 into=$2 f
  [ ! -e "${d}/family.bcf" ] || return 1
  for f in family.vcf.gz family.vcf.gz.tbi pedigree.tsv members.tsv; do
    if [ -e "${into}/${f}" ]; then
      [ "${into}/${f}" -ef "${d}/${f}" ] || cmp -s "${into}/${f}" "${d}/${f}" || return 1
    elif [ -e "${d}/${f}" ]; then
      return 1
    fi
  done
  [ ! -e "${d}/members.tsv" ] || [ -s "${d}/somalier/family.pairs.tsv" ]
}
