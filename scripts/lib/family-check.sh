# shellcheck shell=bash
# The relationship check of a family's joint call, for the steps that read
# it: step 38, and step 48 with EXOMISER_FAMILY. The end is step 48's own move of
# a refused family's ranking. Sourced after common.sh.
: "${PGP_ROOT:?source common.sh first}" "${OG_IMAGE:?source common.sh first}"

# relationship_check DIR [ARG...]: og family check on somalier's tables of the
# joint call in the family folder DIR. Writes relationships.tsv and
# sex_check.tsv, and fails when the data disagree with the pedigree, after it
# wrote both.
relationship_check() {
  local d=$1 c
  shift
  c=$(cpath "$d") || return 2
  run_in --rw "$d" --cpus 2 --memory 4g -v "${PGP_ROOT}/bin:/pgp-bin:ro" "$OG_IMAGE" \
    /pgp-bin/og family check --members "${c}/members.tsv" --pairs "${c}/somalier/family.pairs.tsv" \
      --samples "${c}/somalier/family.samples.tsv" --out "${c}/relationships.tsv" \
      --sex-out "${c}/sex_check.tsv" "$@"
}

# other_members_warning DIR: warn when the samples of DIR/family.vcf.gz are not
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
  fi
}

# joint_call_checked DIR: whether an analysis may read DIR/family.vcf.gz, which
# an earlier run of step 38 wrote. That run may have stopped at the
# relationship check, or before it, so the check runs again, from the members
# and somalier's tables that run left (none of them, when a later run did not
# finish its own). Older versions left them too, whatever their own check
# compared. Says why on stderr when the joint call may not be read, and returns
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
    other_members_warning "$d"
    relationship_check "$d" --pedigree "$(cpath "$d")/pedigree.tsv" || rc=$?
    [ "$rc" -ne 0 ] || return 0
    if [ "$rc" -ne 1 ]; then
      echo "ERROR: the relationship check of ${d}/family.vcf.gz did not finish (exit ${rc}, above): it is not used." >&2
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

# family_ranking_aside DIR ARCHIVE: a refused family's earlier ranking (step 48;
# its PED names the members) leaves DIR/exomiser/, which the reports read, for
# the folder ARCHIVE. DIR is the folder of the sample. It is kept, because a
# typing error in the pedigree refuses a family too. A ranking of one person has
# no PED, or an empty one, and stays. The files collect in ARCHIVE.moving, the
# PED last: when the move stops, one of the two is still there, and the next call
# ends it. The table of the top genes is what step 48 writes last: the files of a
# family run that stopped before it go to ARCHIVE.unfinished, so they replace no
# finished ranking. Fails when it cannot move them.
family_ranking_aside() {
  local p="$1/exomiser/${1##*/}" new="$2.moving" to=$2 what="The ranking of an earlier family run is" f
  [ -s "${p}_exomiser.ped" ] || [ -d "$new" ] || return 0
  mkdir -p "$new" || return 1
  if [ -s "${p}_exomiser.ped" ]; then
    for f in "${p}_exomiser"* "${p}_analysis.yml"; do
      [ ! -e "$f" ] || [ "$f" = "${p}_exomiser.ped" ] || mv -f "$f" "${new}/" || return 1
    done
    mv -f "${p}_exomiser.ped" "${new}/" || return 1
  fi
  if [ ! -s "${new}/${1##*/}_exomiser_top.tsv" ]; then
    to="$2.unfinished" what="The files of an earlier family run that did not finish are"
  fi
  rm -rf "${to:?}" && mv "$new" "$to" || return 1
  echo "  ${what} now in ${to}/, so a new report does not show it." >&2
}
