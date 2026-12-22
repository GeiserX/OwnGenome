#!/usr/bin/env bash
# A called_from.tsv that is cut short counts as no record: the file times decide, as in a folder of an earlier version.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/ci/fake-docker/other-input.sh
. "${REPO_ROOT}/scripts/ci/fake-docker/other-input.sh"

cut_record() { # cut_record NAME SED: the run's record after SED, with the files unchanged since that run ended
  goes "before-$1" SAME_PERSON=true
  ended
  sed "$2" "$R" > "${R}.x"; ! cmp -s "$R" "${R}.x" || fail "$1: the record was not cut"
  mv -f "${R}.x" "$R"
}
chmod 640 "$V"
cut_record no-vcf-row '/^vcf/d'; bam s1 'reads of input C'
stops no-vcf-row
output_has no-vcf-row 'called_from\.tsv is not complete'
cut_record short-bam-row '1s/\t[^\t]*\t[^\t]*$//'; bam s1 'reads of input D'
stops short-bam-row
output_has short-bam-row 'called_from\.tsv is not complete'
cut_record no-reads-rows '/^r[12]/d;/^end/d'; printf 'reads D\n' > "${S}/fastq/s1_R1.fastq.gz"
stops no-reads-rows
cut_record nothing-changed '/^vcf/d'
goes nothing-changed
[ "$(tail -n 1 "$R")" = end ] || fail "the run did not write the record again"
