#!/usr/bin/env bash
# nextflow/called_from.tsv says which BAM the calls in the sample's folder came from. A run with INPUT=bam and an --outdir
# elsewhere writes its calls there, so it leaves the record alone, and the next run still stops at the other BAM.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../scripts/ci/fake-docker/other-input.sh
. "${REPO_ROOT}/scripts/ci/fake-docker/other-input.sh"

goes first
record=$(cat "$R")
bam s1 'reads of input B'
stops other-bam
mkdir -p "${CASE_WORK}/elsewhere"
run_expect 0 elsewhere env INPUT=bam "${SCRIPTS}/run-all.sh" s1 male --outdir "${CASE_WORK}/elsewhere"
[ "$(cat "$R")" = "$record" ] || fail "a run that wrote its calls elsewhere changed the record of the sample's calls"
printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\nDEEPVARIANT\t1\t0\t0\t0\t0\n' > "${S}/nextflow/process_status.tsv"
stops other-bam-after
# The same folder under another name is the sample's own: the record follows the calls
ln -s "$G" "${CASE_WORK}/link"
mkdir "${CASE_WORK}/calls"
cat > "${CASE_WORK}/calls/nextflow" <<NF
#!/usr/bin/env bash
[ "\${1:-}" = -version ] || { echo "calls of input B" > "$V"; echo index > "${V}.tbi"; }
exec "$(command -v nextflow)" "\$@"
NF
chmod +x "${CASE_WORK}/calls/nextflow"
run_expect 0 through-link env INPUT=bam PATH="${CASE_WORK}/calls:${PATH}" "${SCRIPTS}/run-all.sh" s1 male --outdir "${CASE_WORK}/link/"
[ "$(cat "$R")" != "$record" ] || fail "INPUT=bam into the sample's own folder did not write the new record"
printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\nDEEPVARIANT\t1\t0\t0\t0\t0\n' > "${S}/nextflow/process_status.tsv"
goes after-link
