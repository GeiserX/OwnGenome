#!/usr/bin/env bash
# Exercise the shared classifier against synthetic headers. A reference
# difference permits recovery, but corrupt or unsorted matching inputs fail.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export INPUT=bam FAKE_CLASSIFY=hook
export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_clinvar "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
FAI="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
[ -f "$FAI" ] || fail "seed_reference wrote no ${FAI}: the default reference name and the seed disagree"

# The first sequences of the no-ALT analysis set, and of a reference that
# also has ALT and HLA contigs.
NOALT=$'chr1\t248956422\t112\t70\t71\nchr2\t242193529\t252513167\t70\t71\nchrM\t16569\t3099750718\t70\t71'
WITHALT="${NOALT}"$'\nchr22_KI270879v1_alt\t304135\t3100000000\t70\t71\nHLA-A*01:01:01:01\t3503\t3100400000\t70\t71'

# header FAI_TEXT [SO]: a BAM header with one @SQ line per .fai line.
header() {
  printf '@HD\tVN:1.6\tSO:%s\n' "${2:-coordinate}"
  awk -F'\t' '{printf "@SQ\tSN:%s\tLN:%s\n", $1, $2}' <<< "$1"
  printf '@RG\tID:sample1\tSM:sample1\n'
}

use_output_hook
mkdir -p "$CASE_WORK/stub"
cat > "$CASE_WORK/stub/samtools" <<'STUB'
#!/usr/bin/env bash
set -eu
case "$1" in
  quickcheck) exit "$(cat "$CASE_WORK/quickcheck.rc")" ;;
  view)
    [ ! -f "$CASE_WORK/view.rc" ] || exit "$(cat "$CASE_WORK/view.rc")"
    cat "$CASE_WORK/header.sam" ;;
  faidx) [ "$2" = --fai-idx ]; cp "$4.fai" "$3" ;;
  head) : ;;
  *) exit 2 ;;
esac
STUB
chmod +x "$CASE_WORK/stub/samtools"
cat > "${CASE_WORK}/bam-hook" <<'HOOK'
#!/usr/bin/env bash
set -eu
shift   # the image
if [[ $1 == bash && $3 == classify ]]; then
  . "$CASE_WORK/host-path.sh"
  mount_is_ro "$2" && mount_is_ro "$4" || exit 2
  PATH="$CASE_WORK/stub:$PATH" exec bash "$(host_path "$2")" classify "$(host_path "$4")" \
    "$(host_path "$5")" "$(host_path "$6")" "" "$8" "$9"
fi
case "$*" in
  *"samtools view -H"*)
    # view.rc, when present, makes the header unreadable.
    if [ -f "${CASE_WORK}/view.rc" ]; then exit "$(cat "${CASE_WORK}/view.rc")"; fi
    cat "${CASE_WORK}/header.sam" ;;
  *"samtools quickcheck"*) exit "$(cat "${CASE_WORK}/quickcheck.rc")" ;;
esac
exit 0
HOOK
chmod +x "${CASE_WORK}/bam-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/bam-hook"

# scenario FAI_TEXT HEADER_TEXT QUICKCHECK_RC: lay out one case.
scenario() {
  printf '%s\n' "$1" > "$FAI"
  printf '%s\n' "$2" > "${CASE_WORK}/header.sam"
  echo "$3" > "${CASE_WORK}/quickcheck.rc"
}

# --- the default reference and a BAM aligned to it ------------------------------
scenario "$NOALT" "$(header "$NOALT")" 0
run_expect 0 clean "${SCRIPTS}/validate-setup.sh" sample1
output_has clean '\[OK\].*Reference has no ALT or HLA contigs \(3 sequences\)'
output_has clean '\[OK\].*BAM header matches the reference: the same 3 sequences in the same order'
output_has clean '\[OK\].*BAM is coordinate-sorted'
output_has clean '\[OK\].*BAM passes samtools quickcheck'
output_lacks clean '^ *\[FAIL\]'

# --- a reference with ALT and HLA contigs ---------------------------------------
scenario "$WITHALT" "$(header "$WITHALT")" 0
run_expect 1 with-alt "${SCRIPTS}/validate-setup.sh" sample1
output_has with-alt '\[FAIL\].*Reference has 2 ALT/HLA contigs \(first: chr22_KI270879v1_alt\)'
output_has with-alt 'ALLOW_ALT_REFERENCE=true'
output_has with-alt 'docs/realignment\.md'
[ "$(grep -c '^ *\[FAIL\]' "${CASE_WORK}/with-alt.out")" -eq 1 ] || fail "with-alt: expected exactly one [FAIL], the ALT check"

ALLOW_ALT_REFERENCE=true run_expect 0 with-alt-allowed "${SCRIPTS}/validate-setup.sh" sample1
output_has with-alt-allowed '\[WARN\].*Reference has 2 ALT/HLA contigs \(allowed by ALLOW_ALT_REFERENCE=true\)'
output_lacks with-alt-allowed '^ *\[FAIL\]'

# --- a BAM aligned to another reference --------------------------------------------
# Another length for chr2: the first difference is sequence 2.
OTHER_LEN=$'chr1\t248956422\t112\t70\t71\nchr2\t111\t252513167\t70\t71\nchrM\t16569\t3099750718\t70\t71'
scenario "$NOALT" "$(header "$OTHER_LEN")" 0
run_expect 0 other-length "${SCRIPTS}/validate-setup.sh" sample1
output_has other-length '\[WARN\].*automatic realignment'
output_lacks other-length 'this BAM was aligned to a different reference'
output_has other-length 'First difference: sequence 2 is chr2 \(111 bp\) in the alignment and chr2 \(242193529 bp\) in the reference\.'

# The BAM of the with-ALT reference against the no-ALT one: two more sequences.
scenario "$NOALT" "$(header "$WITHALT")" 0
run_expect 0 extra-contigs "${SCRIPTS}/validate-setup.sh" sample1
output_has extra-contigs '\[WARN\].*automatic realignment'
output_lacks extra-contigs 'this BAM was aligned to a different reference'
output_has extra-contigs 'First difference: sequence 4 is chr22_KI270879v1_alt \(304135 bp\) in the alignment and absent in the reference\.'

# The same sequences in another order.
SWAPPED=$'chr2\t242193529\t112\t70\t71\nchr1\t248956422\t252513167\t70\t71\nchrM\t16569\t3099750718\t70\t71'
scenario "$NOALT" "$(header "$SWAPPED")" 0
run_expect 0 swapped "${SCRIPTS}/validate-setup.sh" sample1
output_has swapped '\[WARN\].*automatic realignment'
output_lacks swapped 'this BAM was aligned to a different reference'
output_has swapped 'First difference: sequence 1 is chr2 \(242193529 bp\) in the alignment and chr1 \(248956422 bp\) in the reference\.'

# --- a BAM sorted by name, and one samtools quickcheck rejects ------------------------
scenario "$NOALT" "$(header "$NOALT" queryname)" 0
run_expect 1 by-name "${SCRIPTS}/validate-setup.sh" sample1
output_has by-name '\[FAIL\].*missing @HD SO:coordinate'

scenario "$NOALT" "$(header "$NOALT")" 1
run_expect 1 quickcheck "${SCRIPTS}/validate-setup.sh" sample1
output_has quickcheck '\[FAIL\].*BAM fails samtools quickcheck'

# No BAI can substitute for coordinate order in the header.
scenario "$NOALT" "$(header "$NOALT" | grep -v '^@HD')" 0
run_expect 1 no-so "${SCRIPTS}/validate-setup.sh" sample1
output_has no-so '\[FAIL\].*missing @HD SO:coordinate'
# An index older than the BAM may belong to a BAM it replaced.
touch -t 202001010000 "${GENOME_DIR}/sample1/aligned/sample1_sorted.bam.bai"
run_expect 1 no-so-old-bai "${SCRIPTS}/validate-setup.sh" sample1
output_has no-so-old-bai '\[FAIL\].*missing @HD SO:coordinate'
touch "${GENOME_DIR}/sample1/aligned/sample1_sorted.bam.bai"
mv "${GENOME_DIR}/sample1/aligned/sample1_sorted.bam.bai" "${CASE_WORK}/bai.aside"
run_expect 1 no-so-no-bai "${SCRIPTS}/validate-setup.sh" sample1
output_has no-so-no-bai '\[FAIL\].*missing @HD SO:coordinate'
mv "${CASE_WORK}/bai.aside" "${GENOME_DIR}/sample1/aligned/sample1_sorted.bam.bai"

# A header samtools cannot read: a failure, and quickcheck still runs.
scenario "$NOALT" "$(header "$NOALT")" 1
echo 1 > "${CASE_WORK}/view.rc"
run_expect 1 no-header "${SCRIPTS}/validate-setup.sh" sample1
output_has no-header '\[FAIL\].*could not read the alignment header'
output_has no-header '\[FAIL\].*BAM fails samtools quickcheck'
rm -f "${CASE_WORK}/view.rc"

for bad in empty corrupt; do
  FAKE_CLASSIFY=$bad run_expect 1 "$bad" "${SCRIPTS}/validate-setup.sh" sample1
  output_lacks "$bad" 'automatic realignment'
done
echo "reference-validate: recoverable differences warn, bad targets and broken inputs fail"
