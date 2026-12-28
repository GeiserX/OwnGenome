#!/usr/bin/env bash
# Pause one publisher after its VCF rename. Without the common lock, the
# other publisher completes and the first leaves its index beside that VCF.
# The mkdir here says 0 for a lock directory that is there, as that of Ubuntu
# 26.04 can when two calls make it at the same moment.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
use_output_hook
cat > "${CASE_WORK}/publish-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
case "${2:-} ${3:-}" in
  'tiddit --sv'|'bcftools view')
    kind=$2
    while [ "$1" != -o ]; do shift; done
    target=$(host_path "$2")
    if [ "$kind" = tiddit ]; then
      printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' > "${target}.vcf"
    else
      printf '%s\n' "$CALL_TAG" | gzip -c > "$target"
    fi ;;
  'bcftools index')
    target=$(host_path "${*: -1}")
    printf '%s\n' "$CALL_TAG" > "${target}.tbi" ;;
  'bcftools stats')
    [ "$CALL_TAG" != claimed ] || rm "${GENOME_DIR}/sample1/sv_tiddit/.tiddit-publish.lock.claim"
    printf 'SN\t0\tnumber of records:\t1\n' ;;
esac
HOOK
chmod +x "${CASE_WORK}/publish-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/publish-hook"
mkdir "${CASE_WORK}/shims"
REAL_MV=$(command -v mv)
REAL_MKDIR=$(command -v mkdir)
REAL_SLEEP=$(command -v sleep)
export REAL_MV REAL_MKDIR REAL_SLEEP

cat > "${CASE_WORK}/shims/mv" <<'SHIM'
#!/usr/bin/env bash
set -euo pipefail
"$REAL_MV" "$@"
if [ "$CALL_TAG" = first ] && [ "${*: -1}" = ./sample1_sv.vcf.gz ]; then
  touch "${CASE_WORK}/first-vcf"
  for ((i=0; i<200; i++)); do
    [ ! -e "${CASE_WORK}/release-first" ] || exit 0
    sleep 0.05
  done
  exit 1
fi
SHIM
cat > "${CASE_WORK}/shims/mkdir" <<'SHIM'
#!/usr/bin/env bash
set -euo pipefail
if "$REAL_MKDIR" "$@"; then exit 0; else rc=$?; fi
if [[ "${*: -1}" == *tiddit-publish.lock ]] && [ -d "${*: -1}" ]; then exit 0; fi
exit "$rc"
SHIM
# A call that finds the lock taken sleeps before it tries again.
cat > "${CASE_WORK}/shims/sleep" <<'SHIM'
#!/usr/bin/env bash
if [ "${CALL_TAG:-}" = second ]; then touch "${CASE_WORK}/second-blocked"; fi
exec "$REAL_SLEEP" "$@"
SHIM
chmod +x "${CASE_WORK}"/shims/{mv,mkdir,sleep}
export PATH="${CASE_WORK}/shims:${PATH}"

wait_for() {
  local i
  for ((i=0; i<200; i++)); do
    [ ! -e "${CASE_WORK}/$1" ] && [ ! -e "${CASE_WORK}/${2:-unused}" ] || return 0
    sleep 0.05
  done
  fail "timed out waiting for $*"
}
step="${SCRIPTS}/04a-tiddit.sh"
CALL_TAG=first "$step" sample1 > "${CASE_WORK}/first.out" 2>&1 &
first=$!
second=
trap 'touch "${CASE_WORK}/release-first"; wait "$first" || true; if [ -n "$second" ]; then wait "$second" || true; fi' EXIT
wait_for first-vcf
lock="${GENOME_DIR}/sample1/sv_tiddit/.tiddit-publish.lock"
[ -n "$(find "$lock" -maxdepth 0 -perm 700)" ] || fail "the lock directory is not private: $(ls -ld "$lock")"
(
  CALL_TAG=second "$step" sample1 > "${CASE_WORK}/second.out" 2>&1
  touch "${CASE_WORK}/second-done"
) &
second=$!
# A real contender waits for the lock. With the lock removed, it publishes
# the whole second pair while the first is still stopped between renames.
wait_for second-blocked second-done
touch "${CASE_WORK}/release-first"
wait "$first" || { cat "${CASE_WORK}/first.out"; fail "first publisher failed"; }
wait "$second" || { cat "${CASE_WORK}/second.out"; fail "second publisher failed"; }
trap - EXIT

vcf="${GENOME_DIR}/sample1/sv_tiddit/sample1_sv.vcf.gz"
vcf_tag=$(gzip -dc "$vcf")
index_tag=$(cat "${vcf}.tbi")
[ "$vcf_tag" = "$index_tag" ] || fail "mixed TIDDIT pair: VCF from $vcf_tag, index from $index_tag"
[ "$vcf_tag" = second ] || fail "the waiting publisher did not publish its pair"
left=$(find "${lock%/*}" -maxdepth 1 -name '.tiddit*')
[ -z "$left" ] || fail "the two calls leave ${left}"

# A call killed while it made the lock leaves its claim, with or without the
# directory. The next call stops before TIDDIT runs and names what to remove.
(exit 0) & gone=$!
wait "$gone"
for kind in claim both; do
  echo "$gone" > "${lock}.claim"
  remove="Remove the file ${lock}.claim only if"
  if [ "$kind" = both ]; then mkdir "$lock"; remove="Remove this lock directory and ${lock}.claim only if"; fi
  : > "$FAKE_DOCKER_LOG"
  CALL_TAG=$kind run_expect 1 "left-${kind}" "$step" sample1
  grep -Fq "$remove" "${CASE_WORK}/left-${kind}.out" || { cat "${CASE_WORK}/left-${kind}.out"; fail "a lock left with its ${kind} is not named"; }
  if grep -qE '^run .* tiddit --sv ' "$FAKE_DOCKER_LOG"; then fail "TIDDIT ran with a lock left with its ${kind}"; fi
  [ -f "${lock}.claim" ] || fail 'a call removed a claim that is not its own'
  rm -r "$lock"*
done

# The claim of a call that is active stops nothing: the next call waits its turn.
echo $$ > "${lock}.claim"
CALL_TAG=claimed run_expect 0 claimed "$step" sample1
[ "$(gzip -dc "$vcf")" = claimed ] || fail 'the call after an active claim did not publish its pair'

# The lock of another user's call that is active: process 1 is one, except for root. The call
# stops before TIDDIT runs, says whose the lock is and does not tell anybody to remove it.
if ! kill -0 1 2>/dev/null; then
  mkdir "$lock"; echo 1 > "${lock}/pid"
  : > "$FAKE_DOCKER_LOG"
  CALL_TAG=other run_expect 1 other-user "$step" sample1
  grep -Fq 'ERROR: a run of another user (process 1) holds the TIDDIT publication lock' "${CASE_WORK}/other-user.out" \
    || { cat "${CASE_WORK}/other-user.out"; fail "the message does not say that another user holds the lock"; }
  if grep -q 'Remove ' "${CASE_WORK}/other-user.out"; then fail "the message says to remove an active lock"; fi
  if grep -qE '^run .* tiddit --sv ' "$FAKE_DOCKER_LOG"; then fail "TIDDIT ran with the lock of another user"; fi
  [ "$(cat "${lock}/pid")" = 1 ] || fail 'a call took the lock of another user'

  # A lock that this user may not read, as every lock of another user is.
  chmod 000 "$lock"
  CALL_TAG=unreadable run_expect 1 unreadable "$step" sample1
  chmod 700 "$lock"
  grep -Fq 'a run of another user holds the TIDDIT publication lock' "${CASE_WORK}/unreadable.out" \
    || { cat "${CASE_WORK}/unreadable.out"; fail "the message does not say that the lock is another user's"; }
  [ "$(cat "${lock}/pid")" = 1 ] || fail 'a call took a lock that it may not read'
  rm -r "$lock"
fi
