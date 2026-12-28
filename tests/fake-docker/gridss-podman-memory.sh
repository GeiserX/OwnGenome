#!/usr/bin/env bash
# GRIDSS (04b) reads the engine's memory with container_memory_bytes, so the
# gate works on Podman too. Podman has no top-level MemTotal: it reports it
# under Host. Below GRIDSS_MIN_MEM_GB the step is skipped and GRIDSS never
# starts, on Podman as on Docker; the Docker lines stay as they were. When no
# engine answers, the step warns and goes on.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome"
seed_reference "$GENOME_DIR"
# No step here checks the size, and each new content is read whole.
truncate -s 1000 "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta"
printf '@SQ\tSN:chr1\tLN:248956422\n' > "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.dict"
seed_sample "$GENOME_DIR" sample1
# GRIDSS needs the classic BWA index; the gate comes after that check.
REF="${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta"
for ext in amb ann bwt pac sa; do : > "${REF}.${ext}"; done

mkdir -p "${CASE_WORK}/engine-bin"
cat > "${CASE_WORK}/engine-bin/podman" <<'PODMAN'
#!/usr/bin/env bash
case "$*" in
  'info --format {{.MemTotal}}') exit 125 ;;
  'info --format {{.Host.MemTotal}}')
    [ -n "${PODMAN_BYTES:-}" ] || exit 125
    echo "$PODMAN_BYTES"; exit 0 ;;
esac
exec docker "$@"
PODMAN
chmod +x "${CASE_WORK}/engine-bin/podman"
export PATH="${CASE_WORK}/engine-bin:${PATH}"

gridss_started() { awk '/^run / && /gridss/ { found = 1 } END { exit !found }' "$FAKE_DOCKER_LOG"; }

# --- Podman with 4 GiB: skipped, GRIDSS never starts -------------------------
: > "$FAKE_DOCKER_LOG"
CONTAINER_ENGINE=podman PODMAN_BYTES=4294967296 \
  run_expect 0 podman-low-mem "${SCRIPTS}/04b-gridss.sh" sample1
output_has podman-low-mem '^SKIPPED: Podman has 4 GB of memory; GRIDSS needs 32 GB\.$'
output_has podman-low-mem 'Give Podman more memory, or set GRIDSS_MIN_MEM_GB to try with less\.'
output_lacks podman-low-mem 'could not read'
if gridss_started; then
  fail "GRIDSS was started although Podman has less memory than it needs"
fi

# --- Podman with 64 GiB passes the gate and GRIDSS starts --------------------
# The fake GRIDSS writes no VCF, so only the gate and the start are checked.
: > "$FAKE_DOCKER_LOG"
CONTAINER_ENGINE=podman PODMAN_BYTES=68719476736 \
  run_rc podman-enough "${SCRIPTS}/04b-gridss.sh" sample1
output_lacks podman-enough 'SKIPPED|could not read'
gridss_started || fail "GRIDSS did not start although Podman has 64 GiB"

# --- Podman that reports nothing: a warning, then GRIDSS starts -------------
: > "$FAKE_DOCKER_LOG"
CONTAINER_ENGINE=podman PODMAN_BYTES='' \
  run_rc podman-unknown "${SCRIPTS}/04b-gridss.sh" sample1
output_has podman-unknown "^WARNING: could not read Podman's memory limit; GRIDSS needs 32 GB\\.$"
gridss_started || fail "GRIDSS did not start after the warning"

# --- Docker: the same lines as before ---------------------------------------
: > "$FAKE_DOCKER_LOG"
FAKE_DOCKER_MEM_BYTES=17179869184 \
  run_expect 0 docker-low-mem "${SCRIPTS}/04b-gridss.sh" sample1
output_has docker-low-mem '^SKIPPED: Docker has 17 GB of memory; GRIDSS needs 32 GB\.$'
output_has docker-low-mem '^  Give Docker more memory, or set GRIDSS_MIN_MEM_GB to try with less\.$'
if gridss_started; then
  fail "GRIDSS was started although Docker has less memory than it needs"
fi

# --- Docker reporting 0 bytes: skipped, as before ----------------------------
: > "$FAKE_DOCKER_LOG"
FAKE_DOCKER_MEM_BYTES=0 \
  run_expect 0 docker-zero-mem "${SCRIPTS}/04b-gridss.sh" sample1
output_has docker-zero-mem '^SKIPPED: Docker has 0 GB of memory; GRIDSS needs 32 GB\.$'
output_lacks docker-zero-mem 'could not read'
if gridss_started; then
  fail "GRIDSS was started although Docker reports no memory"
fi
