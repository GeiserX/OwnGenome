#!/usr/bin/env bash
# Step 13 (VEP) reads one ClinVar release from start to end, whatever a refresh
# does to the shared files in clinvar/ meanwhile:
#   - a refresh published before any engine call of the run, with and without
#     step 06's normalised copy: the file and the index each call reads are both
#     of the release the step started with;
#   - a refresh that ends between two of the step's links: both are taken again,
#     of the new release;
#   - a refresh still going on after the links are made: the step stops on the
#     marker before any engine starts;
#   - files that change at every look: the step stops and says so;
#   - the links are gone after a run that ends and after one that fails, and a
#     folder left by a killed run is replaced.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
export C="${GENOME_DIR}/clinvar"
export P="${C}/clinvar_pathogenic_chr.vcf.gz"
export NORM="${C}/clinvar_pathogenic_chr.norm.vcf.gz"
V="${GENOME_DIR}/sample1/vep"
seed_reference "$GENOME_DIR"
seed_sample "$GENOME_DIR" sample1
mkdir -p "$C" "${GENOME_DIR}/vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38"
echo "species homo_sapiens" > "${GENOME_DIR}/vep_cache/homo_sapiens/${VEP_CACHE_RELEASE}_GRCh38/info.txt"
touch -t 202001010000 "${GENOME_DIR}/reference/GRCh38_no_alt_analysis_set.fasta.fai"
use_output_hook
SEEN="${CASE_WORK}/seen"
COUNT="${CASE_WORK}/count"
export SEEN COUNT

# refresh RELEASE [open]: what setup.sh --refresh clinvar does, in its order:
# the marker, step 06's copy gone, the VCF, the index, the marker gone (open: not yet).
cat > "${CASE_WORK}/refresh" <<'SH'
#!/usr/bin/env bash
set -euo pipefail
: > "${C}/.refresh-incomplete"
rm -f "$NORM" "${NORM}.tbi"
for f in "$P" "${P}.tbi"; do echo "$1" > "${f}.new"; mv -f "${f}.new" "$f"; done
[ "${2:-}" = open ] || rm -f "${C}/.refresh-incomplete"
SH
# The engine hook: REFRESH_AT is the engine call before which the refresh runs.
# Every ClinVar file a call names must be there and of one release with its index.
cat > "${CASE_WORK}/hook" <<'SH'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
n=$(($(cat "$COUNT") + 1)); echo "$n" > "$COUNT"
[ "$n" != "${REFRESH_AT:-}" ] || "${CASE_WORK}/refresh" new
while IFS= read -r f; do
  h=$(host_path "$f")
  # The step's own normalised copy is written by the call that names it.
  case "$f" in *.norm.tmp.vcf.gz) [ "${2:-}" != vep ] || echo "vep own copy" >> "$SEEN"; continue ;; esac
  printf '%s %s %s\n' "$([ "${2:-}" = vep ] && echo vep || echo norm)" \
    "$(cat "$h" 2>/dev/null || echo gone)" "$(cat "${h}.tbi" 2>/dev/null || echo gone)" >> "$SEEN"
done < <(printf '%s\n' "$*" | grep -oE "/genome/[^ ',]*clinvar_pathogenic[^ ',]*\.vcf\.gz" | sort -u)
if [ "${2:-}" = vep ] && [ -n "${VEP_FAILS:-}" ]; then exit 1; fi
exec "${CASE_WORK}/hook-outputs" "$@"
SH
chmod +x "${CASE_WORK}/refresh" "${CASE_WORK}/hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/hook"

# install COPY: the old release, with step 06's copy when COPY is norm.
install() {
  rm -f "${C:?}"/* "${C}/.refresh-incomplete"
  echo old > "$P"; echo old > "${P}.tbi"
  touch -t 202101010000 "$P" "${P}.tbi"
  [ "$1" != norm ] || { echo old > "$NORM"; echo old > "${NORM}.tbi"; }
  echo 0 > "$COUNT"
  : > "$SEEN"
  : > "$FAKE_DOCKER_LOG"
}
links_gone() { [ -z "$(find "$V" -name '*clinvar*')" ] || fail "$1 left $(find "$V" -name '*clinvar*')"; }
no_engine() { [ "$(cat "$COUNT")" -eq 0 ] || fail "$1 started an engine"; }

# --- a refresh before each engine call in turn --------------------------------------------
for copy in norm none; do
  install "$copy"
  REFRESH_AT=none run_expect 0 "count-${copy}" "${SCRIPTS}/13-vep-annotation.sh" sample1
  calls=$(cat "$COUNT")
  [ "$calls" -ge 5 ] || fail "step 13 made ${calls} engine calls"
  if [ "$copy" = norm ]; then want='vep old old'; else want=$'norm old old\nvep own copy'; fi
  [ "$(cat "$SEEN")" = "$want" ] || fail "${copy}: without a refresh the calls read '$(cat "$SEEN")', expected '${want}'"
  for at in $(seq 1 "$calls"); do
    install "$copy"
    REFRESH_AT=$at run_expect 0 "refresh-${copy}-${at}" "${SCRIPTS}/13-vep-annotation.sh" sample1
    [ "$(cat "$P")" = new ] || fail "the refresh before call ${at} did not run"
    [ "$(cat "$SEEN")" = "$want" ] ||
      fail "${copy}, a refresh before call ${at}: the calls read (VCF, index) '$(cat "$SEEN")', expected '${want}'"
    links_gone "refresh-${copy}-${at}"
  done
done

# --- a refresh while the step takes its links ---------------------------------------------
# ln runs ON_LN after it made its link number LN_AT (each: at every link).
mkdir -p "${CASE_WORK}/ln-bin"
cat > "${CASE_WORK}/ln-bin/ln" <<SH
#!/usr/bin/env bash
$(command -v ln) "\$@" || exit
case "\$*" in *"/clinvar/clinvar_pathogenic"*) ;; *) exit 0 ;; esac
n=\$((\$(cat "${CASE_WORK}/ln-count") + 1)); echo "\$n" > "${CASE_WORK}/ln-count"
case "\$LN_AT" in each) "${CASE_WORK}/refresh" "new\$n" ;; "\$n") "${CASE_WORK}/refresh" new \$LN_OPEN ;; esac
SH
chmod +x "${CASE_WORK}/ln-bin/ln"
linked() {  # linked NAME LN_AT [open]
  echo 0 > "${CASE_WORK}/ln-count"
  PATH="${CASE_WORK}/ln-bin:${PATH}" LN_AT=$2 LN_OPEN=${3:-} run_rc "$1" "${SCRIPTS}/13-vep-annotation.sh" sample1
  [ "$(cat "${CASE_WORK}/ln-count")" -gt 0 ] || fail "$1: the step made no link"
}
for at in 1 2 3 4; do
  install norm
  linked "ends-after-link-${at}" "$at"
  expect_rc "ends-after-link-${at}" 0
  [ "$(cat "$SEEN")" = $'norm new new\nvep own copy' ] ||
    fail "a refresh that ended after link ${at}: the calls read '$(cat "$SEEN")', expected the new release"
  install norm
  linked "open-after-link-${at}" "$at" open
  expect_rc "open-after-link-${at}" 1
  output_has "open-after-link-${at}" 'ClinVar refresh is incomplete.*--refresh clinvar'
  no_engine "open-after-link-${at}"
  links_gone "open-after-link-${at}"
done
install none
linked always each
expect_rc always 1
output_has always 'ERROR: .*clinvar_pathogenic_chr\.vcf\.gz or its index changed each time'
no_engine always
links_gone always

# --- what a run leaves --------------------------------------------------------------------
install norm
mkdir -p "${V}/sample1.clinvar.tmp"
echo killed > "${V}/sample1.clinvar.tmp/clinvar_pathogenic_chr.vcf.gz"
VEP_FAILS=1 run_rc vep-fails "${SCRIPTS}/13-vep-annotation.sh" sample1
[ "$RC" -ne 0 ] || fail "step 13 exited 0 although vep failed"
[ "$(cat "$SEEN")" = 'vep old old' ] || fail "after a killed run the calls read '$(cat "$SEEN")'"
links_gone vep-fails
[ "$(cat "$P") $(cat "$NORM")" = 'old old' ] || fail "step 13 changed the shared ClinVar files"
echo "PASS: step 13 reads one ClinVar release from start to end"
