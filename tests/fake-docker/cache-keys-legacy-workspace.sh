#!/usr/bin/env bash
# An old workspace has no proof of its inputs. Reconfigure it even when
# its launcher is present. A finished workflow cannot recreate lost calls.
# Use the current caller fixtures without the general skip loop.
# shellcheck disable=SC2034  # read by the sourced script
SPECS=()
# shellcheck source=cache-keys-step-skips.sh
. "${REPO_ROOT:?}/tests/fake-docker/cache-keys-step-skips.sh"

legacy() {
  local name=$1 script=$2 dir=$3 result=$4
  local work="${G}/sample1/${dir}" label
  mkdir -p "$work"
  printf 'old launcher\n' > "$work/runWorkflow.py"
  for label in first missing; do
    : > "$FAKE_DOCKER_LOG"
    run_expect 0 "$name-$label" "${SCRIPTS}/$script" sample1
    output_lacks "$name-$label" 'resuming it'
    ran ' --runDir ' || fail "$name-$label: did not configure"
    ran '/runWorkflow.py ' || fail "$name-$label: did not call"
    [ -s "$work/runWorkflow.py.ogkey" ] || fail "$name-$label: missing launcher receipt"
    [ -s "$work/$result.ogkey" ] || fail "$name-$label: missing result receipt"
    : > "$FAKE_DOCKER_LOG"
    run_expect 0 "$name-$label-again" "${SCRIPTS}/$script" sample1
    output_has "$name-$label-again" "$VERIFIED|$NOT_READ"
    if ran ' --runDir |/runWorkflow.py '; then fail "$name-$label: ran on a hit"; fi
    if [ "$label" = first ]; then rm "$work/$result"; fi
  done
}
legacy strelka 03c-strelka2-germline.sh vcf_strelka2 results/variants/variants.vcf.gz
legacy manta 04-manta.sh manta results/variants/diploidSV.raw.vcf.gz
