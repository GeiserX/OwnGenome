# shellcheck shell=bash
# Sourced by the tests that check a bcftools command by its effect.
#
# pinned_bcftools WORK [COMMAND]: with OG_REQUIRED set (the og-musl job of
# guard.yml, which has Docker and no bcftools), put a bcftools on PATH that
# runs the image versions.env pins, on the files under WORK. A test that uses
# the BCFTOOLS its caller names passes it as COMMAND: that one is then used,
# and Docker is not needed. A test that runs the bcftools on PATH passes none.
# With OG_REQUIRED a bcftools that does not run stops the test. Without it
# nothing changes: a test with no bcftools leaves that part out and says so.
pinned_bcftools() {
  local work=$1 bcf=${2:-bcftools} image
  [ -n "${OG_REQUIRED:-}" ] || return 0
  if [ "$bcf" = bcftools ] && ! command -v bcftools > /dev/null; then
    # shellcheck source=../versions.env
    image=$(. "$(dirname "${BASH_SOURCE[0]}")/../versions.env" && printf %s "${BCFTOOLS_IMAGE:?}") || exit 1
    mkdir "${work}/pinned-bin"
    cat > "${work}/pinned-bin/bcftools" <<BCF
#!/usr/bin/env bash
exec docker run --rm -i --network none -u "\$(id -u):\$(id -g)" -v "${work}:${work}" -w "\$PWD" "${image}" bcftools "\$@"
BCF
    chmod +x "${work}/pinned-bin/bcftools"
    export PATH="${work}/pinned-bin:${PATH}"
  fi
  "$bcf" --version > /dev/null || { echo "FAIL: OG_REQUIRED is set and ${bcf} does not run" >&2; exit 1; }
}
