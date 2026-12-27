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
  local work=$1 bcf=${2:-bcftools}
  [ -n "${OG_REQUIRED:-}" ] || return 0
  if [ "$bcf" = bcftools ] && ! command -v bcftools > /dev/null; then
    image_bcftools "$work"
    export PATH="${work}/pinned-bin:${PATH}"
  fi
  "$bcf" --version > /dev/null || { echo "FAIL: OG_REQUIRED is set and ${bcf} does not run" >&2; exit 1; }
}

# image_bcftools WORK: write WORK/pinned-bin/bcftools, which runs the bcftools of
# the image versions.env pins on the files under WORK. A container start takes
# longer than most calls, and a test makes hundreds. So on x86-64 Linux the
# program is copied out of the image with its libraries and its loader, and runs
# with no container. Elsewhere each call is a container.
image_bcftools() {
  local work=$1 image id root="${1}/pinned-image" bin="${1}/pinned-bin"
  # shellcheck source=../versions.env
  image=$(. "$(dirname "${BASH_SOURCE[0]}")/../versions.env" && printf %s "${BCFTOOLS_IMAGE:?}") || exit 1
  mkdir "$bin"
  if [ "$(uname -sm)" = "Linux x86_64" ]; then
    mkdir "$root"
    id=$(docker create "$image" true) || exit 1
    docker export "$id" | tar -xf - -C "$root" usr/local usr/lib usr/lib64 lib lib64 || { docker rm "$id" > /dev/null; exit 1; }
    docker rm "$id" > /dev/null
    cat > "${bin}/bcftools" <<BCF
#!/usr/bin/env bash
export LC_ALL=C BCFTOOLS_PLUGINS="${root}/usr/local/libexec/bcftools"
exec "${root}/lib64/ld-linux-x86-64.so.2" --library-path "${root}/usr/local/lib:${root}/usr/lib/x86_64-linux-gnu" \\
  "${root}/usr/local/bin/bcftools" "\$@"
BCF
  else
    cat > "${bin}/bcftools" <<BCF
#!/usr/bin/env bash
exec docker run --rm -i --network none -u "\$(id -u):\$(id -g)" -v "${work}:${work}" -w "\$PWD" "${image}" bcftools "\$@"
BCF
  fi
  chmod +x "${bin}/bcftools"
  "${bin}/bcftools" --version > /dev/null || { echo "FAIL: the bcftools of ${image} does not run" >&2; exit 1; }
}
