#!/usr/bin/env bash
# na12878-header-cram.sh OUT: the source of build:na12878-header-cram in
# tests/fixtures/mirrors.tsv. OUT becomes a CRAM with the header of the 1000
# Genomes 30x NA12878 alignment (docs/quick-test.md) and no reads: 3,366 @SQ
# lines, 95 KB. The SAMTOOLS_HTTPS_IMAGE smoke row reads it over https from
# the fixture release instead of the 16 GB file at EBI.
#
# The same input gives the same bytes:
#   - the image is pinned by digest here, not through versions.env, so a
#     samtools or htslib update cannot change the output under the pin;
#   - --no-PG on both steps keeps samtools from adding its own @PG line,
#     which holds the command line;
#   - htslib writes the output's file name into the CRAM file definition
#     (bytes 7 to 26), so the name inside the container is fixed.
# Only publish (scripts/ci/mirror.sh, in build-fixture) runs this; it holds
# OUT to the sha256 of the row.
set -euo pipefail
[ "$#" -eq 1 ] || { echo "usage: $0 OUT" >&2; exit 2; }
out=$1
image="quay.io/biocontainers/samtools:1.25--h9dcdb79_0@sha256:d9652375d1cccafca56738b2c7c4fe6c5234dd798af3c3874f96f5f49f92c8a1"
src="https://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239334/NA12878.final.cram"
# Under the home folder, not mktemp's /tmp: a docker VM on macOS mounts only
# the home folder.
work=$(mktemp -d "${MIRROR_BUILD_TMP:-${TMPDIR:-/tmp}}/header-cram.XXXXXX")
trap 'rm -rf "$work"' EXIT
docker run --rm --user "$(id -u):$(id -g)" -v "${work}:/out" -w /out "$image" sh -c \
  "samtools view -H --no-PG '${src}' > header.sam && samtools view -C --no-PG -o NA12878.header.cram header.sam"
[ "$(grep -c '^@SQ' "${work}/header.sam")" -eq 3366 ] || { echo "ERROR: ${src} gave a header without 3,366 @SQ lines" >&2; exit 1; }
mv "${work}/NA12878.header.cram" "$out"
