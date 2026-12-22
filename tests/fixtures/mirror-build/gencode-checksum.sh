#!/usr/bin/env bash
# gencode-checksum.sh OUT: the source of build:gencode-checksum in
# tests/fixtures/mirrors.tsv. og setup reads the md5 of GENCODE's GTF from the
# release's MD5SUMS at EBI. When it cannot, it uses the GTF in the downloads
# folder only if this file, which it writes after a checked download, is beside
# it (saved_checksum in rust/crates/og-setup/src/fetch.rs). The md5 is the one
# MD5SUMS of GENCODE release 50 gives for gencode.v50.basic.annotation.gtf.gz;
# a new GENCODE_RELEASE needs both rows changed.
set -euo pipefail
[ "$#" -eq 1 ] || { echo "usage: $0 OUT" >&2; exit 2; }
echo "md5 11e77cf1d4b78b43f57d608e3f7f2202" > "$1"
