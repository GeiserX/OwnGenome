#!/usr/bin/env bash
# Optional, whole-cell reference. Never run this from a page or per finding.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
out=${1:-"$here/../assets"}
url=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3314nnn/GSM3314363/suppl/GSM3314363_gm12878_05.tar.gz
archive=4b1297d1fc4a4bd28ae2b16b2299668ee6d7599a19570841708bf5cb5542fb4e
derived=69e5069ce52724035d3752d4aba3632da2f5aef2f8f76a4ed74120afc6ec3eab
check_digest() {
  node -e '
    const digest = require("node:crypto").createHash("sha256");
    digest.update(require("node:fs").readFileSync(process.argv[1]));
    if (digest.digest("hex") !== process.argv[2]) {
      console.error("Cell model checksum mismatch. Nothing installed.");
      process.exit(1);
    }
  ' "$1" "$2"
}
tmp=$(mktemp -d "$out/.cell.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
curl --fail --silent --show-error --location --proto '=https' --proto-redir '=https' \
  --max-time 300 --max-filesize 24000000 "$url" -o "$tmp/cell.tar.gz"
check_digest "$tmp/cell.tar.gz" "$archive"
tar -xOzf "$tmp/cell.tar.gz" gm12878_05.3dg.gz | gzip -dc | node "$here/territories.cjs" > "$tmp/cell.json"
check_digest "$tmp/cell.json" "$derived"
mv "$tmp/cell.json" "$out/territories.json"
echo "Installed the local GM12878 reference model. Keep it out of distributed sites."
