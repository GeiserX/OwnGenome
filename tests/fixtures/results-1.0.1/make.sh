#!/usr/bin/env bash
# Writes scripts.tar.gz beside this file: the step scripts of the release
# v1.0.1, as they are in its tag. folder.sh runs them to make a result folder
# as that release left it. The callability tables come from the checkout: they are
# large, and 1.0.1 recorded nothing about them.
# Needs the tag: git fetch origin tag v1.0.1.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
steps=(03a-gatk-haplotypecaller 03b-freebayes 03c-strelka2-germline 03d-octopus 16b-mosdepth)
top=$(git -C "$here" rev-parse --show-toplevel)
paths=(scripts/lib/common.sh scripts/lib/jvm-heap.sh versions.env assets/par_grch38.bed)
for s in "${steps[@]}"; do paths+=("scripts/${s}.sh"); done
git -C "$top" archive --format=tar v1.0.1 -- "${paths[@]}" | gzip -9n > "${here}/scripts.tar.gz"
