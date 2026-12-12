#!/usr/bin/env bash
# Real STRANGER module and step 9b with the same synthetic Stranger output.
# OG points to the host binary. Only the external annotator and Docker are faked.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
export GENOME_DIR=$d OG=${OG:-$root/bin/og} PATH="$d/bin:$PATH"
mkdir -p "$d/bin" "$d/lib/site-packages/stranger/resources" "$d/X/expansion_hunter"
cd "$d"
ln -s "$OG" bin/og
cat >bin/stranger <<'SH'
#!/bin/bash
cat "$3"
SH
cat >bin/docker <<'SH'
#!/usr/bin/env bash
set -eu
while (($#)); do
    case $1 in
        /pgp-bin/og) shift; exec "$OG" "${@//\/genome\//$GENOME_DIR/}" ;;
        stranger|sh) cat "$GENOME_DIR/X/expansion_hunter/X_eh.vcf"; exit ;;
    esac
    shift
done
exit 1
SH
chmod +x bin/{docker,stranger}
cat >check.nf <<NF
include { STRANGER } from '$root/modules/local/stranger/main'
workflow {
    STRANGER(tuple([id:'X'], file('input.vcf')), file('sizing.json'))
}
NF
cat >nextflow.config <<'NF'
process.container = 'fixture:1'
params.outdir = 'results'
params.publish_dir_mode = 'copy'
NF
echo '[{"LocusId":"PABPN1","ReferenceRegion":"14:23321472-23321502","LocusStructure":"(GCN)*","NormalMax":10,"PathologicMin":11}]' >lib/site-packages/stranger/resources/variant_catalog_grch38.json
for mode in extracted matched override; do
    rm -f X/expansion_hunter/X_eh_stranger.vcf results/X/expansion_hunter/X_eh_stranger.vcf
    unset STRANGER_REPEATS
    if [[ $mode == extracted ]]; then
        echo '[{"LocusId":"PABPN1","ReferenceRegion":"14:23321472-23321490","LocusStructure":"(GCG)*"}]' >sizing.json
        info='END=23321490;REF=6;RL=18;RU=GCG'
    else
        cp lib/site-packages/stranger/resources/variant_catalog_grch38.json sizing.json
        info='END=23321502;REF=10;RL=30;RU=GCN'
    fi
    if [[ $mode == override ]]; then
        sed 's/23321502/23321490/;s/GCN/GCG/' sizing.json >override.json
        export STRANGER_REPEATS="$d/override.json"
    fi
    printf '##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr14\t23321472\t.\tG\t<STR9>\t.\tPASS\t%s;VARID=PABPN1;REPID=PABPN1;STR_STATUS=normal;STR_NORMAL_MAX=10;STR_PATHOLOGIC_MIN=11\n' "$info" >input.vcf
    cp input.vcf X/expansion_hunter/X_eh.vcf
    cp sizing.json X/expansion_hunter/X_eh_catalog.json
    bash "$root/scripts/09b-stranger.sh" X >step.log
    if [[ $mode != override ]]; then
        nextflow run check.nf >run.log
        cmp X/expansion_hunter/X_eh_stranger.vcf results/X/expansion_hunter/X_eh_stranger.vcf
    fi
    if [[ $mode == matched ]]; then
        grep -q ';STR_STATUS=normal;' X/expansion_hunter/X_eh_stranger.vcf
    else
        grep -q ';STR_SCALE_MISMATCH' X/expansion_hunter/X_eh_stranger.vcf || { echo "FAIL: $mode retained incompatible grade"; exit 1; }
        ! grep -q ';STR_STATUS=' X/expansion_hunter/X_eh_stranger.vcf || exit 1
    fi
    echo "PASS $mode"
done
