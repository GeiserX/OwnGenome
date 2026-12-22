#!/usr/bin/env bash
# A step by hand decides whether an earlier result belongs to its input by the
# calls in the files, never by their times. A cached pipeline run in link mode
# puts input A's files back with their old time, so input B's results, made
# later, look newer. The real steps 05, 23, 30 and 31 run up to that decision.
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
export GENOME_DIR="${WORK}/genome"
S="${GENOME_DIR}/p1"
mkdir -p "$S"/{vep,duphold,manta/results/variants} "${WORK}/bin"
FAILS=0
is() { if [ "$2" = "$3" ]; then echo "ok:   $1"; else echo "FAIL: ${1}: got '${2}', want '${3}'"; FAILS=$((FAILS + 1)); fi; }

# vcf FILE POS [INFO ["QUAL FILTER FORMAT CALL" [NAME]]]: one call at POS, in FILE and with an index beside it
vcf() {
  local q f k c; IFS=" " read -r q f k c <<< "${4:-50 PASS GT:GQ 0/1:90}"
  printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\nchr20\t%s\t.\tA\tG\t%s\t%s\t%s\t%s\t%s\n' \
    "${5:-p1}" "$2" "$q" "$f" "${3:-CSQ=G|HIGH}" "$k" "$c" | gzip -c > "$1"
  : > "${1}.tbi"
}
VEP="${S}/vep/p1_vep.vcf.gz" ANN="${S}/vep/p1_annotated.vcf.gz"
MANTA="${S}/manta/results/variants/diploidSV.vcf.gz" DUP="${S}/duphold/p1_sv_filtered.vcf.gz"
# docker: every container call succeeds and does nothing
printf '#!/bin/sh\nexit 0\n' > "${WORK}/bin/docker"
chmod +x "${WORK}/bin/docker"
export PATH="${WORK}/bin:${PATH}"

# Without score files step 30 ends with a copy of its input: "made again" is that copy, from a step that ended well.
step30() { local out rc=0; out=$(bash "${REPO}/scripts/30-vcfanno.sh" p1 2>&1) || rc=$?
  case "${rc} ${out}" in
    "0 "*"Output already exists"*) echo kept ;;
    "0 "*"Copying VEP output as-is"*) if cmp -s "$VEP" "$ANN"; then echo "made again"; else echo "ended without its file"; fi ;;
    *) echo "failed: ${rc} $(tail -n 1 <<< "$out")" ;;
  esac; }
picks() { # the file steps 23 and 31 take
  (. "${REPO}/scripts/lib/common.sh"; ANNOTATED_VCF=$ANN VEP_VCF="${VEP%.gz}" VEP_VCF_GZ=$VEP
    . "${REPO}/scripts/lib/clinical-input.sh"; select_clinical_input x > /dev/null; echo "${INPUT##*/}")
}
step05() { { bash "${REPO}/scripts/05-annotsv.sh" p1 2>/dev/null || true; } | sed -n 's/^Input: .*\///p'; }

# A's own result, with an older time than its input: the time does not count
vcf "$VEP" 7000; vcf "$ANN" 7000 'CADD_PHRED=30;CSQ=G|HIGH'
touch -t 202601021000 "$VEP"; touch -t 202601011000 "$ANN"
is "steps 23 and 31 take the scores of the same calls" "$(picks)" p1_annotated.vcf.gz
is "step 30 keeps its file of the same calls" "$(step30)" kept
# B's result, made later than A's file, which a cached run has put back
b() { vcf "$ANN" 9000 'CADD_PHRED=30;CSQ=G|HIGH'; touch -t 202601031000 "$ANN"; }
b; is "steps 23 and 31 refuse a newer file of another input" "$(picks)" p1_vep.vcf.gz
is "step 30 replaces a newer file of another input" "$(step30)" "made again"
# The same calls with another VEP annotation
vcf "$ANN" 7000 'CSQ=G|LOW'; touch -t 202601031000 "$ANN"
is "steps 23 and 31 refuse an older annotation of the same calls" "$(picks)" p1_vep.vcf.gz
# The same genotypes, called again: another filter, quality or format, and another name in the header
while IFS="|" read -r what call name; do
  vcf "$VEP" 7000 "" "50.04 LowQual GT:GQ 0/1:5" p1; vcf "$ANN" 7000 "CADD_PHRED=30;CSQ=G|HIGH" "$call" "$name"; touch -t 202601031000 "$ANN"
  is "steps 23 and 31 refuse an annotation of calls with ${what}" "$(picks)" p1_vep.vcf.gz
  is "step 30 replaces an annotation of calls with ${what}" "$(step30)" "made again"
done <<< "another filter|50 PASS GT:GQ 0/1:5|p1
another genotype quality|50 LowQual GT:GQ 0/1:90|p1
other format fields|50 LowQual GT:DP 0/1:5|p1
another sample name|50 LowQual GT:GQ 0/1:5|p2"
# vcfanno writes QUAL with one decimal, so QUAL alone says nothing: 50.04 and 99.99 come back as 50 and 100
for q in "50.04 50" "99.99 100"; do
  vcf "$VEP" 7000 "" "${q% *} PASS GT:GQ 0/1:5"; vcf "$ANN" 7000 "CSQ=G|HIGH;CADD_PHRED=30" "${q#* } PASS GT:GQ 0/1:5"
  is "step 30 keeps its own output, with QUAL ${q% *} written as ${q#* }" "$(step30)" kept
done
vcf "$VEP" 7000
# Cut short, and with no call: nothing to compare is never "the same"
b; head -c 40 "$VEP" > "${VEP}.cut"; cp "${VEP}.cut" "$ANN"; rm "${VEP}.cut"
is "a file cut short is refused" "$(picks)" p1_vep.vcf.gz
is "step 30 replaces a file cut short" "$(step30)" "made again"
vcf "$VEP" 7000 DP=30; vcf "$ANN" 7000 DP=30
is "a file without the VEP annotation is refused" "$(picks)" p1_vep.vcf.gz
is "step 30 replaces a file without the VEP annotation" "$(step30)" "made again"
vcf "$VEP" 7000; vcf "$ANN" 7000; rm "${ANN}.tbi"
is "step 30 replaces a file without its index" "$(step30)" "made again"

# Step 05: the depth-filtered list is a part of Manta's calls, or it is not used
vcf "$MANTA" 100 SVTYPE=DEL; gzip -cd "$MANTA" | awk '{ print } END { print "chr20\t200\t.\tA\tG\t50\tPASS\tSVTYPE=DUP\tGT\t0/1" }' | gzip -c > "${WORK}/two"; mv "${WORK}/two" "$MANTA"
vcf "$DUP" 100 'SVTYPE=DEL;X=1'; touch -t 202601021000 "$MANTA"; touch -t 202601011000 "$DUP"
is "step 05 takes the filtered list of these Manta calls" "$(step05)" p1_sv_filtered.vcf.gz
vcf "$DUP" 900 SVTYPE=DEL; touch -t 202601031000 "$DUP"
is "step 05 refuses a newer filtered list of another input" "$(step05)" diploidSV.vcf.gz
vcf "$DUP" 100 SVTYPE=DEL; rm "${DUP}.tbi"
is "step 05 refuses a filtered list without its index" "$(step05)" diploidSV.vcf.gz
# A symbolic allele does not say where a structural variant ends, nor always its type
for was in "END=500;SVTYPE=DEL" "END=900;SVTYPE=DUP"; do
  vcf "$MANTA" 100 "END=900;SVTYPE=DEL"; vcf "$DUP" 100 "$was" "50 PASS GT:DHFFC 0/1:0.4"
  is "step 05 refuses a filtered list with ${was} for END=900;SVTYPE=DEL" "$(step05)" diploidSV.vcf.gz
done
vcf "$DUP" 100 "SVTYPE=DEL;END=900;GCF=0.4" "50 PASS GT:DHFFC 0/1:0.4"
is "step 05 takes the filtered list with the fields duphold adds" "$(step05)" p1_sv_filtered.vcf.gz
# Step 15 can reject every call. Its whole file without records is then the answer, when Manta's file is not newer.
vcf "$MANTA" 100 SVTYPE=DEL; touch -t 202601021000 "$MANTA"
none() { { printf "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp1\n" | gzip -c
  printf "\037\213\010\004\0\0\0\0\0\377\006\0\102\103\002\0\033\0\003\0\0\0\0\0\0\0\0\0"; } > "$DUP"; touch -t "$1" "$DUP"; }   # with the end mark of BGZF
none 202601031000; is "step 05 takes a filtered list in which no call is left" "$(step05)" p1_sv_filtered.vcf.gz
none 202601011000; is "step 05 refuses one that is older than the calls of Manta" "$(step05)" diploidSV.vcf.gz
none 202601031000; head -c 60 "$DUP" > "${WORK}/cut"; cp "${WORK}/cut" "$DUP"
is "step 05 refuses one that is cut short" "$(step05)" diploidSV.vcf.gz
[ "$FAILS" -eq 0 ]
