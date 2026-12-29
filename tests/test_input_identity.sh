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
# docker: every container call succeeds and does nothing; an index of the VEP file goes to stdout
printf '#!/bin/sh\ncase "$*" in *"bcftools index"*) echo index | gzip -c ;; esac\n' > "${WORK}/bin/docker"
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
  # Left by an earlier version: no record, no receipt, and og has not seen its input yet.
  rm -rf "${ANN%.vcf.gz}.run" "${ANN}.ogkey" "${ANN}.tbi.ogkey" "${S%/*}/.owngenome-upgrade" "${S}/.owngenome-upgrade"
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

# Step 05: the depth-filtered list counts only when step 15 made it from these Manta calls. Step 15's own copy of the calls,
# with the depth of each, says which ones it judged. duphold adds fields (GCF, DH*) and changes none of Manta's.
SEEN="${S}/duphold/p1_sv_duphold.vcf"
HEAD='##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tp1\n'
# sv [READS]: Manta's deletion at 100 and duplication at 500, with these split-read counts
sv() { printf '%b' "$HEAD"; printf 'chr20\t%s\t.\tA\t%s\t50\tPASS\t%s\tGT:PR\t0/1:%s\n' 100 '<DEL>' 'END=300;SVTYPE=DEL' "${1:-9,5}" 500 '<DUP>' 'END=900;SVTYPE=DUP' 8,4; }
judged() { sed -e '/^#/!s/\tGT:PR\t/;GCF=0.4\tGT:PR:DHFC:DHFFC:DHBFC\t/' -e '/^#/!s/$/:1:0.4:1/'; }
gz() { gzip -c > "$1"; : > "${1}.tbi"; }
sv | gz "$MANTA"; sv | judged > "$SEEN"; sv | judged | grep -v '<DUP>' | gz "$DUP"
touch -t 202601021000 "$MANTA"; touch -t 202601011000 "$DUP" "$SEEN"
is "step 05 takes the filtered list of these Manta calls" "$(step05)" p1_sv_filtered.vcf.gz
rm "${DUP}.tbi"; is "step 05 refuses a filtered list without its index" "$(step05)" diploidSV.vcf.gz; : > "${DUP}.tbi"
# Manta ran again and found one call more: the old list is a part of the new calls, and says nothing about the new one
sv | grep -v '<DUP>' | judged > "$SEEN"; touch -t 202601031000 "$DUP" "$SEEN"
is "step 05 refuses a list from before Manta found one call more" "$(step05)" diploidSV.vcf.gz
# The same calls from another BAM: other read counts, so the depth was judged on the other BAM
sv 7,7 | judged > "$SEEN"; is "step 05 refuses a list whose calls have other read counts" "$(step05)" diploidSV.vcf.gz
for was in 's/END=300/END=400/' 's/=DEL/=DUP/' 's/0\/1/1\/1/'; do
  sv | judged | sed "$was" > "$SEEN"; is "step 05 refuses a list of other calls (${was})" "$(step05)" diploidSV.vcf.gz
done
rm "$SEEN"; is "step 05 refuses a list without step 15's own copy of the calls" "$(step05)" diploidSV.vcf.gz
sv | judged > "$SEEN"; sv | judged | sed 's/END=300/END=400/' | gz "$DUP"
is "step 05 refuses a list with a call that is not Manta's" "$(step05)" diploidSV.vcf.gz
# Step 15 can reject every call. Its whole file without records is then the answer.
{ printf '%b' "$HEAD" | gzip -c; printf "\037\213\010\004\0\0\0\0\0\377\006\0\102\103\002\0\033\0\003\0\0\0\0\0\0\0\0\0"; } > "$DUP"   # with the end mark of BGZF
is "step 05 takes a filtered list in which no call is left" "$(step05)" p1_sv_filtered.vcf.gz
sv 7,7 | judged > "$SEEN"; is "step 05 refuses one of other calls" "$(step05)" diploidSV.vcf.gz; sv | judged > "$SEEN"
head -c 60 "$DUP" > "${WORK}/cut"; cp "${WORK}/cut" "$DUP"
is "step 05 refuses one that is cut short" "$(step05)" diploidSV.vcf.gz
# The pipeline publishes to sv_duphold/ and sv_filtered/, which step 05 does not read: Manta's calls, with a notice
mv "${S}/duphold" "${S}/sv_duphold"
is "step 05 takes Manta's calls in a folder of the pipeline" "$(step05)" diploidSV.vcf.gz
is "step 05 says so" "$({ bash "${REPO}/scripts/05-annotsv.sh" p1 2>/dev/null || true; } | grep -c "NOTE: no duphold-filtered calls" || true)" 1
mv "${S}/sv_duphold" "${S}/duphold"
# Without a source there is nothing to compare with: the file is used, and the step says that it was not checked
sv | judged | gz "$DUP"; rm "$MANTA"
is "step 05 takes the filtered list when Manta's file is gone" "$(step05)" p1_sv_filtered.vcf.gz
unchecked() { grep -c 'NOTE.*not checked' || true; }
is "step 05 says that it was not checked" "$({ bash "${REPO}/scripts/05-annotsv.sh" p1 2>/dev/null || true; } | unchecked)" 1
rm -f "$VEP" "${VEP%.gz}"
is "steps 23 and 31 say so without the VEP output" "$( (. "${REPO}/scripts/lib/common.sh"; ANNOTATED_VCF=$ANN VEP_VCF="${VEP%.gz}" VEP_VCF_GZ=$VEP
  . "${REPO}/scripts/lib/clinical-input.sh"; select_clinical_input x) | unchecked)" 1
[ "$FAILS" -eq 0 ]
