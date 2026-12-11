#!/usr/bin/env bash
# Step 48 writes Exomiser's own HTML report back with the unknown-sex note.
# Exomiser lists X-linked recessive ranks in its HTML report, which step 48
# points to; with no sex known it scored a heterozygous chrX call as if
# hemizygous. The hook runs og exomiser prepare and report for real on the
# host (bin/og; the Guard fake-docker job builds it into bin/.og) and plays
# Exomiser: a variants TSV with an X-linked recessive rank on a heterozygous
# call (DMD), a dominant one (GENEB) and an X-linked recessive rank past the
# table's top 10 (OTC, rank 12), and a cut-down HTML report as Exomiser's
# 15.1.0 template renders it.
#   1. No sex: the HTML report gets one note after <body> that names DMD and
#      OTC with the caveat, not GENEB; the rest of it is Exomiser's.
#   2. The step again: still one note.
#   3. A woman (the step's second argument): the HTML report is Exomiser's,
#      byte for byte (the control that the note follows the sex).
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
# shellcheck source=../../versions.env
. "${REPO_ROOT}/versions.env"

export GENOME_DIR="${CASE_WORK}/genome"
G=$GENOME_DIR
seed_reference "$G"
seed_sample "$G" sample1
use_output_hook   # writes host-path.sh, which the hook below reads
"${REPO_ROOT}/bin/og" version > /dev/null || fail "og does not run here: build it into bin/.og (rust/og.sh, the Guard fake-docker job does)"
# A one-sample VCF og exomiser prepare can read.
printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\nchrX\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n' \
  | gzip -c > "${G}/sample1/vcf/sample1.vcf.gz"
EX="${G}/reference/exomiser-${EXOMISER_DATA_VERSION}"
mkdir -p "${EX}/2602_phenotype" "${EX}/2602_hg38"

# Exomiser's HTML report, cut down from its 15.1.0 template (results.html).
NATIVE="${CASE_WORK}/native.html"
cat > "$NATIVE" <<'HTML'
<!DOCTYPE html>
<html lang="es" xmlns="http://www.w3.org/1999/xhtml">
<head>
    <title>The Exomiser - A Tool to Annotate and Prioritise Whole-Exome Sequencing Data</title>
    <meta charset="utf-8"/>
</head>
<body>
    <div id="content">
        <div class="accordion-item mb-1 mt-1"><h2>DMD</h2><span>X_RECESSIVE</span></div>
        <div class="accordion-item mb-1 mt-1"><h2>GENEB</h2><span>AUTOSOMAL_DOMINANT</span></div>
        <div class="accordion-item mb-1 mt-1"><h2>OTC</h2><span>X_RECESSIVE</span></div>
    </div>
</body>
</html>
HTML
export NATIVE

cat > "${CASE_WORK}/tools-hook" <<'HOOK'
#!/usr/bin/env bash
set -euo pipefail
. "${CASE_WORK:?}/host-path.sh"
shift   # the image
case " $* " in
  *" /pgp-bin/og exomiser "*)
    # og, with the container paths mapped to the host.
    shift 2   # /pgp-bin/og exomiser
    args=()
    for a in "$@"; do
      case "$a" in
        /*) args+=("$(host_path "$a")") ;;
        *) args+=("$a") ;;
      esac
    done
    exec "${REPO_ROOT}/bin/og" exomiser "${args[@]}" ;;
  *" analyse "*)
    # Exomiser: its variants TSV and HTML report beside the analysis.
    prev=""
    for a in "$@"; do [ "$prev" = --analysis ] && dir=$(dirname "$(host_path "$a")"); prev=$a; done
    cols='#RANK GENE_SYMBOL MOI P-VALUE EXOMISER_GENE_COMBINED_SCORE EXOMISER_GENE_PHENO_SCORE EXOMISER_GENE_VARIANT_SCORE CONTRIBUTING_VARIANT CONTIG START REF ALT GENOTYPE FUNCTIONAL_CLASS HGVS EXOMISER_ACMG_CLASSIFICATION EXOMISER_ACMG_EVIDENCE EXOMISER_ACMG_DISEASE_ID EXOMISER_ACMG_DISEASE_NAME CLINVAR_PRIMARY_INTERPRETATION CLINVAR_STAR_RATING MAX_FREQ_SOURCE MAX_FREQ'
    row() { printf '%s\t%s\t%s\t0.01\t0.9\t0.9\t1.0\t1\t%s\t%s\tA\tG\t0/1\tstop_gained\t\t\t\t\t\t\t\t\t\n' "$1" "$2" "$3" "$4" "$5"; }
    {
      echo "$cols" | tr ' ' '\t'
      row 1 DMD XR X 100
      row 2 GENEB AD 1 100
      for r in 3 4 5 6 7 8 9 10 11; do row "$r" "AD${r}" AD 1 "${r}00"; done
      row 12 OTC XR X 300
    } > "${dir}/sample1_exomiser.variants.tsv"
    cp "$NATIVE" "${dir}/sample1_exomiser.html" ;;
  *) exec "${CASE_WORK}/hook-outputs" image "$@" ;;
esac
HOOK
chmod +x "${CASE_WORK}/tools-hook"
export FAKE_DOCKER_RUN_HOOK="${CASE_WORK}/tools-hook"

X="${G}/sample1/exomiser"
HTML="${X}/sample1_exomiser.html"
NOTE='<!-- og exomiser report: X-linked recessive ranks without the sex -->'
notes() { grep -cF -- "$NOTE" "$HTML" || true; }

# --- 1. no sex: one note, DMD and OTC named ---------------------------------------------
HPO=HP:0001250 run_expect 0 no-sex "${SCRIPTS}/48-exomiser.sh" sample1
output_has no-sex "Sex: unknown"
docker_log_has "/pgp-bin/og exomiser report .* --html [^ ]*/sample1_exomiser\\.html --html-out [^ ]*/sample1_exomiser\\.html" \
  "step 48 did not hand Exomiser's HTML report to og exomiser report"
[ "$(notes)" = 1 ] || fail "Exomiser's HTML report has $(notes) unknown-sex notes, expected 1"
awk '/<body>/ {getline; exit !(index($0, "<!-- og exomiser report:") == 1)}' "$HTML" || fail "the note is not right after <body>"
grep -q '<li>Rank 1, DMD: The sex was not given, so a heterozygous chrX call was scored as if hemizygous' "$HTML" \
  || fail "the note does not name DMD with the caveat"
grep -q '<li>Rank 12, OTC: The sex was not given' "$HTML" || fail "the note does not name OTC, past the table's top 10"
if grep -q '<li>Rank 2, GENEB' "$HTML"; then fail "the note names the dominant rank"; fi
if awk -F'\t' 'NR > 1 {print $2}' "${X}/sample1_exomiser_top.tsv" | grep -qx OTC; then fail "OTC is in the top table, so the case does not test the ranks past it"; fi
sed '/^<!-- og exomiser report:/,/^<!-- \/og exomiser report -->$/d' "$HTML" | cmp -s - "$NATIVE" \
  || fail "apart from the note, the HTML report is not Exomiser's"

# --- 2. again: one note -------------------------------------------------------------------
HPO=HP:0001250 run_expect 0 no-sex-again "${SCRIPTS}/48-exomiser.sh" sample1
[ "$(notes)" = 1 ] || fail "after a second run Exomiser's HTML report has $(notes) notes, expected 1"

# --- 3. a woman: Exomiser's report as it is -------------------------------------------------
HPO=HP:0001250 run_expect 0 female "${SCRIPTS}/48-exomiser.sh" sample1 female
cmp -s "$HTML" "$NATIVE" || fail "with the sex known the HTML report is not Exomiser's, byte for byte"
