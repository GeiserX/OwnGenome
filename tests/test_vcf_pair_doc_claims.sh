#!/usr/bin/env bash
# shellcheck disable=SC2016 # the backticks and $ signs are page text, not shell
# Two claims of the vendor-file docs, checked against the code.
#
# docs/vcf-first.md "A VCF and its gVCF from the same call run": its text
# blocks, run in order after the page's step 4 on a small VCF and gVCF pair
# that names the provider's sample id, must leave a pair that the Nextflow
# check (scripts/lib/input-validation.sh check-pair, as
# modules/local/input_validation runs it) accepts, and a samplesheet that
# gives the gVCF and its record. Controls: renaming only the VCF, or binding
# the record before the change, must fail that check.
#
# docs/vendor-guide.md: the bash steps it says rename contig aliases must be
# exactly the scripts/[0-9]*.sh that call prepare_variant_inputs
# (scripts/lib/companion-input.sh). Controls: a blanket "the bash steps" claim
# and a list missing a step fail.
#
# The paired route runs through the page's own Setup block, so its bcftools
# is the documented docker function. A docker stub stands in for docker: it
# refuses an empty image name (BCFTOOLS_IMAGE not reaching a child shell),
# then runs bcftools from PATH, or the real docker when there is none.
#
# Needs bcftools or docker. Run: bash tests/test_vcf_pair_doc_claims.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
PAGE="${REPO}/docs/vcf-first.md"
GUIDE="${REPO}/docs/vendor-guide.md"
VALIDATOR="${REPO}/scripts/lib/input-validation.sh"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# bcftools from PATH, or else from BCFTOOLS_IMAGE (versions.env) through docker.
HAVE_BCFTOOLS=true
REAL_BCFTOOLS=$(command -v bcftools || true)
REAL_DOCKER=$(command -v docker || true)
if [ -z "$REAL_BCFTOOLS" ]; then
  if command -v docker >/dev/null; then
    # shellcheck source=../versions.env
    . "${REPO}/versions.env"
    mkdir -p "${WORK}/bin"
    printf '#!/bin/sh\nexec docker run --rm -i -u "$(id -u):$(id -g)" -v "%s:%s" -w "$PWD" "%s" bcftools "$@"\n' \
      "$WORK" "$WORK" "$BCFTOOLS_IMAGE" > "${WORK}/bin/bcftools"
    chmod 755 "${WORK}/bin/bcftools"
    PATH="${WORK}/bin:${PATH}"
  else
    HAVE_BCFTOOLS=false
  fi
fi

# --- 1. The paired route of docs/vcf-first.md ---------------------------------
# section_blocks FILE HEADING FENCE: the FENCE blocks (indented or not) of the
# section HEADING, in order.
section_blocks() {
  awk -v heading="$2" -v fence="$3" '
    /^## / { on = ($0 == heading) }
    on && $0 ~ "^ *```" fence "$" { b = 1; next }
    b && /^ *```$/ { b = 0; next }
    b { sub(/^    /, ""); print }' "$1"
}

# The docker stub the page's bcftools function reaches.
mkdir -p "${WORK}/stub"
cat > "${WORK}/stub/docker" <<STUB
#!/bin/sh
image=
for a in "\$@"; do
  [ "\$a" = bcftools ] && break
  image=\$a
done
if [ -z "\$image" ]; then
  echo "docker stub: empty image name; BCFTOOLS_IMAGE did not reach this shell" >&2
  exit 125
fi
if [ -n "${REAL_BCFTOOLS}" ]; then
  while [ "\$1" != bcftools ]; do shift; done
  shift
  exec "${REAL_BCFTOOLS}" "\$@"
fi
exec "${REAL_DOCKER}" "\$@"
STUB
chmod 755 "${WORK}/stub/docker"

SETUP=$(awk '/^```bash$/ { n++; b = 1; next } b && /^```$/ { b = 0; next } b && n == 2' "$PAGE")
STEP4=$(awk '/^## 4\. / { on = 1; next } /^## / { on = 0 } on' "$PAGE" \
  | awk '/^```bash$/ { b = 1; next } b && /^```$/ { exit } b')
PAIRED=$(section_blocks "$PAGE" '## A VCF and its gVCF from the same call run' text)
if ! "$HAVE_BCFTOOLS"; then
  echo "SKIP: the paired route needs bcftools or docker"
elif [ -z "$STEP4" ] || [ -z "$PAIRED" ] || ! grep -q '^bcftools() { docker run ' <<< "$SETUP"; then
  fail "docs/vcf-first.md has no docker bcftools Setup block, no step 4 bash block or no paired-route text blocks"
else
  D="${WORK}/pair"
  mkdir -p "$D"
  printf 'chr20\t64444167\t7\t60\t61\n' > "${D}/ref.fa.fai"
  : > "${D}/ref.fa"
  {
    printf '##fileformat=VCFv4.2\n##contig=<ID=chr20,length=64444167>\n'
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    printf '##DeepVariant_version=1.6.1\n##commandline="caller --sample provider123"\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tprovider123\n'
    printf 'chr20\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n'
  } > "${D}/provider.vcf"
  {
    printf '##fileformat=VCFv4.2\n##contig=<ID=chr20,length=64444167>\n'
    printf '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
    printf '##ALT=<ID=NON_REF,Description="Any other allele">\n'
    printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    printf '##DeepVariant_version=1.6.1\n##commandline="caller --sample provider123 --gvcf"\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tprovider123\n'
    printf 'chr20\t1\t.\tN\t<NON_REF>\t0\t.\tEND=99\tGT\t0/0\n'
    printf 'chr20\t100\t.\tA\tG,<NON_REF>\t50\tPASS\t.\tGT\t0/1\n'
  } > "${D}/provider.g.vcf"
  for f in provider provider.g; do
    bcftools view --no-version -Oz -o "${D}/${f}.vcf.gz" "${D}/${f}.vcf"
    bcftools index -t "${D}/${f}.vcf.gz"
  done

  {
    echo 'set -euo pipefail'
    printf 'OWNGENOME=%q\nREF=%q\nVCF=%q\nLABEL=sample1\n' \
      "$REPO" "${D}/ref.fa" "${D}/provider.vcf.gz"
    printf '%s\n' "$SETUP"
    printf '%s\n' "$STEP4"
    printf '%s\n' "$PAIRED" | sed "s|^GVCF=.*|GVCF=${D}/provider.g.vcf.gz|"
  } > "${WORK}/run-pair.sh"
  if (cd "$D" && env -u BCFTOOLS_IMAGE PATH="${WORK}/stub:${PATH}" bash "${WORK}/run-pair.sh") \
    > "${WORK}/run-pair.log" 2>&1; then
    pass "the step 4 block and the paired-route blocks run as pasted"
  else
    fail "the paired route did not run: $(cat "${WORK}/run-pair.log")"
  fi
  if (cd "$D" && bash "$VALIDATOR" check-pair ref.fa.fai sample1.g.vcf.gz.pair.tsv \
    sample1.vcf.gz sample1.vcf.gz.tbi sample1.g.vcf.gz sample1.g.vcf.gz.tbi) 2> "${WORK}/check.err"; then
    pass "the prepared pair passes the Nextflow pair check"
  else
    fail "the prepared pair fails the Nextflow pair check: $(cat "${WORK}/check.err")"
  fi
  if [ "$(bcftools query -l "${D}/sample1.vcf.gz" 2>/dev/null)" = sample1 ] \
    && [ "$(bcftools query -l "${D}/sample1.g.vcf.gz" 2>/dev/null)" = sample1 ] \
    && ! bcftools view -h "${D}/sample1.g.vcf.gz" | grep provider123 > /dev/null; then
    pass "both files name only the label"
  else
    fail "the prepared files still name the provider's sample id"
  fi
  header=$(head -n 1 "${D}/samplesheet.csv" 2>/dev/null || true)
  row=$(sed -n 2p "${D}/samplesheet.csv" 2>/dev/null || true)
  if [ "$header" = sample,vcf,vcf_index,gvcf,gvcf_index,gvcf_provenance ] \
    && [ "$row" = "sample1,${D}/sample1.vcf.gz,${D}/sample1.vcf.gz.tbi,${D}/sample1.g.vcf.gz,${D}/sample1.g.vcf.gz.tbi,${D}/sample1.g.vcf.gz.pair.tsv" ]; then
    pass "the samplesheet gives the gVCF, its index and its record"
  else
    fail "the samplesheet does not carry the companion: ${header} / ${row}"
  fi

  # Controls: the two ways the pair check rejects a half-prepared pair.
  if (cd "$D" && bash "$VALIDATOR" bind-pair ref.fa.fai DeepVariant RUN_ID 'test' \
    sample1.vcf.gz sample1.vcf.gz.tbi provider.g.vcf.gz provider.g.vcf.gz.tbi) > /dev/null 2> "${WORK}/c1.err"; then
    fail "control: a renamed VCF beside the original gVCF passed"
  else
    pass "control: a renamed VCF beside the original gVCF fails: $(cat "${WORK}/c1.err")"
  fi
  (cd "$D" && bash "$VALIDATOR" bind-pair ref.fa.fai DeepVariant RUN_ID 'test' \
    provider.vcf.gz provider.vcf.gz.tbi provider.g.vcf.gz provider.g.vcf.gz.tbi) > "${D}/early.pair.tsv"
  if (cd "$D" && bash "$VALIDATOR" check-pair ref.fa.fai early.pair.tsv \
    sample1.vcf.gz sample1.vcf.gz.tbi sample1.g.vcf.gz sample1.g.vcf.gz.tbi) 2> "${WORK}/c2.err"; then
    fail "control: a record bound before the change passed"
  else
    pass "control: a record bound before the change fails: $(cat "${WORK}/c2.err")"
  fi
fi

# --- 2. The alias claim of docs/vendor-guide.md -------------------------------
# normalizes SCRIPT: "always" when every run of SCRIPT reaches
# prepare_variant_inputs (a call outside any top-level if, or a top-level if
# whose every branch, else included, calls it), "conditional" when some path
# skips it (scripts/41-bloodtype.sh calls it only with an indexed companion
# gVCF), "never" when it does not call it.
normalizes() {
  awk '
    /^[[:space:]]*#/ { next }
    # A line that goes on after a backslash is read as one line.
    sub(/\\$/, "") { part = part $0; next }
    { $0 = part $0; part = "" }
    # An if that ends on its own line opens no block.
    /^if .*[; ]fi[[:space:]]*$/ { if (/prepare_variant_inputs /) cond = 1; next }
    /^if / { inif = 1; branches = 1; cur = 0; hasElse = 0; covered = 0; calls = 0; next }
    inif && /^(elif |else)/ {
      if (cur) covered++
      branches++; cur = 0
      if ($0 ~ /^else/) hasElse = 1
      next
    }
    inif && /^fi/ {
      if (cur) covered++
      if (calls) { if (hasElse && covered == branches) always = 1; else cond = 1 }
      inif = 0; next
    }
    /prepare_variant_inputs / && !/^prepare_variant_inputs\(\)/ {
      if (inif) { cur = 1; calls++ } else always = 1
    }
    END { print (always ? "always" : (cond ? "conditional" : "never")) }' "$1"
}

always_steps=
conditional_steps=
for f in "${REPO}"/scripts/[0-9]*.sh; do
  grep -q 'prepare_variant_inputs' "$f" || continue
  step=$(basename "$f" | sed -E 's/^([0-9]+[a-z]?)-.*/\1/')
  case $(normalizes "$f") in
    always) always_steps+="${step}"$'\n' ;;
    conditional) conditional_steps+="${step}"$'\n' ;;
  esac
done
code_steps=$(printf '%s' "$always_steps" | LC_ALL=C sort -u)
conditional_steps=$(printf '%s' "$conditional_steps" | LC_ALL=C sort -u)

# doc_steps FILE: the steps the alias sentence names, one per line, sorted.
doc_steps() {
  local list
  list=$(grep -oE 'Bash steps [0-9][^.]* rename the primary aliases' "$1" | head -n 1 \
    | sed -E 's/^Bash steps //; s/ rename the primary aliases$//')
  [ -n "$list" ] || return 0
  printf '%s\n' "$list" | sed 's/, /\n/g; s/ and /\n/g' | while read -r item; do
    if [[ $item =~ ^([0-9]+)\ to\ ([0-9]+)$ ]]; then
      seq -f '%02g' "${BASH_REMATCH[1]}" "${BASH_REMATCH[2]}"
    else
      printf '%s\n' "$item"
    fi
  done | LC_ALL=C sort -u
}

# check_guide FILE: prints each problem; returns 1 when there is one.
check_guide() {
  local f=$1 rc=0 named step
  if grep -nE 'The bash steps that read a VCF rename' "$f"; then rc=1; fi
  named=$(doc_steps "$f")
  if [ "$named" != "$code_steps" ]; then
    echo "${f}: names steps [$(echo "$named" | paste -sd' ' -)] as always renaming, the code [$(echo "$code_steps" | paste -sd' ' -)]"
    rc=1
  fi
  for step in $conditional_steps; do
    if ! grep -qE "Step ${step#0} does so only when" "$f"; then
      echo "${f}: step ${step} skips the rename on some paths, and the guide does not say when"
      rc=1
    fi
  done
  return "$rc"
}

if out=$(check_guide "$GUIDE"); then
  pass "docs/vendor-guide.md names the bash steps that always rename aliases ($(echo "$code_steps" | paste -sd' ' -)) and when step(s) $(echo "$conditional_steps" | paste -sd' ' -) do"
else
  fail "$out"
fi
sed 's/Bash steps [0-9][^.]* rename the primary aliases/The bash steps that read a VCF rename the primary aliases/' \
  "$GUIDE" > "${WORK}/guide.md"
if out=$(check_guide "${WORK}/guide.md"); then
  fail "control: a blanket bash-steps claim passed"
else
  pass "control: a blanket bash-steps claim fails: ${out}"
fi
sed 's/Bash steps 06, 07, /Bash steps 06, /' "$GUIDE" > "${WORK}/guide.md"
if out=$(check_guide "${WORK}/guide.md"); then
  fail "control: a list missing step 07 passed"
else
  pass "control: a list missing step 07 fails: ${out}"
fi
sed 's/Step 41 does so only when/Step 41 renames them when/' "$GUIDE" > "${WORK}/guide.md"
if out=$(check_guide "${WORK}/guide.md"); then
  fail "control: a guide without step 41's exception passed"
else
  pass "control: a guide without step 41's exception fails: ${out}"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All VCF pair doc checks passed."
