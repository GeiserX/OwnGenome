#!/usr/bin/env bash
# One samplesheet row is one sample: a VCF with more than one sample column
# is refused at intake, with the count and the names, and a single-sample VCF
# goes on. The same block refuses a VCF whose ##contig lengths are not
# GRCh38's (a GRCh37 file named the chr way or the Ensembl way), and lets a
# GRCh38 header through. The header is the file's claim, so the REF bases are
# compared with the reference whatever it says: more than 5% of the compared
# records different stops the run, 5% or less goes on, and records that lie
# where GRCh37 and GRCh38 have the same positions are not evidence. A VCF with
# no sample column is refused. A GT key after another FORMAT key stops the run
# with exit 2 before a reader can mistake depth or quality for a genotype.
# Both this task and CLINVAR_SCREEN write their lines as one stream.
#
# VCF_PRECHECK (modules/local/vcf_precheck/main.nf) applies the rule, and it
# is run here on the synthetic VCFs in tests/fixtures/vcf/: its script: block
# is rendered as Nextflow would (Groovy escapes, the few ${...} it uses) and
# run under bash -euo pipefail, with a fake bcftools on PATH that answers the
# calls the block makes from the plain-text fixture. og setup check applies
# the sample rule too; the validate-multisample-vcf fake-docker case runs it.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
FIX="${REPO}/tests/fixtures/vcf"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

# --- the script: block of VCF_PRECHECK, as a bash file ---------------------------
# Literal dollar signs must survive Groovy before the rendered bash runs.
# A raw regex end anchor parses in bash/awk but breaks a Nextflow GString.
# shellcheck disable=SC2016  # Match literal dollar signs in the Groovy source.
if sed -n '/^    script:/,/^    stub:/p' "${REPO}/modules/local/vcf_precheck/main.nf" \
   | grep -nE '(^|[^\\])\$([^[:alpha:]_{]|$)'; then
  fail "VCF_PRECHECK has an unescaped literal dollar in its Groovy script block"
  exit 1
fi
pass "VCF_PRECHECK escapes literal dollar signs for Groovy"

# The Groovy values the block interpolates. A new one fails here, so this
# test is updated instead of running a script with a hole in it. Groovy's
# escapes in a triple-quoted GString go first (an unknown one is refused),
# then each ${...} that is not escaped; then the common indent comes off.
# render FILE NAME=VALUE... prints the first script: block of FILE as bash.
render() {
  local file=$1
  shift
  # shellcheck disable=SC2016  # the dollar signs are awk's and Groovy's
  RENDER_VALUES=$(printf '%s\n' "$@") awk '
  function die(m) { print m > "/dev/stderr"; bad = 1; exit 1 }
  { text = text "\n" $0 }
  END {
    if (bad) exit 1
    text = text "\n"
    q = "\n    \"\"\"\n"
    a = index(text, "\n    script:\n")
    if (a) { rest = substr(text, a + 13); o = index(rest, q) }
    if (a && o) { rest = substr(rest, o + length(q) - 1); c = index(rest, q "\n    stub:") }
    if (!a || !o || !c) die("could not find the script: block of " FILENAME)
    body = substr(rest, 2, c - 2)
    nv = split(ENVIRON["RENDER_VALUES"], kv, "\n")
    for (i = 1; i <= nv; i++) if ((e = index(kv[i], "="))) v[substr(kv[i], 1, e - 1)] = substr(kv[i], e + 1)
    esc["\\"] = "\\"; esc["$"] = "$"; esc["n"] = "\n"; esc["t"] = "\t"; esc["\""] = "\""; esc["\047"] = "\047"
    out = ""; n = length(body)
    for (i = 1; i <= n; i++) {
      ch = substr(body, i, 1)
      if (ch == "\\" && i < n && substr(body, i + 1, 1) != "\n") {
        nx = substr(body, i + 1, 1)
        if (!(nx in esc)) die("unexpected Groovy escape \\" nx " in the script: block")
        out = out esc[nx]; i++
      } else if (substr(body, i, 2) == "${" && (j = index(substr(body, i + 2), "}"))) {
        e = substr(body, i + 2, j - 1)
        if (e ~ /^task\.container/) out = out "test"
        else if (e in v) out = out v[e]
        else die("unknown Groovy value in the script: block: ${" e "}")
        i += j + 1
      } else out = out ch
    }
    # textwrap.dedent: the common leading whitespace of the lines that are
    # not blank comes off every line; blank lines become empty.
    k = split(out, L, "\n"); margin = ""; first = 1
    for (i = 1; i <= k; i++) {
      if (L[i] !~ /[^ \t]/) continue
      match(L[i], /^[ \t]*/); w = substr(L[i], 1, RLENGTH)
      if (first) { margin = w; first = 0 }
      else while (substr(w, 1, length(margin)) != margin) margin = substr(margin, 1, length(margin) - 1)
    }
    for (i = 1; i <= k; i++) print (L[i] ~ /[^ \t]/ ? substr(L[i], length(margin) + 1) : "")
  }' "$file"
}
# shellcheck disable=SC2016  # ${TEST_ALLOW_UNFILTERED...} is for the rendered script
render "${REPO}/modules/local/vcf_precheck/main.nf" vcf=input.vcf.gz vcf.name=input.vcf.gz meta.id=S1 \
  'allow_unfiltered=${TEST_ALLOW_UNFILTERED:-false}' task.process=VCF_PRECHECK \
  reference=ref.fa reference_fai=ref.fa.fai validator=validator.sh \
  vcf_index=input.vcf.gz.tbi index_type=tbi declared_sex= sex_check=fail > "${WORK}/precheck.sh"

# --- a fake bcftools, from the plain-text VCF beside the input -----------------
mkdir -p "${WORK}/bin"
cat > "${WORK}/bin/bcftools" <<'FAKE'
#!/usr/bin/env bash
# Answers the calls VCF_PRECHECK makes. The input is gzip-compressed text.
# htslib supplies missing contig declarations from the index without
# inventing a length. Both view and annotate see this augmented header.
with_contigs() {
  local idx=$1.tbi
  [ ! -s "$1.csi" ] || idx=$1.csi
  gzip -dc "$1" | awk -F'\t' -v idx="$idx" '
    /^##contig=<ID=/ { id = $0; sub(/^##contig=<ID=/, "", id); sub(/[,>].*/, "", id); seen[id] = 1 }
    /^#CHROM/ {
      while ((getline row < idx) > 0) {
        split(row, a, "\t")
        if (!(a[1] in seen)) print "##contig=<ID=" a[1] ">"
      }
      close(idx)
    }
    { print }'
}
case "$1 ${2:-}" in
  "index -s")
    # Like the real one, the contigs come from the index: a staged index
    # with content lists what it lists, whatever the data holds. An empty
    # one (the other cases') stands for an index that matches the data.
    idx="$3.tbi"; [ -s "$idx" ] || idx="$3.csi"
    if [ -s "$idx" ]; then cat "$idx"
    else gzip -dc "$3" | awk -F'\t' '!/^#/ { n[$1]++ } END { for (c in n) printf "%s\t.\t%d\n", c, n[c] }'; fi ;;
  "index -t"|"index -c"|"index --tbi"|"index --csi")
    # An index built from the data: its contigs and record counts.
    ext=tbi; case "$2" in -c|--csi) ext=csi ;; esac
    gzip -dc "$3" | awk -F'\t' '!/^#/ { n[$1]++ } END { for (c in n) printf "%s\t.\t%d\n", c, n[c] }' > "$3.$ext" ;;
  "view --no-version")
    # The validator's calls: view --no-version -h FILE, -H -R BED FILE, and
    # -Oz -o OUT from stdin.
    case "$3" in
      -H) [ "$4" = "-R" ] || exit 2
        [ -s "$6.tbi" ] || [ -s "$6.csi" ] || { echo "Failed to read from $6: could not load index" >&2; exit 255; }
        gzip -dc "$6" | awk -F'\t' 'NR == FNR { n++; c[n] = $1; s[n] = $2; e[n] = $3; next } /^#/ { next }
          { for (i = 1; i <= n; i++) if ($1 == c[i] && $2 > s[i] && $2 <= e[i]) { print; next } }' "$5" - ;;
      -h) with_contigs "$4" | grep '^#' ;;
      -Oz) [ "$4" = "-o" ] || exit 2; gzip -c > "$5" ;;
      *) echo "fake bcftools: unexpected call: $*" >&2; exit 2 ;;
    esac ;;
  "annotate --no-version")
    # annotate --no-version --rename-chrs MAP -Ov FILE: CHROM and its ##contig renamed.
    [ "$3 $5" = "--rename-chrs -Ov" ] || { echo "fake bcftools: unexpected annotate call: $*" >&2; exit 2; }
    with_contigs "$6" | awk -F'\t' -v OFS='\t' '
      FNR == NR { to[$1] = $2; next }
      /^##contig=<ID=/ { id = $0; sub(/^##contig=<ID=/, "", id); sub(/[,>].*/, "", id)
        if (id in to) sub("ID=" id, "ID=" to[id]); print; next }
      /^#/ { print; next }
      $1 in to { $1 = to[$1] }
      { print }' "$4" - ;;
  "view -H")
    gzip -dc "$3" | grep -v '^#' ;;
  "view -h")
    with_contigs "$3" | grep '^#' ;;
  "view input.vcf.gz"|"view checked/input.vcf.gz")
    gzip -dc "$2" ;;
  "view -Oz")
    [ "$3" = "-o" ] || exit 2
    gzip -c > "$4" ;;
  "head -h")
    # head -h 0 -n N FILE: the first N records, no header
    [ "$3 $4" = "0 -n" ] || { echo "fake bcftools: unexpected head call: $*" >&2; exit 2; }
    gzip -dc "$6" | grep -v '^#' | head -n "$5" ;;
  "norm --no-version")
    # norm --no-version -c x -f REF -o OUT IN: keep the records whose REF is the reference's
    # bases there. Like the real one it fails on a record whose contig the
    # header does not declare, or the reference does not have.
    shift
    [ "$2 $3 $4 $6" = "-c x -f -o" ] || { echo "fake bcftools: unexpected norm call: $*" >&2; exit 2; }
    awk -F'\t' -v OFS='\t' -v out="$7" '
      FNR == 1 { f++ }
      f == 1 { if (/^>/) { name = substr($1, 2); sub(/[ \t].*/, "", name) } else seq[name] = seq[name] $0; next }
      /^##contig=<ID=/ { id = $0; sub(/^##contig=<ID=/, "", id); sub(/[,>].*/, "", id); declared[id] = 1 }
      /^#/ { print > out; next }
      !($1 in declared) { print "[E::vcf_format] Invalid BCF, CONTIG id=0 not present in the header" > "/dev/stderr"; exit 255 }
      !($1 in seq) { print "faidx_fetch_seq failed at " $1 ":" $2 > "/dev/stderr"; exit 255 }
      toupper(substr(seq[$1], $2, length($4))) == toupper($4) { print > out }' "$5" "$8" ;;
  "query -l")
    gzip -dc "$3" | awk -F'\t' '/^#CHROM/ { for (i = 10; i <= NF; i++) print $i }' ;;
  "query -f")
    # The former query pass, kept so the pre-fix control runs on the same fake.
    case "$3" in
      '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\n')   # what bin/filter-ledger reads
        gzip -dc "$4" | awk -F'\t' -v OFS='\t' '!/^#/ { print $1, $2, $4, $5, $7 }' ;;
      *ALT*) gzip -dc "$4" | awk -F'\t' -v OFS='\t' '!/^#/ {
        end = "."
        n = split($8, info, ";")
        for (i = 1; i <= n; i++) if (info[i] ~ /^END=/) end = substr(info[i], 5)
        print $7, $5, end }' ;;
      *) gzip -dc "$4" | awk -F'\t' '!/^#/ { print $7 }' ;;
    esac ;;
  *) echo "fake bcftools: unexpected call: $*" >&2; exit 2 ;;
esac
FAKE
chmod +x "${WORK}/bin/bcftools"

# The fixtures already use reference contig names. Leave the output absent
# so precheck keeps the linked VCF and the index it built from the data. The
# validator reads the prepared copy, whose index the task built, never the
# user's.
# ref-anchors runs the real validator on the fake bcftools.
cat > "${WORK}/validator.sh" <<FAKE
#!/usr/bin/env bash
if [ "\$1" = ref-anchors ]; then exec bash "${REPO}/scripts/lib/input-validation.sh" "\$@"; fi
FAKE
cat >> "${WORK}/validator.sh" <<'FAKE'
test "$#" -eq 6 &&
  test "$*" = 'normalize checked/input.vcf.gz ref.fa.fai VCF norm/input.vcf.gz tbi' &&
  test -s checked/input.vcf.gz.tbi
FAKE
VALIDATOR="${WORK}/validator.sh"

# --- a small reference -------------------------------------------------------
# chr1 and chrM, every base G except the REF bases of the fixture's three
# records: chr1:10000100 A, chr1:10000200 C, chrM:100 T.
awk -v fa="${WORK}/ref.fa" -v fai="${WORK}/ref.fa.fai" '
  # seq NAME LENGTH: NAME of LENGTH bases, all G but those in base[]
  function seq(name, len,   s, p) {
    s = "G"
    while (length(s) < len) s = s s
    s = substr(s, 1, len)
    for (p in base) if (p + 0 <= len) s = substr(s, 1, p - 1) base[p] substr(s, p + 1)
    printf ">%s\n", name > fa
    off += length(name) + 2
    printf "%s\t%d\t%d\t%d\t%d\n", name, len, off, len, len + 1 > fai
    printf "%s\n", s > fa
    off += len + 1
    split("", base)
  }
  BEGIN {
    base[10000100] = "A"; base[10000200] = "C"; seq("chr1", 10001500)
    base[100] = "T"; seq("chrM", 16569)
  }'

# run_precheck VCF_TEXT_FILE [ALLOW_UNFILTERED [USER_INDEX_TEXT]]: sets
# TASK_DIR, OUT and RC. USER_INDEX_TEXT is the staged user's index, as the
# fake reads it (contig, ., count per line); empty by default.
run_precheck() {
  TASK_DIR=$(mktemp -d "${WORK}/task.XXXXXX")
  gzip -c "$1" > "${TASK_DIR}/input.vcf.gz"
  printf '%s' "${3:-}" > "${TASK_DIR}/input.vcf.gz.tbi"
  ln -s "$VALIDATOR" "${TASK_DIR}/validator.sh"
  ln -s "${WORK}/ref.fa" "${TASK_DIR}/ref.fa"
  ln -s "${WORK}/ref.fa.fai" "${TASK_DIR}/ref.fa.fai"
  set +e
  (cd "$TASK_DIR" && PATH="${WORK}/bin:${REPO}/bin:${PATH}" TEST_ALLOW_UNFILTERED="${2:-false}" \
    bash -euo pipefail -c 'source "$1"; printf "FILTER_STATUS=%s\n" "$FILTER_STATUS"' _ "${WORK}/precheck.sh") \
    > "${TASK_DIR}/.command.out" 2> "${TASK_DIR}/.command.err"
  RC=$?
  set -e
  OUT=$(cat "${TASK_DIR}/.command.out" "${TASK_DIR}/.command.err")
}
# one_stream WHAT LINE...: the task of TASK_DIR wrote nothing on stdout and each LINE, whole, on stderr. With two
# streams the log can lose the start of the reason (the two tee processes of Nextflow's wrapper on Ubuntu 26.04).
one_stream() {
  local what=$1 line lost=""
  shift
  for line; do grep -qxF -- "$line" "${TASK_DIR}/.command.err" || lost="$line"; done
  if [ ! -s "${TASK_DIR}/.command.out" ] && [ -z "$lost" ]; then pass "${what}: all its lines are on stderr"
  else fail "${what}: stdout has '$(tr '\n' '|' < "${TASK_DIR}/.command.out")', stderr lacks '${lost}'"; fi
}

if [ "${1:-}" != --real-mt ]; then
run_precheck "${FIX}/two_samples.vcf"
if [ "$RC" -ne 0 ] && grep -q "Sample 'S1': input.vcf.gz holds 2 samples (SAMPLE_A, SAMPLE_B)" <<<"$OUT" \
   && grep -q 'One samplesheet row is one sample' <<<"$OUT" \
   && grep -q 'bcftools view -s SAMPLE_A -a -c 1 -Oz -o SAMPLE_A.vcf.gz input.vcf.gz' <<<"$OUT"; then
  pass "VCF_PRECHECK refuses a two-sample VCF, naming the count, the samples and the fix"
else
  fail "VCF_PRECHECK on a two-sample VCF: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi
# A file that lists every site for every sample (a chip or array export)
# carries 0/0 calls that PRS, fine ancestry and blood groups read: -c 1 would
# drop every site where the kept sample is 0/0, so the message also gives the
# split with -s alone.
if [ "$RC" -ne 0 ] && grep -q 'such as a chip or array export' <<<"$OUT" \
   && grep -q '^    bcftools view -s SAMPLE_A -Oz -o SAMPLE_A.vcf.gz input.vcf.gz$' <<<"$OUT"; then
  pass "VCF_PRECHECK gives the -s-only split that keeps an all-sites file's 0/0 calls"
else
  fail "VCF_PRECHECK on a two-sample VCF gives no -s-only split: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

awk -F'\t' -v OFS='\t' '/^#CHROM/ { $10 = "S1"; $11 = "S2\tS3\tS4\tS5\tS6\tS7" } { print }' \
  "${FIX}/two_samples.vcf" | grep '^#' > "${WORK}/seven.vcf"
printf 'chr1\t10000100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0\t0/0\t0/0\t0/0\t0/0\n' >> "${WORK}/seven.vcf"
run_precheck "${WORK}/seven.vcf"
if [ "$RC" -ne 0 ] && grep -q 'holds 7 samples (S1, S2, S3, S4, S5, ...)' <<<"$OUT"; then
  pass "VCF_PRECHECK lists the first five of seven samples, then ..."
else
  fail "VCF_PRECHECK on a seven-sample VCF: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# A sample name is free text: the printed command quotes it, so copying it
# cannot run what the name holds.
# shellcheck disable=SC2016  # the $(...) is the literal sample name under test
awk -F'\t' -v OFS='\t' '/^#CHROM/ { $10 = "x$(touch pwned) y" } { print }' \
  "${FIX}/two_samples.vcf" > "${WORK}/odd.vcf"
run_precheck "${WORK}/odd.vcf"
# shellcheck disable=SC2016
if [ "$RC" -ne 0 ] && grep -qF 'bcftools view -s x\$\(touch\ pwned\)\ y -a -c 1 -Oz -o x\$\(touch\ pwned\)\ y.vcf.gz input.vcf.gz' <<<"$OUT"; then
  pass "VCF_PRECHECK shell-quotes the sample name in the command it prints"
else
  fail "VCF_PRECHECK on an odd sample name: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

run_precheck "${FIX}/one_sample.vcf"
if [ "$RC" -eq 0 ] && [ -L "${TASK_DIR}/checked/input.vcf.gz" ] &&
   [ -f "${TASK_DIR}/checked/input.vcf.gz.tbi" ] && [ ! -L "${TASK_DIR}/checked/input.vcf.gz.tbi" ] &&
   ! grep -q 'samples (' <<<"$OUT" &&
   grep -q 'FILTER counts PASS=3' <<<"$OUT" && grep -qx 'FILTER_STATUS=pass' <<<"$OUT" &&
   [ ! -e "${TASK_DIR}/S1.unfiltered_as_pass.vcf.gz" ]; then
  pass "VCF_PRECHECK accepts a one-sample VCF and goes on to count FILTER values"
else
  fail "VCF_PRECHECK on a one-sample VCF: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# Default intake preserves the old behavior for external unfiltered VCFs.
# The same calls from chip-to-vcf have an indexed PASS copy for clinical review.
awk -F'\t' -v OFS='\t' '!/^#/ { $7 = "." } { print }' "${FIX}/one_sample.vcf" > "${WORK}/unfiltered.vcf"
run_precheck "${WORK}/unfiltered.vcf"
if [ "$RC" -eq 0 ] && grep -qx 'FILTER_STATUS=no_pass' <<<"$OUT" &&
   [ ! -e "${TASK_DIR}/S1.unfiltered_as_pass.vcf.gz" ]; then
  pass "VCF_PRECHECK preserves the filter requirement for external unfiltered VCFs"
else
  fail "VCF_PRECHECK on external unfiltered input: rc=${RC}, output: ${OUT}"
fi

awk '/^#CHROM/ { print "##source=OwnGenome-chip-to-vcf" } { print }' \
  "${WORK}/unfiltered.vcf" > "${WORK}/array.vcf"
run_precheck "${WORK}/array.vcf"
relaxed="${TASK_DIR}/S1.unfiltered_as_pass.vcf.gz"
if [ "$RC" -eq 0 ] && grep -qx 'FILTER_STATUS=array_review' <<<"$OUT" && [ -f "${relaxed}.tbi" ] &&
   gzip -dc "$relaxed" | awk -F'\t' '
     /^##source=OwnGenome-chip-to-vcf$/ { source = 1 }
     !/^#/ { calls++; if ($7 != "PASS") bad = 1 }
     END { exit (!source || calls != 3 || bad) }'; then
  pass "VCF_PRECHECK marks chip input for clinical review with its tagged PASS copy"
else
  fail "VCF_PRECHECK must keep chip input out of the PGx PASS route by default: rc=${RC}, output: ${OUT}"
fi

run_precheck "${WORK}/array.vcf" true
opted_in="${TASK_DIR}/S1.unfiltered_as_pass.vcf.gz"
if [ "$RC" -eq 0 ] && grep -qx 'FILTER_STATUS=unfiltered' <<<"$OUT" && [ -f "${opted_in}.tbi" ] &&
   diff -q <(gzip -dc "$relaxed") <(gzip -dc "$opted_in"); then
  pass "VCF_PRECHECK uses the same tagged PASS copy for PGx with explicit opt-in"
else
  fail "VCF_PRECHECK on opted-in chip input: rc=${RC}, output: ${OUT}"
fi

awk -F'\t' -v OFS='\t' '!/^#/ && ++n == 1 { $7 = "LowQual" } { print }' \
  "${WORK}/array.vcf" > "${WORK}/array-filtered.vcf"
run_precheck "${WORK}/array-filtered.vcf"
if [ "$RC" -eq 0 ] && grep -qx 'FILTER_STATUS=no_pass' <<<"$OUT" &&
   [ ! -e "${TASK_DIR}/S1.unfiltered_as_pass.vcf.gz" ]; then
  pass "VCF_PRECHECK requires explicit opt-in for a tagged VCF with applied filters"
else
  fail "VCF_PRECHECK on tagged filtered input: rc=${RC}, output: ${OUT}"
fi

# FILTER describes site filters, not the assay: a tagged array VCF whose
# records say PASS stays on the review route and out of PGx without the
# opt-in. Its copy keeps the FILTER values as given (nothing is relaxed).
awk -F'\t' -v OFS='\t' '!/^#/ { $7 = "PASS" } { print }' "${WORK}/array.vcf" > "${WORK}/array-pass.vcf"
awk -F'\t' -v OFS='\t' '!/^#/ && ++n == 1 { $7 = "PASS" } { print }' "${WORK}/array.vcf" > "${WORK}/array-mixed.vcf"
awk '/^#CHROM/ { print "##PGP_SOURCE=genotyping_array" } !/^##source=/ { print }' \
  "${WORK}/array-pass.vcf" > "${WORK}/pgp-pass.vcf"
# An older chip-to-vcf file keeps only bcftools' converter command line.
awk '/^#CHROM/ { print "##bcftools_convertCommand=convert --tsv2vcf /genome/S1/raw/S1_tsv2vcf.tsv -f /genome/ref.fa -s S1" } !/^##source=/ { print }' \
  "${WORK}/array-pass.vcf" > "${WORK}/legacy-pass.vcf"
for case in array-pass array-mixed pgp-pass legacy-pass; do
  run_precheck "${WORK}/${case}.vcf"
  copy="${TASK_DIR}/S1.unfiltered_as_pass.vcf.gz"
  if [ "$RC" -eq 0 ] && grep -qx 'FILTER_STATUS=array_review' <<<"$OUT" && [ -f "${copy}.tbi" ] &&
     diff -q <(gzip -dc "${TASK_DIR}/input.vcf.gz") <(gzip -dc "$copy") >/dev/null; then
    pass "VCF_PRECHECK keeps a tagged array VCF with PASS records (${case}) out of PGx by default"
  else
    fail "VCF_PRECHECK sent tagged array input with PASS records (${case}) past the PGx opt-in: rc=${RC}, output: ${OUT}"
  fi
  run_precheck "${WORK}/${case}.vcf" true
  if [ "$RC" -eq 0 ] && grep -qx 'FILTER_STATUS=pass' <<<"$OUT" &&
     [ ! -e "${TASK_DIR}/S1.unfiltered_as_pass.vcf.gz" ]; then
    pass "VCF_PRECHECK uses a tagged array VCF with PASS records (${case}) as given with explicit opt-in"
  else
    fail "VCF_PRECHECK on opted-in tagged input with PASS records (${case}): rc=${RC}, output: ${OUT}"
  fi
done

# --- FORMAT order: never read a depth value as the genotype -------------------
# Only the second record is malformed: checking the header or first record
# alone cannot catch it. Repeated errors must name the first bad record.
awk -F'\t' -v OFS='\t' '
  !/^#/ && ++n >= 2 { $9 = "DP:GT:GQ"; $10 = "30:0/1:50" }
  { print }' "${FIX}/one_sample.vcf" > "${WORK}/gt-not-first.vcf"
run_precheck "${WORK}/gt-not-first.vcf"
if [ "$RC" -eq 2 ] && grep -q "Sample .S1.: input.vcf.gz" <<<"$OUT" \
   && grep -q 'chr1:10000200.*DP:GT:GQ' <<<"$OUT" \
   && grep -q 'GT must be the first FORMAT key' <<<"$OUT" \
   && grep -q 'FORMAT keys and each sample.*values together' <<<"$OUT"; then
  pass "VCF_PRECHECK refuses misplaced GT with exit 2, the first record and the fix"
else
  fail "VCF_PRECHECK on misplaced GT: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# GT may also be the last key, even on a filtered record.
awk -F'\t' -v OFS='\t' '
  !/^#/ && ++n == 3 { $7 = "LowQual"; $9 = "DP:GQ:GT"; $10 = "30:50:0/1" }
  { print }' "${FIX}/one_sample.vcf" > "${WORK}/gt-last.vcf"
run_precheck "${WORK}/gt-last.vcf"
if [ "$RC" -eq 2 ] && grep -q 'chrM:100.*DP:GQ:GT' <<<"$OUT"; then
  pass "VCF_PRECHECK checks the last record and filtered records for misplaced GT"
else
  fail "VCF_PRECHECK on GT last: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# The VCF rule applies when GT is present. A sites-only VCF, FORMAT '.', or
# FORMAT without GT is valid and must not be labelled a FORMAT-order error.
for format in GT GT:DP:GQ DP:GQ . XGT:DP; do
  awk -F'\t' -v OFS='\t' -v fmt="$format" '
    !/^#/ { $9 = fmt; $10 = (fmt == "GT" ? "0/1" : fmt == "GT:DP:GQ" ? "0/1:30:50" : fmt == "." ? "." : "30:50") }
    { print }' "${FIX}/one_sample.vcf" > "${WORK}/format.vcf"
  run_precheck "${WORK}/format.vcf"
  if [ "$RC" -eq 0 ] && grep -q 'FILTER counts PASS=3' <<<"$OUT"; then
    pass "VCF_PRECHECK preserves FORMAT $format"
  else
    fail "VCF_PRECHECK on FORMAT $format: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
  fi
done
# No sample column: nobody's genotypes. FORMAT with no name after it, and an
# empty name, hold none either.
cut -f1-8 "${FIX}/one_sample.vcf" > "${WORK}/sites-only.vcf"
cut -f1-9 "${FIX}/one_sample.vcf" > "${WORK}/format-only.vcf"
awk -F'\t' -v OFS='\t' '/^#CHROM/ { $10 = "" } { print }' "${FIX}/one_sample.vcf" > "${WORK}/empty-name.vcf"
for case in sites-only format-only empty-name; do
  run_precheck "${WORK}/${case}.vcf"
  if [ "$RC" -eq 1 ] && grep -q "Sample 'S1': input.vcf.gz holds no sample" <<<"$OUT" \
     && ! grep -q 'FILTER counts' <<<"$OUT"; then
    pass "VCF_PRECHECK refuses a VCF with no named sample (${case})"
  else
    fail "VCF_PRECHECK on a VCF with no named sample (${case}): rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
  fi
done

# Changing the scan must preserve FILTER counts and reference-block detection.
# END may be surrounded by other INFO keys; a variant with END is not a block.
awk -F'\t' -v OFS='\t' '
  /^#CHROM/ { print "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">" }
  !/^#/ {
    n++; $7 = (n == 1 ? "PASS" : n == 2 ? "." : "LowQual")
    if (n == 2) { $5 = "<NON_REF>"; $8 = "X=1;END=10000300;Y=2" }
    if (n == 3) $8 = "END=101"
  }
  { print }' "${FIX}/one_sample.vcf" > "${WORK}/blocks.vcf"
run_precheck "${WORK}/blocks.vcf"
if [ "$RC" -eq 0 ] && grep -q 'FILTER counts PASS=1 .=1 other=1' <<<"$OUT" \
   && grep -q 'gVCF blocks, reference-block records 1' <<<"$OUT"; then
  pass "VCF_PRECHECK preserves FILTER and reference-block counts in the shared scan"
else
  fail "VCF_PRECHECK on reference blocks: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# A caller that filtered its SNVs alone: PASS SNVs beside an indel at '.'. The
# run goes on, and the counts main.nf reads name the type no step will read.
awk -F'\t' -v OFS='\t' '!/^#/ && ++n == 2 { $5 = $4 "TT"; $7 = "." } { print }' "${FIX}/one_sample.vcf" > "${WORK}/half.vcf"
run_precheck "${WORK}/half.vcf"
if [ "$RC" -eq 0 ] && grep -q 'FILTER counts PASS=2 .=1 other=0; half-filtered: 1 indel records with no PASS' <<<"$OUT" \
   && grep -q '^WARNING: input.vcf.gz: none of its 1 indels has FILTER PASS' <<<"$OUT" \
   && grep -qx 'FILTER_STATUS=pass' <<<"$OUT"; then
  pass "VCF_PRECHECK names a type of variant whose records all have FILTER '.' beside PASS ones"
else
  fail "VCF_PRECHECK on half-filtered records: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi
# The task passes the name of the VCF on as one word, also with a space in it.
# shellcheck disable=SC2016  # the pattern is Groovy and bash text
sed -n '/^ *filter-ledger --notes /{s/${vcf.name}/my calls.vcf.gz/;p;}' "${REPO}/modules/local/vcf_precheck/main.nf" > "${WORK}/notes.sh"
RC=0
OUT=$(cd "$TASK_DIR" && PATH="${REPO}/bin:${PATH}" bash -euo pipefail "${WORK}/notes.sh" 2>&1) || RC=$?
if [ "$RC" -eq 0 ] && grep -q '^WARNING: my calls.vcf.gz: none of its 1 indels has FILTER PASS' <<<"$OUT"; then
  pass "VCF_PRECHECK warns about a half-filtered VCF with a space in its name"
else
  fail "VCF_PRECHECK on a half-filtered VCF named 'my calls.vcf.gz': rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi
grep -qF "counts.contains('half-filtered')" "${REPO}/main.nf" || fail "main.nf does not read the half-filtered count VCF_PRECHECK gives"

# VCF 4.5 reference blocks: ALT <*> with FORMAT/LEN (the block length per
# sample) and no INFO/END. A declared LEN on a variant record is not a block.
awk -F'\t' -v OFS='\t' '
  /^#CHROM/ { print "##FORMAT=<ID=LEN,Number=1,Type=Integer,Description=\"Reference block length\">" }
  !/^#/ {
    n++
    if (n == 1) { $9 = "GT:LEN"; $10 = $10 ":1" }
    if (n == 2) { $5 = "<*>"; $9 = "GT:LEN"; $10 = "0/0:200" }
  }
  { print }' "${FIX}/one_sample.vcf" > "${WORK}/len-blocks.vcf"
run_precheck "${WORK}/len-blocks.vcf"
if [ "$RC" -eq 0 ] && grep -q 'gVCF blocks, reference-block records 1' <<<"$OUT"; then
  pass "VCF_PRECHECK finds VCF 4.5 reference blocks given by FORMAT/LEN"
else
  fail "VCF_PRECHECK on FORMAT/LEN reference blocks: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# --- build: ##contig lengths that are not GRCh38's --------------------------------------
# GRCh37's chr1 under the chr name: the stop names the contig, both lengths and GRCh37.
sed 's/^##contig=<ID=chr1,length=248956422>/##contig=<ID=chr1,length=249250621>/' \
  "${FIX}/one_sample.vcf" > "${WORK}/grch37.vcf"
grep -q 'length=249250621' "${WORK}/grch37.vcf" || fail "the GRCh37 test input was not built"
run_precheck "${WORK}/grch37.vcf"
if [ "$RC" -ne 0 ] && grep -q "Sample 'S1': input.vcf.gz is not on GRCh38" <<<"$OUT" \
   && grep -q 'chr1 length 249250621 (GRCh38: 248956422)' <<<"$OUT" \
   && grep -q 'A chr1 length of 249250621 is GRCh37 (hg19)' <<<"$OUT"; then
  pass "VCF_PRECHECK stops a chr-named VCF with GRCh37's chr1 length, naming the build"
else
  fail "VCF_PRECHECK on a GRCh37 header: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# The same under Ensembl names: the build stop comes before the rename advice.
awk -F'\t' -v OFS='\t' '/^##contig=<ID=chr1,/ { $0 = "##contig=<ID=1,length=249250621>" } $1 == "chr1" { $1 = "1" } { print }' \
  "${FIX}/one_sample.vcf" > "${WORK}/grch37-ensembl.vcf"
run_precheck "${WORK}/grch37-ensembl.vcf"
if [ "$RC" -ne 0 ] && grep -q '    1 length 249250621 (GRCh38: 248956422)' <<<"$OUT"; then
  pass "VCF_PRECHECK stops an Ensembl-named VCF with GRCh37's chr1 length"
else
  fail "VCF_PRECHECK on an Ensembl GRCh37 header: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# One wrong length on another contig is enough, and the GRCh37 line is left out.
awk '/^#CHROM/ { print "##contig=<ID=chr2,length=243199373,assembly=hg19>" } { print }' \
  "${FIX}/one_sample.vcf" > "${WORK}/chr2.vcf"
run_precheck "${WORK}/chr2.vcf"
if [ "$RC" -ne 0 ] && grep -q 'chr2 length 243199373 (GRCh38: 242193529)' <<<"$OUT" \
   && ! grep -q 'is GRCh37' <<<"$OUT"; then
  pass "VCF_PRECHECK stops on a wrong chr2 length and names it"
else
  fail "VCF_PRECHECK on a wrong chr2 length: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# Every GRCh38 length of chr1-22, X and Y, in any attribute order, goes on;
# so does a header without ##contig lines.
{
  grep '^##fileformat' "${FIX}/one_sample.vcf"
  awk -F '\t' '$1 ~ /^chr([0-9]+|X|Y)$/ { print $1, $3 }' "${REPO}/assets/ownhealth/grch38_refget.tsv" \
    | awk '{ printf "##contig=<ID=%s,assembly=GRCh38,length=%s>\n", $1, $2 }'
  grep -v '^##fileformat' "${FIX}/one_sample.vcf" | grep -v '^##contig'
} > "${WORK}/grch38-all.vcf"
[ "$(grep -c '^##contig' "${WORK}/grch38-all.vcf")" -eq 24 ] || fail "the GRCh38 test header does not have 24 contigs"
run_precheck "${WORK}/grch38-all.vcf"
if [ "$RC" -eq 0 ] && grep -q 'FILTER counts PASS=3' <<<"$OUT" \
   && grep -q 'REF bases differ from the reference in 0 of 2 compared records (0.0%): too few to show the build' <<<"$OUT"; then
  pass "VCF_PRECHECK accepts GRCh38's 24 lengths (the demo sample's NCBI table) and says two records prove little"
else
  fail "VCF_PRECHECK on a full GRCh38 header: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# --- build: REF bases, when the header gives no contig length ------------------------
# The fixture's records match the small reference: the file goes on.
grep -v '^##contig' "${FIX}/one_sample.vcf" > "${WORK}/nocontig.vcf"
run_precheck "${WORK}/nocontig.vcf"
if [ "$RC" -eq 0 ] && ! grep -q 'not on GRCh38' <<<"$OUT" \
   && grep -q 'REF bases differ from the reference in 0 of 2 compared records (0.0%): too few to show the build' <<<"$OUT"; then
  pass "VCF_PRECHECK spot-checks a header without ##contig lines and lets matching REF bases through"
else
  fail "VCF_PRECHECK on a header without ##contig lines: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# spot_vcf FILE N_SAME N_DIFF [CONTIG [FIRST_POS]]: a header without contig
# lengths and N_SAME records whose REF is the reference's G, then N_DIFF whose
# REF is T, on consecutive positions after FIRST_POS.
spot_vcf() {
  local c=${4:-chr1} p=${5:-10000300}
  {
    grep -v '^##contig' "${FIX}/one_sample.vcf" | grep '^#'
    awk -v s="$2" -v d="$3" -v c="$c" -v p="$p" 'BEGIN { OFS = "\t"
      for (i = 1; i <= s + d; i++) printf "%s\t%d\t.\t%s\tA\t50\tPASS\t.\tGT\t0/1\n", c, p + i, (i <= s ? "G" : "T") }'
  } > "$1"
}
# grch38_header FILE: FILE with GRCh38's chr1 length in its header.
grch38_header() {
  awk '/^#CHROM/ { print "##contig=<ID=chr1,length=248956422>" } { print }' "$1"
}

# Every REF different: the stop names the sample, the count, the rate and the fix.
spot_vcf "${WORK}/spot_all.vcf" 0 20
run_precheck "${WORK}/spot_all.vcf"
if [ "$RC" -ne 0 ] && grep -q "Sample 'S1': input.vcf.gz is not on GRCh38. Its header gives no contig lengths" <<<"$OUT" \
   && grep -q 'they differ in 20 of 20 compared records (100.0%)' <<<"$OUT" \
   && grep -q 'start from the FASTQ' <<<"$OUT" && ! grep -q 'FILTER counts' <<<"$OUT"; then
  pass "VCF_PRECHECK stops a header without contig lengths whose REF bases are not the reference's"
else
  fail "VCF_PRECHECK on REF bases all different: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi
one_stream "VCF_PRECHECK on a refusal" "S1: REF bases differ from the reference in 20 of 20 compared records (100.0%)" \
  "ERROR: Sample 'S1': input.vcf.gz is not on GRCh38. Its header gives no contig lengths, and"

# The line is validate-setup.sh's: 1 of 20 (5%) goes on; 1 of 19 (5.3%) and
# 2 of 20 (10%) stop, and the rate printed is above 5.
spot_vcf "${WORK}/spot_5.vcf" 19 1
run_precheck "${WORK}/spot_5.vcf"
if [ "$RC" -eq 0 ] && grep -q 'REF bases differ from the reference in 1 of 20 compared records (5.0%)$' <<<"$OUT"; then
  pass "VCF_PRECHECK lets 5% different REF bases through"
else
  fail "VCF_PRECHECK on 1 of 20 REF bases different: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi
one_stream "VCF_PRECHECK on a good file" "S1: REF bases differ from the reference in 1 of 20 compared records (5.0%)" \
  "S1: FILTER counts PASS=20 .=0 other=0" "S1: gVCF none, reference-block records 0" \
  "S1: no sex declared: not checked against the VCF"
spot_vcf "${WORK}/spot_19.vcf" 18 1
run_precheck "${WORK}/spot_19.vcf"
if [ "$RC" -ne 0 ] && grep -q 'they differ in 1 of 19 compared records (5.3%)' <<<"$OUT"; then
  pass "VCF_PRECHECK stops at 1 of 19 different REF bases, and prints 5.3%"
else
  fail "VCF_PRECHECK on 1 of 19 REF bases different: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi
spot_vcf "${WORK}/spot_10.vcf" 18 2
run_precheck "${WORK}/spot_10.vcf"
if [ "$RC" -ne 0 ] && grep -q 'they differ in 2 of 20 compared records (10.0%)' <<<"$OUT"; then
  pass "VCF_PRECHECK stops at 10% different REF bases"
else
  fail "VCF_PRECHECK on 2 of 20 REF bases different: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# The first 1000 records, and past them one record of each 100 kb window: the
# windows start every 5 Mb, so records 1001 to 1200 here are in none.
spot_vcf "${WORK}/spot_1000.vcf" 1000 200
run_precheck "${WORK}/spot_1000.vcf"
if [ "$RC" -eq 0 ] && grep -q 'differ from the reference in 0 of 1000 compared records' <<<"$OUT"; then
  pass "VCF_PRECHECK compares the first 1000 records, not the whole file"
else
  fail "VCF_PRECHECK on 1200 records: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi
spot_vcf "${WORK}/spread.vcf" 1000 0 chr1 200000
printf 'chr1\t%d\t.\tT\tA\t50\tPASS\t.\tGT\t0/1\n' 2500500 2500600 7500500 7500600 >> "${WORK}/spread.vcf"
run_precheck "${WORK}/spread.vcf"
if [ "$RC" -eq 0 ] && grep -q 'differ from the reference in 2 of 1002 compared records' <<<"$OUT"; then
  pass "VCF_PRECHECK also compares one record of each window along the genome"
else
  fail "VCF_PRECHECK on records spread along chr1: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# Records that can tell nothing do not use up the 1000: a file that starts with
# 1000 of them (the first bases of chr1) and goes on with another build's is
# refused, and so is one where they are 30,000.
for lead in 1000 30000; do
  spot_vcf "${WORK}/late.vcf" "$lead" 0 chr1 100000
  awk 'BEGIN { for (i = 1; i <= 100; i++) printf "chr1\t%d\t.\tT\tA\t50\tPASS\t.\tGT\t0/1\n", 10000300 + i }' >> "${WORK}/late.vcf"
  run_precheck "${WORK}/late.vcf"
  if [ "$RC" -eq 1 ] && grep -q "Sample 'S1': input.vcf.gz is not on GRCh38" <<<"$OUT" \
     && grep -q 'they differ in 100 of 100 compared records (100.0%)' <<<"$OUT"; then
    pass "VCF_PRECHECK reads past ${lead} records that cannot tell the builds apart and refuses the 100 that can"
  else
    fail "VCF_PRECHECK on ${lead} records that tell nothing, then another build's: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
  fi
done

# A record that is repeated is one piece of evidence, so it does not use up the
# 1000 either: neither the same line, nor its REF in small letters, nor
# another ALT of it.
for repeat in same case alt; do
  spot_vcf "${WORK}/repeated.vcf" 1 0
  awk -v how="$repeat" 'BEGIN { for (i = 2; i <= 1000; i++) printf "chr1\t10000301\t.\t%s\t%s\t50\tPASS\t.\tGT\t0/1\n", \
      (how == "case" && i % 2 ? "g" : "G"), (how == "alt" && i % 2 ? "C" : "A")
    for (i = 1; i <= 100; i++) printf "chr1\t%d\t.\tT\tA\t50\tPASS\t.\tGT\t0/1\n", 10000400 + i }' >> "${WORK}/repeated.vcf"
  run_precheck "${WORK}/repeated.vcf"
  if [ "$RC" -eq 1 ] && grep -q "Sample 'S1': input.vcf.gz is not on GRCh38" <<<"$OUT" \
     && grep -q 'they differ in 100 of 101 compared records (99.0%)' <<<"$OUT"; then
    pass "VCF_PRECHECK counts 1000 repeats of one matching record (${repeat}) once and refuses the 100 records of another build after them"
  else
    fail "VCF_PRECHECK on 1000 repeats of one record (${repeat}), then another build's: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
  fi
done

# The header claims GRCh38 (a GRCh37 file whose contig lines were rewritten, or
# a converter that prints GRCh38's names over old positions): the REF bases
# still decide.
grch38_header "${WORK}/spot_all.vcf" > "${WORK}/claim_all.vcf"
run_precheck "${WORK}/claim_all.vcf"
if [ "$RC" -eq 1 ] && grep -q "Sample 'S1': input.vcf.gz is not on GRCh38. Its header gives GRCh38's contig lengths, but" <<<"$OUT" \
   && grep -q 'they differ in 20 of 20 compared records (100.0%)' <<<"$OUT" \
   && grep -q 'start from the FASTQ' <<<"$OUT" && ! grep -q 'FILTER counts' <<<"$OUT"; then
  pass "VCF_PRECHECK stops a VCF that claims GRCh38 lengths when its REF bases are not GRCh38's"
else
  fail "VCF_PRECHECK on a false GRCh38 header: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi
# With GRCh38 lengths one or two odd records are not a build: 2 of 20 go on,
# with the count in the log. Three of 20 stop.
grch38_header "${WORK}/spot_10.vcf" > "${WORK}/claim_10.vcf"
run_precheck "${WORK}/claim_10.vcf"
if [ "$RC" -eq 0 ] && grep -q 'REF bases differ from the reference in 2 of 20 compared records (10.0%)$' <<<"$OUT"; then
  pass "VCF_PRECHECK lets two odd records through under GRCh38 lengths, and logs them"
else
  fail "VCF_PRECHECK on 2 of 20 under GRCh38 lengths: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi
spot_vcf "${WORK}/spot_15.vcf" 17 3
grch38_header "${WORK}/spot_15.vcf" > "${WORK}/claim_15.vcf"
run_precheck "${WORK}/claim_15.vcf"
if [ "$RC" -eq 1 ] && grep -q 'they differ in 3 of 20 compared records (15.0%)' <<<"$OUT"; then
  pass "VCF_PRECHECK stops at 3 of 20 under GRCh38 lengths"
else
  fail "VCF_PRECHECK on 3 of 20 under GRCh38 lengths: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# chr1 up to 177417 has the same positions in GRCh37 and GRCh38 (as do the
# start of chr9 and chrM), so a match there shows nothing and a mismatch is no
# sign of another build. Neither is a REF with N in it.
spot_vcf "${WORK}/spot_same.vcf" 20 20 chr1 100000
run_precheck "${WORK}/spot_same.vcf"
if [ "$RC" -eq 0 ] && grep -q 'no record that could tell GRCh38 from GRCh37: REF bases not compared' <<<"$OUT" \
   && grep -q "WARNING: S1: nothing in input.vcf.gz shows its build" <<<"$OUT" \
   && grep -q '; build not proven: 0 records that can tell GRCh38 from another build$' <<<"$OUT"; then
  pass "VCF_PRECHECK does not count records where the two builds have the same positions"
else
  fail "VCF_PRECHECK on records before chr1:177417: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi
# GRCh38 lengths in the header are the file's own claim: with no record to
# compare the run still says that nothing proves the build. main.nf warns.
grch38_header "${WORK}/spot_same.vcf" > "${WORK}/claim_same.vcf"
run_precheck "${WORK}/claim_same.vcf"
if [ "$RC" -eq 0 ] && grep -q "WARNING: S1: only the header of input.vcf.gz says that it is on GRCh38" <<<"$OUT" \
   && grep -q '; build not proven: 0 records' <<<"$OUT"; then
  pass "VCF_PRECHECK says when only the header claims GRCh38"
else
  fail "VCF_PRECHECK on GRCh38 lengths and no record to compare: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi
grep -qF "counts.contains('build not proven')" "${REPO}/main.nf" || fail "main.nf does not read the note VCF_PRECHECK gives on an unproven build"
run_precheck "${WORK}/spot_5.vcf"
if [ "$RC" -eq 0 ] && ! grep -q 'build not proven' <<<"$OUT"; then
  pass "VCF_PRECHECK gives no such note on 20 compared records"
else
  fail "VCF_PRECHECK on 20 compared records: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi
awk -F'\t' -v OFS='\t' '!/^#/ { $4 = "N" } { print }' "${WORK}/spot_all.vcf" > "${WORK}/spot_n.vcf"
run_precheck "${WORK}/spot_n.vcf"
if [ "$RC" -eq 0 ] && grep -q 'no record that could tell GRCh38 from GRCh37' <<<"$OUT"; then
  pass "VCF_PRECHECK does not read REF N as a difference"
else
  fail "VCF_PRECHECK on REF N: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# Records on a contig the reference lacks are left out, not compared.
spot_vcf "${WORK}/spot_chr2.vcf" 0 20 chr2
run_precheck "${WORK}/spot_chr2.vcf"
if [ "$RC" -eq 0 ] && grep -q 'no record that could tell GRCh38 from GRCh37: REF bases not compared' <<<"$OUT"; then
  pass "VCF_PRECHECK leaves out records on contigs the reference lacks"
else
  fail "VCF_PRECHECK on records off the reference: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# Listed case 1 (docs/design/cache-keys.md): the user's index is not the
# data's. Made before the chrM record was added, it lists chr1 only, so a
# reader that trusts it (bcftools index -s, then the ClinVar screen's
# targets) never looks at chrM. The prepared index must come from the data.
run_precheck "${FIX}/one_sample.vcf" false "$(printf 'chr1\t.\t2')"
if [ "$RC" -eq 0 ]; then
  contigs=$(cd "$TASK_DIR" && PATH="${WORK}/bin:${PATH}" bcftools index -s checked/input.vcf.gz | cut -f1 | sort | paste -sd, -)
  if [ "$contigs" = "chr1,chrM" ]; then
    pass "case 1: a stale user index without chrM cannot hide the chrM record (the prepared index is built from the data)"
  else
    fail "case 1: the prepared index lists ${contigs:-nothing}, not chr1,chrM: the user's stale index was passed on"
  fi
  if [ -L "${TASK_DIR}/checked/input.vcf.gz.tbi" ]; then
    fail "case 1: the prepared index is a link to the user's index"
  fi
else
  fail "VCF_PRECHECK on a VCF with a stale index: rc=${RC}, output: $(tr '\n' '|' <<<"$OUT")"
fi

# CLINVAR_SCREEN prints notices just before it can stop, so it writes one stream too. A stand-in for the tools takes it
# to the stop after the ledger: ClinVar has one record, and none of the sample's is left after the filter.
# shellcheck disable=SC2016  # the pattern is Groovy text
sed "s/\${has_gvcf == 'yes' [^}]*}/--no-gvcf /" "${REPO}/modules/local/clinvar_screen/main.nf" > "${WORK}/screen.nf"
render "${WORK}/screen.nf" clinvar=clinvar.vcf.gz clinvar_norm=clinvar_norm.vcf.gz floor_line= genes_arg= genes_notice= genes_unchanged= genes_verify= has_conflicting=no has_gvcf=no meta.id=S1 min_dp=10 min_gq=30 params.outdir=out \
  reference_fai=ref.fa.fai reference=ref.fa sites=sites.tsv task.process=CLINVAR_SCREEN vcf=input.vcf.gz > "${WORK}/screen.sh"
mkdir "${WORK}/screenbin"
cat > "${WORK}/screenbin/bcftools" <<'FAKE'
#!/usr/bin/env bash
case "$*" in
  "query -f %CHROM\\n "*) echo chr1 ;;
  "index -s "*) printf 'chr1\t.\t1\n' ;;
  "index -n clinvar_norm.vcf.gz") echo 1 ;;
  "index -n "*) echo 0 ;;
  "query -f "*) printf 'chr1\t100\tA\tG\t.\n' ;;
esac
FAKE
printf '#!/bin/sh\necho "ClinVar build check of clinvar.vcf.gz"\n' > "${WORK}/screenbin/og"
chmod +x "${WORK}/screenbin/bcftools" "${WORK}/screenbin/og"
TASK_DIR=$(mktemp -d "${WORK}/task.XXXXXX")
printf 'chr1\t248956422\n' > "${TASK_DIR}/ref.fa.fai"
: > "${TASK_DIR}/clinvar.vcf.gz"
RC=0
(cd "$TASK_DIR" && PATH="${WORK}/screenbin:${REPO}/bin:${PATH}" bash -euo pipefail "${WORK}/screen.sh" > .command.out 2> .command.err) || RC=$?
[ "$RC" -eq 1 ] || fail "CLINVAR_SCREEN with no record left: rc=${RC}, not 1"
one_stream "CLINVAR_SCREEN on a refusal" "ClinVar build check of clinvar.vcf.gz" \
  "NOTICE: input.vcf.gz has no PASS record; using records with FILTER '.' or PASS" \
  "ERROR: no records left after the '.,PASS' filter on the shared contigs"

fi

render "${REPO}/modules/local/input_validation/main.nf" task.process=GVCF_PRECHECK \
  vcf=variants/input.vcf.gz vcf_index=variants/input.vcf.gz.tbi \
  gvcf=companion/input.g.vcf.gz gvcf_index=companion/input.g.vcf.gz.tbi \
  provenance=pair.txt reference_fai=ref.fa.fai validator=validator.sh \
  index_type=tbi vcf_index_type=tbi g=input.g.vcf.gz v=input.vcf.gz > "${WORK}/gvcf-precheck.sh"
# Use the same rendered blocks, stale indexes and assertions for the fake and
# for the pinned tools. A fresh index exposes MT even without a header line.
if [ "${1:-}" = --real-mt ]; then
  tools=real
  bcftools --version | sed -n '1,2p'
  tabix --version | sed -n '1p'
  bgzip --version | sed -n '1p'
else
  tools=fake
  export PATH="${WORK}/bin:$PATH"
fi
awk -F'\t' -v OFS='\t' '
  /^##contig/ { sub(/ID=chrM,/, "ID=MT,"); sub(/ID=chr1,length=[0-9]+/, "ID=chr1,length=10001500") }
  $1 == "chrM" { $1 = "MT" }
  { print }' "$FIX/one_sample.vcf" > "$WORK/pair.vcf"
sed 's/,length=[0-9]*>/>/' "$WORK/pair.vcf" > "$WORK/alias.vcf"
for name in alias pair; do
  grep -v '^##contig=<ID=MT' "$WORK/$name.vcf" > "$WORK/$name-missing.vcf"
done

stale_input() {
  local text=$1 dest=$2
  if [ "$tools" = real ]; then
    grep -v '^MT' "$text" | bgzip -c > "$dest.old.gz"
    tabix -p vcf "$dest.old.gz"
    bgzip -c "$text" > "$dest"
    mv "$dest.old.gz.tbi" "$dest.tbi"
  else
    gzip -c "$text" > "$dest"
    printf 'chr1\t.\t2\n' > "$dest.tbi"
  fi
  touch -r "$dest" "$dest.tbi"
  [ "$(bcftools index -s "$dest" | cut -f1)" = chr1 ]
}

mt_case() (
  set -euo pipefail
  local label=$1 primary=$2 companion=${3:-} refused=${4:-}
  local task=precheck output=checked/input.vcf.gz rc=0 records contigs
  echo "Checking $tools $label"
  cd "$(mktemp -d "$WORK/mt.XXXXXX")"
  ln -s "$REPO/scripts/lib/input-validation.sh" validator.sh
  ln -s "$WORK/ref.fa" .
  ln -s "$WORK/ref.fa.fai" .
  if [ -z "$companion" ]; then
    stale_input "$WORK/$primary.vcf" input.vcf.gz
  else
    task=gvcf-precheck
    output=checked/input.g.vcf.gz
    mkdir variants companion
    stale_input "$WORK/$primary.vcf" variants/input.vcf.gz
    stale_input "$WORK/$companion.vcf" companion/input.g.vcf.gz
    bash validator.sh record-pair DeepVariant run-1 "test pair" variants/input.vcf.gz variants/input.vcf.gz.tbi \
      companion/input.g.vcf.gz companion/input.g.vcf.gz.tbi > pair.txt
  fi
  bash -euo pipefail "$WORK/$task.sh" > task.log 2>&1 || rc=$?
  cat task.log
  if [ -n "$refused" ]; then
    [ "$rc" -eq 1 ]
    grep -Fq "$refused: MT lacks the declared contig length" task.log
    grep -Fq 'declare ##contig=<ID=MT,length=16569>' task.log
  else
    [ "$rc" -eq 0 ]
    records=$(gzip -dc "$output" | awk -F'\t' '!/^#/ {print $1}' | paste -sd, -)
    contigs=$(bcftools index -s "$output" | cut -f1 | sort | paste -sd, -)
    echo "records $records, index $contigs"
    [ "$records" = chr1,chr1,chrM ] && [ "$contigs" = chr1,chrM ] || exit 1
    gzip -dc "$output" | grep -E '^##contig=<ID=chrM[,>]' >/dev/null
    if [ -n "$companion" ]; then
      # A fresh index cannot stand in for the one bound by the pair record.
      printf 'changed\n' >> variants/input.vcf.gz.tbi
      rm -rf checked norm fresh
      if bash -euo pipefail "$WORK/$task.sh" > retry.log 2>&1; then
        echo 'FAIL: changed index passed the pair check' >&2
        exit 1
      fi
      grep -F 'companion provenance does not bind' retry.log
    fi
  fi
  pass "$tools $label"
)
mt_case 'VCF declared MT' alias
mt_case 'VCF undeclared MT' alias-missing
mt_case 'pair declared MT' pair pair
mt_case 'pair undeclared MT in both files' pair-missing pair-missing fresh/input.vcf.gz
mt_case 'pair undeclared MT only in gVCF' pair pair-missing checked/input.g.vcf.gz
mt_case 'pair undeclared MT only in VCF' pair-missing pair fresh/input.vcf.gz

echo ""
if [ "$FAILS" -gt 0 ]; then
  echo "${FAILS} check(s) failed"
  exit 1
fi
echo "All checks passed"
