# shellcheck shell=bash
# identity.sh: tie an input to the sample a step works for
# (docs/design/sample-identity.md). og identity decides; this file runs the
# tools it needs around it. It parses under bash 3.2.
#
#   identity_check SAMPLE ROLE INPUT GENOME_DIR WORK [ROSTER] [HEADER]
#     og identity format first reads INPUT's format from its bytes and
#     refuses it when ROLE (bam, cram, vcf or gvcf) claims another; nothing
#     reads INPUT before that, and the sites query below uses the format
#     the bytes show. og identity plan reads INPUT's label and refuses a
#     label that is another row's declared name (ROSTER). When the
#     genotype rule applies and IDENTITY_SITES names somalier's sites file,
#     somalier extract makes a sketch of INPUT in WORK (a folder that exists,
#     outside every sample folder) and somalier relate compares it with each
#     anchor og names, by the method og names for the pair: plain (relate
#     as it is, never --unknown, so a VCF that lists only its variant calls
#     is compared at the sites both inputs called) or none (a chip VCF:
#     nothing to run). The sketch is made
#     under plan's token: --sample-prefix og-<first 32 hex of it>- puts the
#     token into the name the sketch stores, and relate writes that name
#     into each pairs table. For a VCF without reference blocks og identity
#     exact-sketch then keeps the sketch to the VCF's exact panel calls
#     (somalier reads a symbolic record spanning a site, a <DEL>, as a
#     hom-ref call there) and renames it from og-<token>- to
#     og.exact-<mask digest>-; bind refuses a VCF's sketch without that head.
#     Messages name the row by its samplesheet position (ROSTER) and
#     IDENTITY_COLUMN, the column, never by the sample's name. og identity
#     bind gets the token plan printed,
#     refuses if anything plan read has changed since (the input, an index
#     beside it, the reference, the sites file or an anchor), refuses a
#     sketch or a table not made under it, then decides and writes the
#     private record under
#     GENOME_DIR/.owngenome-identity. plan and bind get the run's policy:
#     --sites IDENTITY_SITES (og keeps its panel digest with each sketch)
#     and the override, so a decision kept from a run with another policy
#     is made again. Without IDENTITY_SITES nothing is compared: they get
#     --no-sites, keep the label rules, and bind a pairing as not checked
#     with a WARNING (a refusal needs a check that ran). A VCF or gVCF
#     whose contigs are named 1, 2 ... rather than chr1, chr2 ... (the
#     pipeline's input checks rename them later) is sketched against a copy
#     of the sites with chr dropped: the same sites in the same order, so
#     its sketch compares with one made on the original. The copy is made
#     once per sites file (its name carries the file's cksum), and plan and
#     bind get it as --extract-sites, so og checks its panel against the
#     run's before anything is bound. IDENTITY_ATTEMPT, when set, names this
#     try of the row (--attempt): the inputs bound under the latest one are
#     the sample's current inputs. Prints bind's label, verdict, kind, status and note lines; a
#     refusal is og's ERROR line and return 1. IDENTITY_REF
#     is the reference FASTA, IDENTITY_RUN the run's name, IDENTITY_ASSAY
#     wgs (the default) or exome (a claim og checks for its spelling only:
#     coverage comes from the bytes, so it changes nothing), and
#     OG_IDENTITY_UNVERIFIED=accept the operator's override.
#   identity_row SAMPLE GENOME_DIR WORK ROSTER PRIOR STATUS ROLE[:COLUMN] FILE INDEX...
#     Binds a samplesheet row's inputs, each as three words (INDEX may be
#     empty, and no word is parsed, so any file name passes; COLUMN names
#     the samplesheet column when it is not the role's own), starting from
#     the records in PRIOR (a run's .owngenome-identity folder, or a missing
#     path). The input of the role the sample's anchor was bound from goes
#     first (og identity anchor-role), so an anchor bound without a sketch is
#     sketched again before the others are compared with it; the rest keep
#     the order given, and the first one sets the anchor of a new sample.
#     It writes STATUS: the
#     sample's identity status for the report (verified, single_source,
#     not_checked or inconclusive_override) and its note, the status in
#     words, with no label or genotype; and a `shared yes` row when an input
#     carries a label another sample holds and was not settled against it,
#     so a one-input row paired that way is told apart from a lone source.
#     The file is written whole or not at all. A step that fails here (the
#     records in PRIOR cannot be copied, INDEX is missing or is not the one
#     htslib would open for its file (identity_index), STATUS cannot be written) is an ERROR naming the row and column,
#     and return 1: each is checked where it runs, as `set -e` does nothing
#     inside a caller's `if` or `||`.
#     Each call is a new attempt (IDENTITY_ATTEMPT): an input of an earlier
#     try that this one does not stage keeps its record but no longer
#     counts as the sample's.
#
# The tools run through two hooks a caller may define again: identity_og ARGS
# runs `og ARGS`, identity_somalier CMD... runs CMD where somalier is. Paths
# are the ones those tools see. No line here prints a sketch, a genotype,
# the record's path, a sample's name or a label: a message names the
# samplesheet row and column (identity_where), with counts and relatedness
# from og.

identity_og() { og "$@"; }
identity_somalier() { "$@"; }

# identity_fail WHERE WHY: the ERROR line of a step that failed here, and 1.
# The tool's own line is dropped where it runs: it would print a path.
identity_fail() { echo "ERROR: ${1}: ${2}" >&2; return 1; }

# identity_where SAMPLE ROSTER [COLUMN]: how a message names a row: its
# position in the samplesheet (ROSTER, as og identity roster reads it) and
# the column, never the sample's name.
identity_where() {
  local sample=$1 roster=$2 column=${3:-} row=""
  if [ -n "$roster" ] && [ -f "$roster" ]; then
    row=$(identity_og identity roster "$roster" | awk -v s="$sample" '$0 == s { print NR; exit }')
  fi
  if [ -n "$row" ]; then printf 'samplesheet row %s' "$row"; else printf 'a samplesheet row'; fi
  if [ -n "$column" ]; then printf ', column %s' "$column"; fi
  printf '\n'
}

# identity_absent PATH: PATH is not there. A lookup that failed in any other
# way (a parent that cannot be searched, a loop of links) is no absence, and
# neither is a link, at PATH or above it, whose target is gone. `[ -e ]` says
# no to all of them, so ls gives the reason. A `/` at the end of PATH goes
# first: with it, `[ -L ]` looks past the link for its missing target.
identity_absent() {
  local p=$1 why
  while :; do case "$p" in ?*/) p=${p%/} ;; *) break ;; esac; done
  if why=$(LC_ALL=C ls -d -- "$p" 2>&1 >/dev/null); then return 1; fi
  case "$why" in *"No such file or directory") ;; *) return 1 ;; esac
  while [ ! -e "$p" ]; do
    [ ! -L "$p" ] || return 1
    case "$p" in . | /) break ;; esac
    p=$(dirname -- "$p")
  done
}

# identity_index WHERE ROLE FILE INDEX: make INDEX the index htslib opens for FILE.
# htslib looks beside FILE for FILE.csi, FILE's name with .csi in place of its
# last suffix, then FILE.bai (.crai, .tbi). A `.` that opens the whole path is
# no suffix (og's index_of: a file given as `.vcf` has no such second name).
# One already there, from an earlier try or the user's own, must be INDEX
# itself or hold the same bytes: it is never replaced, as it may be the
# user's. With none there, INDEX is linked by its physical folder, as the
# kernel reads INDEX (`cd` alone takes `link/..` for the folder above the
# link), and the link is read back: one that does not give INDEX is removed.
identity_index() {
  local where=$1 role=$2 file=$3 index=$4 ext=${4##*.} c dir link
  if [ ! -f "$index" ] || [ ! -r "$index" ]; then
    identity_fail "$where" "the index given for the file is missing or cannot be read; nothing was bound"
    return 1
  fi
  case "${role}:${ext}" in
    *:csi) set -- "${file}.csi" ;;
    bam:bai | cram:crai | vcf:tbi | gvcf:tbi)
      case "${file#?}" in
        *.*) set -- "${file}.csi" "${file%.*}.csi" "${file}.${ext}" ;;
        *) set -- "${file}.csi" "${file}.${ext}" ;;
      esac ;;
    *) identity_fail "$where" "the index given for the file is not of a kind htslib opens for its format (.csi, else .bai for a BAM, .crai for a CRAM, .tbi for a VCF); nothing was bound"; return 1 ;;
  esac
  for c in "$@"; do
    [ -e "$c" ] || [ -L "$c" ] || continue
    if [ "$c" -ef "$index" ] || cmp -s "$c" "$index" 2>/dev/null; then return 0; fi
    identity_fail "$where" "an index already beside the file is not the one given for it, and it is the one that would be read; remove it or give it in the samplesheet. Nothing was bound"
    return 1
  done
  link="${file}.${ext}"
  { dir=$(CDPATH='' cd -P -- "$(dirname -- "$index")" && pwd -P) &&
    ln -s -- "${dir}/$(basename -- "$index")" "$link"; } 2>/dev/null ||
    { identity_fail "$where" "the file's index could not be put beside it; nothing was bound"; return 1; }
  if ! { [ "$link" -ef "$index" ] || cmp -s "$link" "$index" 2>/dev/null; }; then
    rm -f -- "$link" 2>/dev/null
    identity_fail "$where" "the file's index could not be put beside it; nothing was bound"
    return 1
  fi
}

# identity_sites_for ROLE INPUT WORK: the sites file somalier extract reads
# (ROLE: the role INPUT's bytes show, from og identity format)
# for INPUT: IDENTITY_SITES, or a copy in WORK with chr dropped from its
# contigs when INPUT is a VCF or gVCF whose first record names 1 ... 22, X
# or Y and the sites name chr1 ... chr22. The copy's name carries the
# cksum of IDENTITY_SITES, so a copy made from another sites file is never
# read; og checks its panel too (--extract-sites).
identity_sites_for() {
  local role=$1 input=$2 work=$3 chrom site key copy
  case "$role" in vcf | gvcf) ;; *) printf '%s\n' "$IDENTITY_SITES"; return 0 ;; esac
  # Each reader stops at the first record; its writer may end on SIGPIPE.
  chrom=$(gzip -dcf "$input" 2>/dev/null | awk -F'\t' '!/^#/ { print $1; exit }' || true)
  site=$(gzip -dcf "$IDENTITY_SITES" 2>/dev/null | awk -F'\t' '!/^#/ { print $1; exit }' || true)
  case "$site" in chr*) ;; *) printf '%s\n' "$IDENTITY_SITES"; return 0 ;; esac
  if printf '%s\n' "$chrom" | grep -qxE '[1-9]|1[0-9]|2[0-2]|X|Y'; then
    key=$(cksum < "$IDENTITY_SITES" | awk '{ print $1 "-" $2 }')
    copy="${work}/sites-nochr-${key}.vcf"
    if [ ! -s "$copy" ]; then
      { gzip -dcf "$IDENTITY_SITES" | sed -e 's/^chr//' -e 's/ID=chr/ID=/' > "${copy}.$$" &&
        mv -f "${copy}.$$" "$copy"; } 2>/dev/null || return 1
    fi
    printf '%s\n' "$copy"
  else
    printf '%s\n' "$IDENTITY_SITES"
  fi
}

# Accept the complete TSV protocol only. Never forward unparsed output
# (even successful usage text) to a task log or a status file.
identity_reply() {
  awk -F '\t' -v mode="$1" '
    NR == 1 && NF == 2 && $1 == "label" { next }
    NR == 2 && NF == 2 && $1 == "verdict" && $2 ~ /^(unlabelled|declared|known-alias|new-alias|shared-label)$/ { next }
    NR == 3 && NF == 2 && $1 == "kind" && $2 ~ /^(dense|vcf|chip)$/ { next }
    mode == "plan" {
      if (NR == 4 && NF == 2 && $1 == "action" && $2 ~ /^(none|sketch)$/) next
      if (NR > 4 && !token && NF == 4 && $1 == "compare" && length($2) && length($3) && $4 ~ /^(none|plain)$/) next
      if (NR > 4 && !token && NF == 2 && $1 == "token" && length($2) == 64 && $2 ~ /^[0-9a-f]+$/) { token = $2; next }
      if (NR > 5 && token && !done && NF == 2 && $1 == "prefix" && $2 == ("og-" substr(token,1,32) "-")) { done = 1; next }
    }
    mode == "bind" && NF == 2 {
      if (NR == 4 && $1 == "status" && $2 ~ /^(verified|single_source|not_checked|inconclusive_override)$/) next
      if (NR == 5 && $1 == "note" && length($2)) { done = 1; next }
    }
    { bad = 1; exit }
    END { exit (bad || !done) }
  ' || { echo "ERROR: ${2}: invalid identity ${1} reply" >&2; return 1; }
}

identity_check() {
  local sample=$1 role=$2 input=$3 genome=$4 work=$5 roster=${6:-} header=${7:-}
  local plan prefix name key with path method n=0 reply dir sketch f count=0 sites seen where column row
  local -a common extra
  # The samplesheet column the input came from (IDENTITY_COLUMN, set by
  # identity_row), else the role: every message names the row and column.
  column=${IDENTITY_COLUMN:-$role}
  where=$(identity_where "$sample" "$roster" "$column")
  row=$(printf '%s\n' "$where" | awk '$1 == "samplesheet" && $2 == "row" { sub(",", "", $3); print $3 }')
  common=(--genome-dir "$genome" --sample "$sample" --role "$role" --column "$column" --input "$input"
    --run "${IDENTITY_RUN:-}" --assay "${IDENTITY_ASSAY:-wgs}")
  extra=()
  # The role the bytes show, checked before anything reads the input as
  # the role it claims.
  seen=$(identity_og identity format --role "$role" ${row:+--row "$row"} --column "$column" --input "$input") || return 1
  if [ "$seen" != $'format\t'"$role" ]; then
    echo "ERROR: ${where}: invalid identity format reply" >&2
    return 1
  fi
  seen=$role
  [ -z "${IDENTITY_REF:-}" ] || common+=(--reference "$IDENTITY_REF")
  [ -z "$roster" ] || common+=(--roster "$roster")
  [ -z "$header" ] || common+=(--header "$header")
  if [ -n "${IDENTITY_SITES:-}" ]; then
    # The sites file extraction will read, made before plan, so plan and
    # bind check it against the run's panel.
    sites=$(identity_sites_for "$seen" "$input" "$work") ||
      { identity_fail "$where" "the somalier sites file could not be copied with the file's contig names"; return 1; }
    common+=(--sites "$IDENTITY_SITES" --extract-sites "$sites")
  else
    common+=(--no-sites)
  fi
  [ -z "${IDENTITY_ATTEMPT:-}" ] || common+=(--attempt "$IDENTITY_ATTEMPT")
  if [ "${OG_IDENTITY_UNVERIFIED:-}" = accept ]; then common+=(--allow-unverified); fi
  plan=$(identity_og identity plan "${common[@]}") || return 1
  identity_reply plan "$where" <<<"$plan" || return 1
  extra+=(--token "$(printf '%s\n' "$plan" | awk -F'\t' '$1 == "token" { print $2 }')")
  prefix=$(printf '%s\n' "$plan" | awk -F'\t' '$1 == "prefix" { print $2 }')
  if grep -Fxq $'action\tsketch' <<<"$plan" && [ -n "${IDENTITY_SITES:-}" ]; then
    # The name inside the sketch starts with plan's token, so bind can tell
    # a sketch, or a pairs table, made under another plan; the anchor keeps
    # it. somalier takes SOMALIER_SAMPLE_NAME for a BAM or CRAM only: a
    # VCF's or gVCF's sketch is named after its sample column, whatever the
    # variable says. So each extract writes to a folder of its own,
    # --sample-prefix puts the token in the name inside, and the one sketch
    # written there is the input's.
    name="og-identity-${role}-$$-${RANDOM}"
    dir="${work}/${name}"
    mkdir -p "$dir" 2>/dev/null ||
      { identity_fail "$where" "the work folder for the file's sketch could not be made"; return 1; }
    if ! identity_somalier env SOMALIER_SAMPLE_NAME="$role" somalier extract -d "$dir" --sample-prefix "$prefix" \
        --sites "$sites" -f "${IDENTITY_REF:?identity_check needs IDENTITY_REF}" "$input" > /dev/null 2>&1; then
      echo "ERROR: ${where}: somalier extract failed on the file; its genotypes could not be read" >&2
      return 1
    fi
    for f in "$dir"/*.somalier; do
      [ -e "$f" ] || continue
      count=$((count + 1))
      sketch=$f
    done
    if [ "$count" -ne 1 ]; then
      echo "ERROR: ${where}: somalier extract wrote ${count} sketches for the file; one was expected" >&2
      return 1
    fi
    # A VCF without reference blocks is compared at its exact panel calls
    # only: somalier reads a symbolic record spanning a site (a <DEL>) as a
    # hom-ref call there. og keeps the sketch to the exact calls and renames
    # it to the og.exact- head; bind refuses a VCF's sketch without it.
    if [ "$seen" = vcf ]; then
      identity_og identity exact-sketch --input "$input" --sites "$sites" --sketch "$sketch" \
        --prefix "$prefix" ${row:+--row "$row"} --column "$column" > /dev/null || return 1
    fi
    extra+=(--sketch "$sketch")
    while IFS=$'\t' read -r key with path method; do
      [ "$key" = compare ] && [ "$path" != - ] && [ "$method" != none ] || continue
      n=$((n + 1))
      # --sites on every call: only the sites file says which sites store
      # REF as the B allele. Never --unknown: an absent call is not hom-ref.
      if ! identity_somalier somalier relate --sites "$IDENTITY_SITES" -o "${work}/pairs-${n}." \
          "$sketch" "$path" > /dev/null 2>&1; then
        echo "ERROR: ${where}: somalier relate failed; the file could not be compared with the first input it is checked against" >&2
        return 1
      fi
      extra+=(--pairs "${with}=${work}/pairs-${n}.pairs.tsv")
    done <<<"$plan"
  fi
  reply=$(identity_og identity bind "${common[@]}" ${extra[@]+"${extra[@]}"}) || return 1
  identity_reply bind "$where" <<<"$reply" || return 1
  printf '%s\n' "$reply"
}

identity_row() {
  local sample=$1 genome=$2 work=$3 roster=$4 prior=$5 status_file=$6 role file index out status="" note="" shared="" count=0
  local anchor i row_at records="${genome}/.owngenome-identity"
  local -a rows
  local IDENTITY_ATTEMPT IDENTITY_COLUMN
  IDENTITY_ATTEMPT="${IDENTITY_RUN:-run}-$(date +%s)-$$-${RANDOM}"
  shift 6
  # The row's number, never the sample (identity_where).
  row_at=$(identity_where "$sample" "$roster")
  if [ $(($# % 3)) -ne 0 ] || [ "$#" -eq 0 ]; then
    identity_fail "$row_at" "identity_row takes each input as three words: ROLE[:COLUMN] FILE INDEX"
    return 1
  fi
  { mkdir -p "$records" "$work" && chmod 700 "$records" "$work"; } 2>/dev/null ||
    { identity_fail "$row_at" "the private folder of the identity records could not be made"; return 1; }
  # A missing PRIOR is a first run. One that is there is copied whole: a
  # record left out would pass its sample's labels as free.
  if ! identity_absent "$prior"; then
    cp -R "${prior}/." "${records}/" 2>/dev/null ||
      { identity_fail "$row_at" "the identity records of the earlier runs could not be copied; nothing was bound"; return 1; }
  fi
  anchor=$(identity_og identity anchor-role --genome-dir "$genome" --sample "$sample" ${roster:+--roster "$roster"}) || return 1
  if [ -n "$anchor" ]; then
    rows=("$@")
    for ((i = 3; i < ${#rows[@]}; i += 3)); do
      if [ "${rows[i]%%:*}" = "$anchor" ]; then
        set -- "${rows[@]:i:3}" "${rows[@]:0:i}" "${rows[@]:i+3}"
        break
      fi
    done
  fi
  while [ "$#" -gt 0 ]; do
    role=${1%%:*} file=$2 index=$3
    # ROLE:COLUMN: the samplesheet column the file came from, when it is
    # not the role's own (a CRAM row's BAM is bound as a BAM).
    case "$1" in *:*) IDENTITY_COLUMN=${1#*:} ;; *) IDENTITY_COLUMN=$role ;; esac
    shift 3
    count=$((count + 1))
    if [ -n "$index" ]; then
      identity_index "${row_at}, column ${IDENTITY_COLUMN}" "$role" "$file" "$index" || return 1
    fi
    out=$(identity_check "$sample" "$role" "$file" "$genome" "$work" "$roster") || return 1
    # Never the label line: a label is often the sample's name.
    printf '%s\n' "$out" | awk -F'\t' '$1 != "status" && $1 != "note" && $1 != "label"' >&2
    status=$(printf '%s\n' "$out" | awk -F'\t' '$1 == "status" { print $2 }')
    note=$(printf '%s\n' "$out" | awk -F'\t' '$1 == "note" { print $2 }')
    if grep -Fxq $'verdict\tshared-label' <<<"$out"; then shared=yes; fi
  done
  # Into the status file only, never the log. The last line: a label another
  # sample holds, not settled against it: the row is paired with that sample
  # even with one input, so a not_checked status is warned apart from a lone
  # source's. Written beside it and renamed, so no part of a status is left.
  if [ -n "$shared" ]; then shared=$'shared\tyes\n'; fi
  { [ ! -d "$status_file" ] &&
    printf 'key\tvalue\nsample\t%s\nidentity\t%s\ninputs\t%s\nnote\t%s\n%s' "$sample" "$status" "$count" \
      "$note" "$shared" > "${status_file}.$$" &&
    mv -f "${status_file}.$$" "$status_file"; } 2>/dev/null ||
    { rm -f "${status_file}.$$" 2>/dev/null; identity_fail "$row_at" "the identity status of the row could not be written"; return 1; }
}
