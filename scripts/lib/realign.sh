# shellcheck shell=bash
# Standalone 03. Sourcing these scripts imports only the argument builders.
# shellcheck source=../01b-fastp-qc.sh
. "${PGP_ROOT:?}/scripts/01b-fastp-qc.sh"
# shellcheck source=../02-alignment.sh
. "$PGP_ROOT/scripts/02-alignment.sh"
# shellcheck source=../02a-alignment-bwamem2.sh
. "$PGP_ROOT/scripts/02a-alignment-bwamem2.sh"

realign_fail() { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

# Only recovery and private indexing need writable space. Never traverse links
# in the store. All bulk work and the final generation share a filesystem.
realign_dir() {
  local dir
  for dir in "$@"; do
    [ ! -L "$dir" ] || realign_fail "Refusing a link in the recovery path."
    [ -d "$dir" ] || mkdir "$dir"
  done
}

realign_space() {
  local available required=$(( ($1 * 6 + 4) / 5 ))
  available=$(df -Pk "${RA_ROOT:?}" | awk 'END {print $4}')
  if [[ ! $available =~ ^[0-9]+$ ]] || (( available < required )); then
    realign_fail "Recovery needs $required KiB including headroom, $available KiB available."
  fi
}

realign_cleanup() {
  cache_end
  _cache_unstage
  if [ -n "${RA_TMP:-}" ] && [ ! -L "$RA_TMP" ]; then rm -rf -- "$RA_TMP"; fi
  if [ -n "${RA_DISK_LOCK:-}" ]; then lock_release "$RA_DISK_LOCK"; fi
  if [ -n "${CONTAINER_LOCK:-}" ]; then lock_release "$CONTAINER_LOCK"; fi
}

realign_calls_empty() {
  local f
  [ ! -L "${OUTPUT_DIR:?}" ] || realign_fail "Refusing a linked call directory."
  for f in "$OUTPUT_DIR/.og-written.sha256" "${VCF:?}"{,.tbi,.csi} "${GVCF:?}"{,.tbi,.csi,.pair.tsv}; do
    if [ -e "$f" ] || [ -L "$f" ]; then
      realign_fail "The VCF belongs to another or unverified alignment. Choose BAM or CRAM alone to realign and call into an empty results folder, or choose VCF-only Path C."
    fi
  done
}

# A CRAM UR can point to a local file even with networking disabled. Read
# only the header until reheader has removed every such field from the stream.
realign_cram() {
  local original=$1 ref=$2 dir=$3
  local -a mounts=(-v "$original:/source/reads.cram:ro")
  if [ -n "$ref" ]; then
    mounts+=(-v "$ref:/decode/ref.fa:ro" -v "$ref.fai:/decode/ref.fa.fai:ro")
  fi
  RA_CR_OPTIONS=("${mounts[@]}" -v "$dir:/private" -e REF_PATH=/private/md5/%s -e REF_CACHE=/private/md5/%s)
  mkdir "$dir/md5"
  # shellcheck disable=SC2016
  run_in "${RA_CR_OPTIONS[@]}" "${SAMTOOLS_IMAGE:?}" bash -euo pipefail -c '
    cd /private
    samtools view -H --no-PG /source/reads.cram |
      awk -F "\t" -v OFS="\t" '\''$1=="@SQ" {
        row=$1; for(i=2;i<=NF;i++) if($i !~ /^UR:/) row=row OFS $i
        print row; next
      } { print }'\'' > clean.sam
    test -s clean.sam
    if [ -f /decode/ref.fa ]; then
      samtools dict /decode/ref.fa > local.dict
      samtools faidx --fai-idx local.fai /decode/ref.fa
      cmp local.fai /decode/ref.fa.fai
    else
      : > local.dict
    fi
    awk -F "\t" '\''
      $1=="@SQ" {
        sn=md=""; for(i=2;i<=NF;i++) {
          if ($i~/^SN:/) sn=substr($i,4)
          if ($i~/^M5:/) md=tolower(substr($i,4))
        }
        if (FILENAME=="local.dict") { known[sn]=md; next }
        if (sn in known) {
          if(md!="" && known[sn]!=md) {print "Wrong CRAM reference for " sn ", required " md > "/dev/stderr"; exit 1}
        } else if (!seen[md]++) print sn "\t" md
      }'\'' local.dict clean.sam > required
  ' || realign_fail "Check CRAM_REF and its FAI or supply the original paired FASTQs."
}

# Decode the sanitized stream to stdout. No body reader sees the vendor header.
realign_decode() {
  # shellcheck disable=SC2016
  run_in "${RA_CR_OPTIONS[@]}" --cpus "${THREADS:?}" "$SAMTOOLS_IMAGE" bash -euo pipefail -c '
    cd /private
    options=()
    if [ -f /decode/ref.fa ]; then options+=(--reference /decode/ref.fa); fi
    if awk '\''/^@PG/ {last=$0} END {exit !(last~/store_md=1/ && last~/store_nm=1/)}'\'' clean.sam; then
      options+=(--input-fmt-option decode_md=0)
    fi
    samtools reheader -P clean.sam /source/reads.cram |
      samtools view -@ "$1" -u "${options[@]}" -
  ' _ "$THREADS"
}

realign_prefetch() {
  local dir=$1 sn md dest tmp
  # Only a missing-reference error permits a request. Probe all slices first.
  if realign_decode > /dev/null 2> "$dir/probe"; then return; fi
  if ! grep -Eiq 'failed to (populate|get|load|fetch) (the )?ref|unable to (get|find|fetch) (the )?ref|no reference found|reference .*not found' "$dir/probe" ||
      grep -Eiq 'mismatch|truncat|CRC|corrupt' "$dir/probe"; then
    realign_fail "CRAM decoding failed. Check the file and CRAM_REF or supply paired FASTQs."
  fi
  [ -s "$dir/required" ] || realign_fail "No missing reference sequence could be identified."
  while IFS=$'\t' read -r sn md; do
    [[ $md =~ ^[0-9a-f]{32}$ ]] || realign_fail "Missing or invalid M5 for $sn. Supply CRAM_REF or paired FASTQs."
  done < "$dir/required"
  while IFS=$'\t' read -r sn md; do
    dest="$dir/md5/$md"
    if [ ! -e "$dest" ]; then
      tmp=$(mktemp -d "$dir/fetch.XXXXXX")
      fetch_cram_sequence "$tmp" "$md" || realign_fail "Cannot fetch $sn ($md). Supply CRAM_REF or paired FASTQs."
      if ! { [ -f "$tmp/$md" ] && [ ! -L "$tmp/$md" ] && [ -s "$tmp/$md" ] &&
        [ "$(_digest md5 "$tmp/$md")" = "$md" ] && [ "$(LC_ALL=C tr -d '[:upper:]' < "$tmp/$md" | wc -c)" -eq 0 ]; }; then
        realign_fail "Bad reference bytes for $sn ($md). Supply CRAM_REF or paired FASTQs."
      fi
      take_name --new "$tmp/$md" "$dest"
    fi
    [ ! -L "$dest" ] && [ "$(_digest md5 "$dest")" = "$md" ] || realign_fail "Invalid cached reference for $sn ($md)."
  done < "$dir/required"
}

realign_private_match() {
  local dir="${RA_TMP:?}/private" bam c
  mkdir "$dir"
  bam="$dir/${SAMPLE:?}_sorted.bam"
  c=$(cpath "$bam")
  if [[ ${BAM:?} == *.cram ]]; then
    realign_cram "$BAM" "${REF:?}" "$RA_TMP"
    realign_decode | run_in -i "$SAMTOOLS_IMAGE" samtools view -b -o "$c" -
    # Compare independent decodes with the written BAM, including every tag.
    # shellcheck disable=SC2016
    realign_decode | run_in -i "$SAMTOOLS_IMAGE" bash -euo pipefail -c '
      samtools flagstat - > /tmp/source
      samtools flagstat "$1" > /tmp/result
      cmp /tmp/source /tmp/result' _ "$c"
    # shellcheck disable=SC2016
    realign_decode | run_in -i "$SAMTOOLS_IMAGE" bash -euo pipefail -c '
      rows() { samtools checksum -PCMc -b 0xfff -f0 -F0 -z all,cigarx -t "*" "$1" | tail -n +2 | LC_ALL=C sort; }
      rows - > /tmp/source
      rows "$1" > /tmp/result
      test -s /tmp/source && cmp /tmp/source /tmp/result' _ "$c"
  else
    cp "$BAM" "$bam"
  fi
  run_in "$SAMTOOLS_IMAGE" samtools index -@ "$THREADS" "$c"
  realign_validate "$bam"
  BAM=$bam
}

realign_validate() {
  local c
  c=$(cpath "$1")
  run_in -v "$PGP_ROOT/scripts/lib/input-validation.sh:/pgp-input-validation.sh:ro" \
    "$SAMTOOLS_IMAGE" bash /pgp-input-validation.sh alignment "$c" \
    "${REF_FASTA_C:?}" "$REF_FASTA_C.fai" "" "${SHORT_READ_MODEL-}"
  run_in "$SAMTOOLS_IMAGE" samtools view -c "$c" "$(awk 'NR==1 {print $1 ":1-1"}' "$REF.fai")" >/dev/null
}

realign_key() {
  local file
  {
    printf '%s\n' "realign-v${CACHE_RECIPE:?}" "$SAMPLE" "${BAM##*.}" "$REALIGN_ALIGNER" "$RA_PRESET" \
      "$REALIGN_TRIM" "$CRAM_REFGET" "$THREADS" "$SAMTOOLS_IMAGE" "${SAMTOOLS_HTTPS_IMAGE:?}" "$RA_IMAGE" "$FASTP_IMAGE"
    "$(og_bin)" --tree-hash || exit 1
    for file in "$BAM" "$REF" "$REF.fai" "$PGP_ROOT"/scripts/{lib/{input-validation,realign,common},01b-fastp-qc,02-alignment,02a-alignment-bwamem2,03-deepvariant}.sh; do
      _digest sha256 "$file" || exit 1
    done
    if [ -n "$CRAM_REF" ]; then
      _digest sha256 "$CRAM_REF" || exit 1
      _digest sha256 "$CRAM_REF.fai" || exit 1
    fi
  } | _digest sha256 -
}

realign_index_proof() {
  local prefix=$1 suffix recorded expected
  printf '%s\n' "$RA_IMAGE" "$RA_PRESET"
  _digest sha256 "$REF" || return 1
  _digest sha256 "$REF.fai" || return 1
  if [ "$REALIGN_ALIGNER" = bwamem2 ]; then
    [ -f "$prefix.bwa-mem2.md5" ] && [ ! -L "$prefix.bwa-mem2.md5" ] || return 1
    recorded=$(cat "$prefix.bwa-mem2.md5") || return 1
    expected=$(_digest md5 "$REF") || return 1
    [ "$recorded" = "$expected" ] || return 1
  fi
  for suffix in "${RA_EXT[@]}"; do
    [ -s "$prefix$suffix" ] && [ ! -L "$prefix$suffix" ] || return 1
    _digest sha256 "$prefix$suffix" || return 1
  done
}

realign_index() {
  local base=${REF%.gz} installed prefix
  if [ "$REALIGN_ALIGNER" = minimap2 ]; then
    installed="${base%.*}.sr.mmi"
    RA_EXT=("")
  else
    installed=$REF
    RA_EXT=(.0123 .amb .ann .pac .bwt.2bit.64)
  fi
  # A bare index, even a newer one, says nothing about its input or preset.
  for prefix in "$installed" "$RA_WORK"/index.*/"${installed##*/}"; do
    [ ! -L "${prefix%/*}" ] && [ -f "$prefix.realign.sha256" ] && [ ! -L "$prefix.realign.sha256" ] || continue
    if realign_index_proof "$prefix" > "$RA_TMP/check" && cmp -s "$RA_TMP/check" "$prefix.realign.sha256"; then
      RA_INDEX=$prefix
      return 0
    fi
  done
  prefix=$(mktemp -d "$RA_WORK/index.XXXXXX")
  RA_INDEX="$prefix/${installed##*/}"
  if [ "$REALIGN_ALIGNER" = minimap2 ]; then
    run_in --cpus "$THREADS" --memory 32g "$RA_IMAGE" minimap2 -x sr -t "$THREADS" -d "$(cpath "$RA_INDEX")" "$REF_FASTA_C"
  else
    _digest md5 "$REF" > "$RA_INDEX.bwa-mem2.md5"
    run_in --cpus "$THREADS" "$RA_IMAGE" bwa-mem2 index -p "$(cpath "$RA_INDEX")" "$REF_FASTA_C"
  fi
  realign_index_proof "$RA_INDEX" > "$RA_TMP/check"
  take_name --new "$RA_TMP/check" "$RA_INDEX.realign.sha256"
}

realign_pairs() {
  local id token rg original p q n single other left lhash right rhash i=0
  [ ! -L "$RA_WORK/reads" ] && [ ! -L "${REALIGN_EXTRACT_MANIFEST:?}" ] || realign_fail "Linked extraction checkpoint."
  while IFS=$'\t' read -r id token rg original p q n single other left lhash right rhash; do
    if ! { [[ $id == "$(printf 'g%02d' "$i")" && $token =~ ^[0-9]+$ && $rg == "@RG\tID:$id\tSM:$SAMPLE"* &&
       -n $original && $p =~ ^[0-9]+$ && $q =~ ^[0-9]+$ && $n =~ ^[1-9][0-9]*$ &&
       $single == 0 && $other == 0 && $left == "$id/R1.fq.gz" && $right == "$id/R2.fq.gz" ]] &&
      (( p - q == 2 * n )) && [ ! -L "$RA_WORK/reads/$id" ] &&
      same_bytes "$RA_WORK/reads/$left" "$lhash" && same_bytes "$RA_WORK/reads/$right" "$rhash"; }; then
      realign_fail "Invalid or changed extraction checkpoint. Move the work folder aside."
    fi
    i=$((i+1))
  done < "$REALIGN_EXTRACT_MANIFEST"
  (( i > 0 )) || realign_fail "No recovered pairs."
}

realign_extract() {
  local reads="$RA_TMP/reads" c
  cache_at REALIGN_SOURCE "$BAM"
  cache_at REALIGN_TARGET "$REF"
  cache_at REALIGN_DECODE "$CRAM_REF"
  cache_at REALIGN_EXTRACT_MANIFEST "$RA_WORK/extract.tsv"
  cache_step 03 extract
  cache_param identity "$RA_KEY"
  cache_image "$SAMTOOLS_IMAGE"
  cache_og
  if ! cache_hit; then
    mkdir "$reads"
    c=$(cpath "$reads")
    if [[ ${REALIGN_SOURCE:?} == *.cram ]]; then
      realign_cram "$REALIGN_SOURCE" "${REALIGN_DECODE:-}" "$RA_TMP"
      if [ "$CRAM_REFGET" = true ]; then realign_prefetch "$RA_TMP"; fi
    fi
    # The grouped SAM reaches the guard before fastq can discard repeated ends.
    # shellcheck disable=SC2016
    {
      if [[ $REALIGN_SOURCE == *.cram ]]; then realign_decode
      else run_in -v "$REALIGN_SOURCE:/source/input.bam:ro" "$SAMTOOLS_IMAGE" samtools view -u /source/input.bam; fi
    } | run_in -i --cpus "$THREADS" -v "$PGP_ROOT/bin:/pgp-bin:ro" "$SAMTOOLS_IMAGE" bash -euo pipefail -c '
      samtools collate -u -O -T "$1/spill" - |
        samtools view -h - |
        /pgp-bin/og setup realign route "$1" "$2"
    ' _ "$c" "$SAMPLE" > "${REALIGN_EXTRACT_MANIFEST:?}" ||
      realign_fail "Cannot recover all pairs. Check CRAM_REF or supply complete paired FASTQs."
    [ -s "$REALIGN_EXTRACT_MANIFEST" ] || realign_fail "Empty extraction manifest."
    [ ! -e "$RA_WORK/reads" ] && [ ! -L "$RA_WORK/reads" ] || realign_fail "Unverified reads exist. Move the work folder aside."
    mv "$reads" "$RA_WORK/reads"
    realign_pairs
    cache_seal
  else
    realign_pairs
  fi
}

realign_shards() {
  local id token rg original p q n single other left lhash right rhash dir kept shard
  local total=0 failed=0 discarded=0
  RA_SHARDS=()
  : > "$RA_TMP/groups"
  while IFS=$'\t' read -r id token rg original p q n single other left lhash right rhash; do
    dir=$(cpath "$RA_WORK/reads/$id")
    kept=$n
    if [ "$REALIGN_TRIM" = true ]; then
      mkdir "$RA_TMP/$id"
      local out
      out=$(cpath "$RA_TMP/$id")
      trim_pair "$dir/R1.fq.gz" "$dir/R2.fq.gz" "$out/R1.fq.gz" "$out/R2.fq.gz" "$out/fastp.json" "$out/fastp.html"
      kept=$(run_in -v "$PGP_ROOT/bin:/pgp-bin:ro" "$SAMTOOLS_IMAGE" /pgp-bin/og setup realign trimmed "$out" "$n")
      if [[ ! $kept =~ ^[1-9][0-9]*$ ]] || (( kept > n )); then realign_fail "Invalid fastp count."; fi
      dir=$out
    fi
    shard=$(cpath "$RA_TMP/$id.sorted.bam")
    # shellcheck disable=SC2016
    "$RA_ALIGN" "$rg" "$(cpath "$RA_INDEX")" "$dir/R1.fq.gz" "$dir/R2.fq.gz" |
      run_in -i --cpus "$THREADS" --memory "$((THREADS+4))g" "$SAMTOOLS_IMAGE" bash -euo pipefail -c '
        awk -v lib="$1" '\''/^@/ {print; next} {print $0 "\tZL:Z:" lib}'\'' |
          samtools fixmate -@ "$2" -u -m - - |
          samtools sort -@ "$2" -m 1G -T "$3.spill" -o "$3" -
      ' _ "$token" "$THREADS" "$shard"
    RA_SHARDS+=("$shard")
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$token" "$p" "$q" "$n" "$kept" "$single" "$other" >> "$RA_TMP/groups"
    total=$((total+p)); failed=$((failed+q)); discarded=$((discarded+n-kept))
  done < "$REALIGN_EXTRACT_MANIFEST"
  RA_EXPECT=$((total-failed-2*discarded))
  (( RA_EXPECT > 0 )) || realign_fail "No retained pairs."
  {
    printf 'source_primaries\t%s\nqc_failed\t%s\ndiscarded_pairs\t%s\nsingletons\t0\nother\t0\n' "$total" "$failed" "$discarded"
    awk -F '\t' '{print $1 "_library\t" $2 "\n" $1 "_primaries\t" $3 "\n" $1 "_qc_failed\t" $4 "\n" $1 "_pairs\t" $5 "\n" $1 "_retained\t" $6 "\n" $1 "_singletons\t" $7 "\n" $1 "_other\t" $8}' "$RA_TMP/groups"
  } > "$RA_TMP/summary"
}

realign_merge() {
  local c observed
  c=$(cpath "${REALIGN_BAM:?}")
  # shellcheck disable=SC2016
  run_in --cpus "$THREADS" "$SAMTOOLS_IMAGE" bash -euo pipefail -c '
    threads=$1 out=$2; shift 2
    if (( $# == 1 )); then cat "$1"
    else samtools merge -u -O BAM -o - "$@"; fi |
      samtools markdup -@ "$threads" --barcode-tag ZL -S --write-index -T "$out.tmp" - "$out##idx##$out.bai"
  ' _ "$THREADS" "$c" "${RA_SHARDS[@]}"
  # markdup closes the BAI before writing the BAM EOF block.
  touch -c "${REALIGN_BAM}.bai"
  observed=$(run_in "$SAMTOOLS_IMAGE" samtools view -c -F 0x900 "$c")
  READ_COUNT_CHECK=fail read_count_check "$observed" recovery "${REALIGN_COUNTS:?}" "$RA_EXPECT"
  cat "$RA_TMP/summary" >> "$REALIGN_COUNTS"
}

# Recount primary ends and verify the sample, RG and library on every shard
# after the merge. A count warning from an ordinary FASTQ run cannot apply.
realign_verify() {
  local bam=$1 counts=$2
  realign_validate "$bam"
  run_in "$SAMTOOLS_IMAGE" samtools view -h "$(cpath "$bam")" |
    awk -F '\t' -v sm="$SAMPLE" '
      FILENAME == ARGV[1] {
        split($1,k,"_")
        if(k[2]=="library") lib[k[1]]=$2
        if(k[2]=="retained") pairs[k[1]]=$2
        if($1=="primary_records") expect=$2
        next
      }
      /^@RG\t/ {
        id=sample=""
        for(i=2;i<=NF;i++) {
          if($i~/^ID:/) id=substr($i,4)
          if($i~/^SM:/) sample=substr($i,4)
        }
        if(sample!=sm || !(id in lib) || seen[id]++) bad=1
        next
      }
      /^@/ {next}
      {
        id=token=""
        for(i=12;i<=NF;i++) {
          if($i~/^RG:Z:/) id=substr($i,6)
          if($i~/^ZL:Z:/) token=substr($i,6)
        }
        if(!(id in seen) || "x" token != "x" lib[id]) bad=1
        if(int($2/256)%2 || int($2/2048)%2) next
        if(!($2%2) || int($2/512)%2 || (int($2/64)%2 == int($2/128)%2)) bad=1
        if(int($2/64)%2) r1[id]++; else r2[id]++
        n++
      }
      END {
        for(id in lib) if(pairs[id]<=0 || r1[id]!=pairs[id] || r2[id]!=pairs[id]) bad=1
        if(bad || !n || n!=expect) exit 1
      }' "$counts" - || realign_fail "Final BAM has invalid RG, library or primary counts."
}

realign_manifest() {
  local bam=$1 counts=$2 index=$3 b i t
  b=$(_digest sha256 "$bam") || return 1
  i=$(_digest sha256 "$bam.bai") || return 1
  t=$(_digest sha256 "$counts") || return 1
  printf '{"version":1,"key":"%s","sample":"%s","aligner":"%s","index":"%s","bam":"%s","bai":"%s","counts":"%s"}\n' \
    "$RA_KEY" "$SAMPLE" "$REALIGN_ALIGNER" "$index" "$b" "$i" "$t"
}

realign_commit() {
  local gen dir file stage hash index
  dir=$(mktemp -d "$RA_STORE/g.XXXXXXXX")
  gen=${dir##*/}
  stage=$(mktemp -d "$RA_STORE/.stage.XXXXXXXX")
  hash=$(_digest sha256 "${REALIGN_MANIFEST:?}")
  index=$(_digest sha256 "$RA_INDEX.realign.sha256")
  for file in "$REALIGN_BAM" "$REALIGN_BAM.bai" "$REALIGN_COUNTS" "$REALIGN_MANIFEST"; do
    [ -f "$file" ] && [ ! -L "$file" ] && [ ! "$file" -ef "$BAM" ] || realign_fail "Invalid publication source."
    if ! ln "$file" "$stage/${file##*/}" 2>/dev/null; then
      realign_space "$(( $(wc -c < "$file") / 1024 + 1 ))"
      cp "$file" "$stage/${file##*/}"
    fi
    _record "$stage/${file##*/}" "$dir/${file##*/}"
    take_name --new "$stage/${file##*/}" "$dir/${file##*/}"
  done
  flush "$dir/"* "$dir/.og-written.sha256" "$dir"
  printf '%s\t%s\t%s\n' "$gen" "$hash" "$index" > "$stage/complete"
  flush "$stage/complete"
  take_name --new "$stage/complete" "$RA_STORE/complete"
  rmdir "$stage"
  flush "$RA_STORE"
  BAM="$dir/${REALIGN_BAM##*/}"
}

realign_existing() {
  local gen hash index dir bam counts file
  [ -f "$RA_STORE/complete" ] && [ ! -L "$RA_STORE/complete" ] || realign_fail "Invalid recovery completion record."
  IFS=$'\t' read -r gen hash index < "$RA_STORE/complete"
  [[ $gen =~ ^g\.[a-zA-Z0-9]{8}$ && $hash =~ ^[a-f0-9]{64}$ && $index =~ ^[a-f0-9]{64}$ ]] ||
    realign_fail "Malformed recovery completion record."
  dir="$RA_STORE/$gen"
  bam="$dir/${SAMPLE}_sorted.bam"
  counts="$dir/${SAMPLE}_read_count.tsv"
  if [ -L "$dir" ] || ! same_bytes "$dir/manifest.json" "$hash"; then realign_fail "Changed recovery manifest."; fi
  for file in "$bam" "$bam.bai" "$counts"; do
    [ -f "$file" ] && [ ! -L "$file" ] && [ ! "$file" -ef "$BAM" ] || realign_fail "Invalid stored recovery file."
  done
  realign_manifest "$bam" "$counts" "$index" | cmp -s - "$dir/manifest.json" || realign_fail "Changed recovery bundle."
  realign_verify "$bam" "$counts"
  [ "$(realign_key)" = "$RA_KEY" ] || realign_fail "Input changed during verification."
  BAM=$bam
}

realign_finalize() {
  local index_hash
  realign_dir "$RA_WORK/final"
  cache_at REALIGN_EXTRACT_MANIFEST "$RA_WORK/extract.tsv"
  cache_at REALIGN_INDEX_PROOF "$RA_INDEX.realign.sha256"
  cache_at REALIGN_BAM "$RA_WORK/final/${SAMPLE}_sorted.bam"
  cache_at REALIGN_COUNTS "$RA_WORK/final/${SAMPLE}_read_count.tsv"
  cache_at REALIGN_MANIFEST "$RA_WORK/final/manifest.json"
  cache_step 03 finalize
  cache_param identity "$RA_KEY"
  cache_image "$SAMTOOLS_IMAGE"
  cache_image "$RA_IMAGE"
  if [ "$REALIGN_TRIM" = true ]; then cache_image "$FASTP_IMAGE"; fi
  cache_og
  if ! cache_hit; then
    realign_shards
    realign_merge
    realign_verify "$REALIGN_BAM" "$REALIGN_COUNTS"
    realign_pairs
    realign_index_proof "$RA_INDEX" | cmp -s - "${REALIGN_INDEX_PROOF:?}" || realign_fail "Index changed during alignment."
    index_hash=$(_digest sha256 "$REALIGN_INDEX_PROOF")
    realign_manifest "$REALIGN_BAM" "$REALIGN_COUNTS" "$index_hash" > "${REALIGN_MANIFEST:?}"
    chmod a-w "$REALIGN_BAM"
    [ "$(realign_key)" = "$RA_KEY" ] || realign_fail "Input changed during alignment."
    cache_seal
  else
    realign_verify "$REALIGN_BAM" "$REALIGN_COUNTS"
  fi
  [ "$(realign_key)" = "$RA_KEY" ] || realign_fail "Input changed before publication."
  realign_commit
}

realign_start() {
  local route=$1 size ref_size reads_size
  RA_ROOT="${SAMPLE_DIR:?}/aligned"
  realign_dir "$SAMPLE_DIR" "$RA_ROOT" "$RA_ROOT/.work"
  CONTAINER_LOCK="$RA_ROOT/.realign.lock"
  lock_acquire "$CONTAINER_LOCK"
  RA_TMP="" RA_DISK_LOCK=""
  trap realign_cleanup EXIT
  RA_TMP=$(mktemp -d "$RA_ROOT/.work/run.XXXXXXXX")
  if [ "$route" = match ]; then
    size=$(( $(wc -c < "$BAM") / 1024 + 1 ))
    realign_space "$((size * 4))"
    realign_private_match
    return
  fi
  case "${REALIGN_ALIGNER:=minimap2}" in
    minimap2) RA_IMAGE=${MINIMAP2_IMAGE:?}; RA_PRESET=sr; RA_ALIGN=align_minimap2 ;;
    bwamem2) RA_IMAGE=${BWAMEM2_IMAGE:?}; RA_PRESET=mem-K100000000; RA_ALIGN=align_bwamem2 ;;
    *) realign_fail "REALIGN_ALIGNER must be minimap2 or bwamem2." ;;
  esac
  case "${REALIGN_TRIM:-false}" in
    true|1) REALIGN_TRIM=true
      [[ ${SKIP_TRIM:-} != true && ${SKIP_TRIM:-} != 1 ]] || realign_fail "REALIGN_TRIM conflicts with SKIP_TRIM." ;;
    false|0) REALIGN_TRIM=false ;;
    *) realign_fail "Invalid REALIGN_TRIM." ;;
  esac
  case "${CRAM_REFGET:-false}" in
    true|1) CRAM_REFGET=true ;;
    false|0) CRAM_REFGET=false ;;
    *) realign_fail "Invalid CRAM_REFGET." ;;
  esac
  CRAM_REF=${CRAM_REF:-}
  if [[ $BAM != *.cram ]]; then CRAM_REF=""; CRAM_REFGET=false; fi
  if [ -n "$CRAM_REF" ]; then
    [[ $CRAM_REF == /* ]] || CRAM_REF="$PWD/$CRAM_REF"
    # samtools needs a .gzi to read a compressed FASTA, and only the .fai is mounted.
    # This comes before the .fai, which a compressed FASTA may not have either.
    [ ! -f "$CRAM_REF" ] || [ "$(od -An -N2 -tx1 "$CRAM_REF" | tr -d ' \n')" != 1f8b ] ||
      realign_fail "CRAM_REF $CRAM_REF is compressed. Decompress it (gunzip, or bgzip -d) and run 'samtools faidx' on the result."
    [ -f "$CRAM_REF" ] && [ -f "$CRAM_REF.fai" ] || realign_fail "Supply CRAM_REF and its FAI."
  fi
  RA_KEY=$(realign_key)
  [[ $RA_KEY =~ ^[a-f0-9]{64}$ ]] || realign_fail "Invalid recovery identity."
  RA_STORE="$RA_ROOT/realigned/$RA_KEY"
  realign_dir "$RA_ROOT/realigned" "$RA_STORE"
  if [ -e "$RA_STORE/complete" ] || [ -L "$RA_STORE/complete" ]; then
    realign_existing
    return
  fi
  # Serialize space reservations across samples sharing this genome directory.
  lock_acquire "$GENOME_DIR/.realign-space.lock"
  RA_DISK_LOCK="$GENOME_DIR/.realign-space.lock"
  RA_WORK="$RA_ROOT/.work/$RA_KEY"
  realign_dir "$RA_WORK"
  size=$(( $(wc -c < "$BAM") / 1024 + 1 ))
  ref_size=$(( $(wc -c < "$REF") / 1024 + 1 ))
  # Allow for decoded collation and SAM partitions, mates, sort and index.
  realign_space "$((size * 14 + ref_size * 12))"
  realign_extract
  reads_size=$(du -sk "$RA_WORK/reads" | awk '{print $1}')
  realign_space "$((reads_size * 5 + ref_size * 12))"
  realign_index
  realign_finalize
  lock_release "$RA_DISK_LOCK"
  RA_DISK_LOCK=""
}
