#!/usr/bin/env bash
# The validation copy of e2e-run sources these hooks. Keep reports blind to
# early products until their positions in the serial base.
set -euo pipefail
: "${GENOME_DIR:?}" "${SAMPLE:?}" "${HOLD:?}" "${PHASE:?}" "${PROBE:?}" "${V:?}" "${E2E_WORK:?}" "${REPO:?}" "${OUT:?}"

move_product() {
  local src=$1 dest=$2
  [[ -d $src && ! -L $src && ! -e $dest && ! -L $dest ]] || return 1
  sudo mv -T -- "$src" "$dest"
  [[ -d $dest && ! -e $src ]]
}

hidden() {
  [[ -d $1 && ! -e $2 && ! -L $2 ]] || return 1
}

# Base archives exclude installations. Recreate the same pinned archive
# on the report runner, outside the case inventory and without uploading it.
restore_bundle() (
  # shellcheck source=/dev/null
  source "$REPO/tests/e2e/lib.sh"
  local bundle="$GENOME_DIR/reference/pypgx-bundle"
  if [[ ! -d $bundle ]]; then
    pypgx_bundle "$PYPGX_BUNDLE_VERSION" "$bundle"
  fi
  printf '%s\n' "$PYPGX_BUNDLE_VERSION" > "$HOLD/expected-bundle"
)

report_inputs() {
  hidden "$HOLD/hla" "$GENOME_DIR/$SAMPLE/hla_t1k"
  hidden "$HOLD/hla-db" "$GENOME_DIR/hla"
  hidden "$HOLD/hla-index" "$GENOME_DIR/t1k_idx"
  [[ -d $GENOME_DIR/reference/pypgx-bundle && -s $HOLD/expected-bundle ]]
}

check_provenance() {
  awk -F'\t' -v want="$(cat "$HOLD/expected-bundle")" '
    $1=="data" && $2=="pypgx_bundle" { bundle++; if ($3!=want) bad=1 }
    $1=="data" && $2=="hla_database" { hla++; if ($3!="not installed (setup.sh installs it)") bad=1 }
    END { exit (bad || hla!=1 || bundle!=1) }
  ' "$GENOME_DIR/$SAMPLE/run_manifest.tsv"
}

case_before() {
  if [[ $PHASE == Replay && $1 == reports-and-pgx-correctness-clinical ]]; then
    local plain="$GENOME_DIR/$SAMPLE/vep/${SAMPLE}_vep.vcf"
    local derived="$GENOME_DIR/$SAMPLE/vep/${SAMPLE}_annotated.vcf.gz"
    [[ -s $plain && -s $derived ]] || return 1
    local epoch
    epoch=$(stat -c %Y "$derived")
    if [[ $REPLAY_ORDER == newer ]]; then
      sudo touch -d "@$((epoch + 60))" "$plain"
      [[ $plain -nt $derived ]] || return 1
    else
      [[ $REPLAY_ORDER == older ]] || return 1
      sudo touch -d "@$((epoch - 60))" "$plain"
      [[ $derived -nt $plain ]] || return 1
    fi
  fi
  : > "$RUNNER_TEMP/case.stderr"
  if [[ $PHASE == B* ]]; then
    local hla="$GENOME_DIR/$SAMPLE/hla_t1k" nf="$GENOME_DIR/nf-results"
    case "$1" in
      reports-and-pgx-correctness-clinical)
        # Run the Ref5 writers on private copies. The original Ref6
        # contract must still see the pre-rewrite reports and mtimes.
        move_product "$GENOME_DIR/$SAMPLE" "$HOLD/original"
        move_product "$nf/$SAMPLE" "$HOLD/nf-original"
        sudo cp -a --reflink=auto "$HOLD/original" "$GENOME_DIR/$SAMPLE"
        sudo cp -a --reflink=auto "$HOLD/nf-original" "$nf/$SAMPLE" ;;
      50-*) restore_bundle; report_inputs; hidden "$HOLD/nf" "$nf" ;;
      51-*) report_inputs; hidden "$HOLD/nf" "$nf" ;;
      90-*) report_inputs; [[ -d $nf ]] ;;
      output-contract-*) [[ -d $hla && -d $nf ]] ;;
    esac
  fi
  if [[ $PROBE == true ]]; then
    sudo node "$V/inventory.mjs" before "$E2E_WORK" "$REPO" "$OUT"
  fi
}

case_after() {
  if [[ $2 != pass ]]; then
    bash "$V/diagnose.sh" "$1" "$4" "$RUNNER_TEMP/case.stderr" "$5" >&3
    return 1
  fi
  if [[ $PROBE == true ]]; then
    sudo node "$V/inventory.mjs" after "$E2E_WORK" "$REPO" "$OUT" "$1"
    # Only hash-registered indexes can leave the runner. Query the original
    # VCF through the index here, while both files are still present.
    if grep -Fq "$1"$'\t' "$V/indexes.tsv"; then
      local bcf_image
      bcf_image=$(sed -n 's/^BCFTOOLS_IMAGE="\([^"]*\)".*/\1/p' "$REPO/versions.env")
      [[ $bcf_image == *@sha256:* ]]
      mkdir -p "$RUNNER_TEMP/indexes"
      if ! sudo python3 -B "$V/indexes.py" "$E2E_WORK" "$1" "$RUNNER_TEMP/indexes" "$bcf_image"; then
        echo "Fixture index validation failed in $1" >&3
        return 1
      fi
      sudo chown -R "$(id -u):$(id -g)" "$RUNNER_TEMP/indexes"
    fi
    if [[ $1 == 60-nextflow ]]; then
      # Capture before B hides the published tree. Incomplete coverage
      # blocks the comparison, while the remaining cases still run.
      mkdir -m 700 "$RUNNER_TEMP/task-map"
      if sudo python3 -B "$V/task-map.py" "$E2E_WORK" "$RUNNER_TEMP/task-map" 2> "$RUNNER_TEMP/map.stderr"; then
        echo complete > "$RUNNER_TEMP/task-map/status"
      else
        # Only task-map's fixed codes may reach the public artifact.
        awk '/^task-map failed: [a-z_]+$/ {print $3; found=1} END {if (!found) print "mapping_failed"}' \
          "$RUNNER_TEMP/map.stderr" > "$RUNNER_TEMP/task-map/reason"
        echo inconclusive > "$RUNNER_TEMP/task-map/status"
      fi
    fi
  fi
  if [[ $PHASE == Replay ]]; then
    sudo python3 "$V/sites.py" "$E2E_WORK" "$1" "$RUNNER_TEMP/site-hashes/$REPLAY_ORDER" "$RUNNER_TEMP/site-key"
  fi
  if [[ $PROBE == true && ( $1 == bash-step-09-str || $1 == reports-and-pgx-correctness-clinical ) ]]; then
    mkdir -p "$RUNNER_TEMP/site-hashes"
    python3 -c 'import hashlib,sys;sys.stdout.buffer.write(hashlib.sha256(sys.argv[1].encode()).digest())' \
      "$GITHUB_RUN_ID/$GITHUB_RUN_ATTEMPT/$GITHUB_SHA" > "$RUNNER_TEMP/site-key"
    sudo python3 "$V/sites.py" "$E2E_WORK" "$1" "$RUNNER_TEMP/site-hashes" "$RUNNER_TEMP/site-key"
    sudo chown -R "$(id -u):$(id -g)" "$RUNNER_TEMP/site-hashes"
    rm -f "$RUNNER_TEMP/site-key"
  fi
  echo "Passed $1 in $3 s" >&3
  if [[ $PHASE == B* ]]; then
    local hla="$GENOME_DIR/$SAMPLE/hla_t1k" nf="$GENOME_DIR/nf-results"
    case "$1" in
      reports-and-pgx-correctness-reports)
        move_product "$GENOME_DIR/$SAMPLE" "$HOLD/rewritten"
        move_product "$nf/$SAMPLE" "$HOLD/nf-rewritten"
        move_product "$HOLD/original" "$GENOME_DIR/$SAMPLE"
        move_product "$HOLD/nf-original" "$nf/$SAMPLE" ;;
      bash-step-08-hla)
        move_product "$hla" "$HOLD/hla"
        move_product "$GENOME_DIR/hla" "$HOLD/hla-db"
        move_product "$GENOME_DIR/t1k_idx" "$HOLD/hla-index" ;;
      60-nextflow) move_product "$nf" "$HOLD/nf" ;;
      50-*) check_provenance ;;
      51-*) check_provenance; move_product "$HOLD/nf" "$nf" ;;
      90-*)
        report_inputs
        move_product "$GENOME_DIR/reference/pypgx-bundle" "$HOLD/report-bundle"
        move_product "$HOLD/hla-db" "$GENOME_DIR/hla"
        move_product "$HOLD/hla-index" "$GENOME_DIR/t1k_idx"
        move_product "$HOLD/hla" "$hla" ;;
    esac
  fi
}
