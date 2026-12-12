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
      50-*|51-*) hidden "$HOLD/hla" "$hla"; hidden "$HOLD/nf" "$nf" ;;
      90-*) hidden "$HOLD/hla" "$hla"; [[ -d $nf ]] ;;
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
  fi
  if [[ $PHASE == Replay ]]; then
    sudo python3 "$V/sites.py" "$E2E_WORK" "$1" "$RUNNER_TEMP/site-hashes/$REPLAY_ORDER" "$RUNNER_TEMP/site-key"
  fi
  if [[ $PROBE == true && ( $1 == bash-step-09-str || $1 == reports-and-pgx-correctness-clinical ) ]]; then
    mkdir "$RUNNER_TEMP/site-hashes"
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
      bash-step-08-hla) move_product "$hla" "$HOLD/hla" ;;
      60-nextflow) move_product "$nf" "$HOLD/nf" ;;
      51-*) move_product "$HOLD/nf" "$nf" ;;
      90-*) hidden "$HOLD/hla" "$hla"; move_product "$HOLD/hla" "$hla" ;;
    esac
  fi
}
