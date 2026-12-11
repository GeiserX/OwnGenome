#!/usr/bin/env bash
# generate-report.sh — Create a plain-text summary report of all pipeline results
# Usage: ./scripts/generate-report.sh <sample_name>
#
# Renders the text report (og report render) from ${SAMPLE}/summary.json,
# the summary og summary collect reads from every step's output. When step 24
# wrote that summary and nothing it reads has changed since (in a run-all.sh
# run, step 24 ran just before), the text report is rendered from it as it is:
# one collect per run, and both reports carry the same values and time.
# Otherwise it collects the summary again first. A result from an earlier run
# whose step was skipped or failed in the latest run-all.sh run is marked
# stale with its date. Run after completing all (or some) pipeline steps.
#
# Then it writes what changed since the previous run of the sample
# (og run delta, docs/delta-report.md): ${SAMPLE}_delta.txt, .html and
# .json, against the newest copy under history/ that holds a summary.json,
# and keeps this run's summary.json and run_manifest.tsv as history/<UTC time>/
# for the next run.
set -euo pipefail

SAMPLE=${1:?Usage: $0 <sample_name>}
GENOME_DIR=${GENOME_DIR:?Set GENOME_DIR to your data directory}
# shellcheck source=lib/common.sh
. "$(dirname "$0")/lib/common.sh"
validate_sample "$SAMPLE"
require_complete_pipeline_outputs "$GENOME_DIR" "$SAMPLE"
SAMPLE_DIR="${GENOME_DIR}/${SAMPLE}"
REPORT="${SAMPLE_DIR}/${SAMPLE}_report.txt"
run_id=$(summary_run_id "$SAMPLE_DIR")

# Check sample directory exists
if [ ! -d "$SAMPLE_DIR" ]; then
  echo "ERROR: Sample directory not found: ${SAMPLE_DIR}" >&2
  exit 1
fi

if [ ! -f "${SAMPLE_DIR}/run_manifest.tsv" ]; then
  GENOME_DIR="$GENOME_DIR" bash "${PGP_ROOT}/bin/write_manifest.sh" "$SAMPLE" generate-report.sh
fi

# summary_current: 0 when SAMPLE_DIR/summary.json is the one logs/summary.key
# records (by its digest) and report_key, the content of everything a collect
# reads (the sample folder but for what is written from the summary, bin/ and
# assets/), is still the key it was collected from. A file whose bytes changed,
# one added or removed, a summary without a key, or one replaced since, means
# collect again; a time alone does not. A section's source that is gone (its
# file or its whole folder removed), or the run status the summary read, means
# the same, and says so.
summary_current() {
  local s="${SAMPLE_DIR}/summary.json" k="${SAMPLE_DIR}/logs/summary.key" src want sum
  [ -s "$s" ] && [ ! -L "$s" ] || return 1
  [ -z "$run_id" ] || grep -Fqx -e " \"run_id\": \"$run_id\"" -e " \"run_id\": \"$run_id\"," "$s" || return 1
  if grep -q '^  "status_file": true' "$s"; then
    [ -e "${SAMPLE_DIR}/logs/run_status.tsv" ] || return 1
  fi
  # Each section's "source", at the sections' depth of og's one-space indent.
  while IFS= read -r src; do
    case $src in *\\*) return 1 ;; esac
    if [ ! -e "${SAMPLE_DIR}/${src}" ]; then
      echo "summary.json reads ${src}, which is gone: collecting the summary again"
      return 1
    fi
  done < <(sed -n 's/^   "source": "\([^"]*\)",\{0,1\}$/\1/p' "$s")
  [ -f "$k" ] && IFS=$'\t' read -r want sum < "$k" || return 1
  [ "$(GENOME_DIR=$GENOME_DIR "$(og_bin)" cache digest "$s" | cut -f1)" = "$sum" ] || return 1
  [ "$(report_key "$SAMPLE_DIR" "$SAMPLE")" = "$want" ]
}

reuse=false
key=
if summary_current; then reuse=true; fi
destination="/genome/$SAMPLE"
stage=
if [ -n "$run_id" ] && [ -f "$SAMPLE_DIR/logs/run_snapshot.json" ]; then
  stage=$(mktemp -d "$SAMPLE_DIR/logs/.report.XXXXXXXX")
  trap 'rm -rf "$stage"' EXIT
  destination="/genome/$SAMPLE/logs/${stage##*/}"
else
  rm -f "$REPORT"
fi
if $reuse; then
  echo "Rendering from summary.json: step 24 wrote it and nothing it reads has changed since"
  from=(--summary "/genome/${SAMPLE}/summary.json")
else
  # The key of what the collect reads, before it reads anything; recorded
  # beside the summary once it is in place, if nothing changed meanwhile.
  rm -f "${SAMPLE_DIR}/logs/summary.key"
  key=$(report_key "$SAMPLE_DIR" "$SAMPLE") || key=
  # assets/: the ACMG SF rules (acmg_sf.tsv) and the carrier list (carrier_genes.tsv).
  from=(--assets /pgp-assets --json "$destination/summary.json")
  [ -z "$run_id" ] || from+=(--run-id "$run_id")
  if [ -n "${stage:-}" ]; then
    from+=(--search-index "$destination/${SAMPLE}_search_index.json"
      --charts-json "$destination/${SAMPLE}_charts.json")
  fi
fi
# og is the static binary, so OG_IMAGE (stock Ubuntu) runs it.
run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" -v "${PGP_ROOT}/assets:/pgp-assets:ro" "${OG_IMAGE}" \
  /pgp-bin/og report render \
    "${from[@]}" \
    --sample "$SAMPLE" \
    --sample-dir "/genome/${SAMPLE}" \
    -o "$destination/${SAMPLE}_report.txt"

if [ -n "${stage:-}" ]; then
  if [ -f "$stage/summary.json" ]; then
    bash "$PGP_ROOT/scripts/publish-run.sh" report "$SAMPLE_DIR" "$run_id" "$stage"
  else
    bash "$PGP_ROOT/scripts/publish-run.sh" text "$SAMPLE_DIR" "$run_id" "$stage"
  fi
fi

if [ ! -f "$REPORT" ]; then
  echo "ERROR: the report was not written: ${REPORT}" >&2
  exit 1
fi
$reuse || report_key_record "$SAMPLE_DIR" "$SAMPLE" "$key"
cat "$REPORT"
echo ""
echo "Report saved to: ${REPORT}"

# What changed since the previous run, then keep this run as the next baseline.
HISTORY="${SAMPLE_DIR}/history"
# og picks the previous run (--newest-history): the newest history/<stamp>/
# that holds a summary.json, the rule og summary collect's "New since"
# follows too. A newer folder without one, from a copy that stopped half
# way, is passed over. og is the static binary, so OG_IMAGE (stock Ubuntu) runs it.
echo ""
if ! run_in -v "${PGP_ROOT}/bin:/pgp-bin:ro" "${OG_IMAGE}" \
  /pgp-bin/og run delta \
    --sample "$SAMPLE" \
    --summary "/genome/${SAMPLE}/summary.json" \
    --manifest "/genome/${SAMPLE}/run_manifest.tsv" \
    --newest-history "/genome/${SAMPLE}" \
    --out "/genome/${SAMPLE}/${SAMPLE}_delta"; then
  echo "ERROR: the delta against the previous run was not written (og run delta failed)" >&2
  exit 1
fi
# history/<UTC time>[-NN]/: sorts by name in run order.
if [ -f "${SAMPLE_DIR}/summary.json" ]; then
  stamp=$(date -u '+%Y-%m-%dT%H%M%SZ') dest="${HISTORY}/${stamp}" n=1
  while [ -e "$dest" ]; do n=$((n + 1)); dest=$(printf '%s/%s-%02d' "$HISTORY" "$stamp" "$n"); done
  mkdir -p "$dest"
  cp -p "${SAMPLE_DIR}/summary.json" "$dest/"
  [ ! -f "${SAMPLE_DIR}/run_manifest.tsv" ] || cp -p "${SAMPLE_DIR}/run_manifest.tsv" "$dest/"
  echo "Delta saved to: ${SAMPLE_DIR}/${SAMPLE}_delta.txt (this run kept as ${dest#"${SAMPLE_DIR}"/})"
else
  echo "WARNING: no ${SAMPLE_DIR}/summary.json, so this run is not kept in history/" >&2
fi
