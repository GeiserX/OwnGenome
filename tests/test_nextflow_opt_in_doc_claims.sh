#!/usr/bin/env bash
# Two doc passages tell a reader how to switch on an opt-in tool. Each must
# say what a direct Nextflow run needs, because that run differs from
# run-all.sh: run-all.sh adds the tool and its data itself, while a direct
# run only runs the tools in --tools (nextflow.config's default list) and
# main.nf's db_requirements table stops a tool whose data flags are missing.
#
#   CLAUDE.md, step 43 (archaic): the tool, every flag main.nf requires for
#     it, and that it needs a gVCF (main.nf skips a sample without one);
#   docs/troubleshooting.md, the T1K paragraph (hla_typing, for --hla_qc):
#     the tool and every flag main.nf requires for it.
#
# The tool name in --tools is required only while the default list leaves
# the tool out, and the flags are read from main.nf, so the check follows
# the code.
#
# Checks:
#   1. both passages in this checkout name what a direct run needs;
#   2. a planted copy of each passage that drops the --tools part fails;
#   3. a planted copy of the step 43 line that drops the gVCF fails;
#   4. while main.nf has no prs row and workflows/clinical.nf only warns
#      when --pgs_scoring is unset, the getting-started line that says
#      main.nf stops names that exception, and a copy without it fails;
#   5. while clinical.nf only warns when --ancestry_ref is unset, that line
#      and the conf/everything.config header name that exception too, and a
#      copy without it fails.
#
# Run: bash tests/test_nextflow_opt_in_doc_claims.sh
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

FAILS=0
fail() { echo "FAIL: $*"; FAILS=$((FAILS + 1)); }
pass() { echo "ok:   $*"; }

DEFAULT_TOOLS=$(sed -nE "s/^[[:space:]]*tools[[:space:]]*=[[:space:]]*'([^']*)'.*/\1/p" "${REPO}/nextflow.config" | head -1)
[ -n "$DEFAULT_TOOLS" ] || { echo "FAIL: no default tools list in nextflow.config"; exit 1; }

# flags TOOL: the flags main.nf's db_requirements table requires for TOOL.
flags() {
  sed -nE "s/^[[:space:]]*\['$1',[[:space:]]*'[^']*',[[:space:]]*'(--[a-z_]+)'\].*/\1/p" "${REPO}/main.nf"
}

# check TEXT TOOL [WORD]: prints what TEXT lacks; returns 1 when it lacks any.
check() {
  local text=$1 tool=$2 word=${3:-} miss=() f
  if [[ ",${DEFAULT_TOOLS}," != *",${tool},"* ]]; then
    [[ "$text" == *"--tools"* && "$text" == *"$tool"* ]] || miss+=("${tool} in --tools")
  fi
  for f in $(flags "$tool"); do
    [[ "$text" == *"$f"* ]] || miss+=("$f")
  done
  if [ -n "$word" ]; then
    [[ "$text" == *"$word"* ]] || miss+=("$word")
  fi
  if [ "${#miss[@]}" -gt 0 ]; then
    echo "lacks: ${miss[*]}"
    return 1
  fi
}

[ -n "$(flags archaic)" ] && [ -n "$(flags hla_typing)" ] \
  || { echo "FAIL: main.nf's db_requirements table has no archaic or hla_typing row"; exit 1; }

STEP43=$(grep -E '43 \(archaic' "${REPO}/CLAUDE.md" || true)
T1K=$(grep -E '^\*\*T1K \(default\):\*\*' "${REPO}/docs/troubleshooting.md" || true)
[ -n "$STEP43" ] || fail "CLAUDE.md: no step 43 (archaic) line"
[ -n "$T1K" ] || fail "docs/troubleshooting.md: no T1K (default) paragraph"

if out=$(check "$STEP43" archaic gVCF); then
  pass "CLAUDE.md step 43 names what a direct Nextflow run needs"
else
  fail "CLAUDE.md step 43: ${out}"
fi
if out=$(check "$T1K" hla_typing); then
  pass "troubleshooting T1K paragraph names what a direct Nextflow run needs"
else
  fail "troubleshooting T1K paragraph: ${out}"
fi

planted='43 (archaic ancestry, runs once setup.sh --archaic installed its table and the sample has a gVCF)'
if out=$(check "$planted" archaic gVCF); then
  fail "control: a step 43 line without --tools passed"
else
  pass "control: a step 43 line without --tools fails: ${out}"
fi
planted='43 (archaic ancestry: a direct Nextflow run needs archaic in --tools and --archaic_data)'
if out=$(check "$planted" archaic gVCF); then
  fail "control: a step 43 line without the gVCF passed"
else
  pass "control: a step 43 line without the gVCF fails: ${out}"
fi
# shellcheck disable=SC2016 # the backticks are the doc's own Markdown, not a command
planted='**T1K (default):** To run OptiType alongside T1K, pass `--hla_qc true` to a direct Nextflow run.'
if out=$(check "$planted" hla_typing); then
  fail "control: a T1K paragraph without hla_typing in --tools passed"
else
  pass "control: a T1K paragraph without hla_typing in --tools fails: ${out}"
fi

# pgs_note TEXT: prints what TEXT lacks about the --pgs_scoring exception.
pgs_note() {
  [[ "$1" == *"--pgs_scoring"* && "$1" == *"prs skipped"* ]] || { echo "lacks: the --pgs_scoring exception"; return 1; }
}
EVERY=$(grep -F 'stops before any task and names the option a tool lacks' "${REPO}/docs/getting-started.md" || true)
[ -n "$EVERY" ] || fail "docs/getting-started.md: no line saying main.nf stops before any task"
if [ -z "$(flags prs)" ] && grep -qF 'prs skipped: --pgs_scoring is not set' "${REPO}/workflows/clinical.nf"; then
  if out=$(pgs_note "$EVERY"); then
    pass "getting-started names the --pgs_scoring exception to the stop before any task"
  else
    fail "getting-started, the everything profile line: ${out}"
  fi
  # shellcheck disable=SC2016 # the backticks are the doc's own Markdown, not a command
  planted='Pass the database of each tool; `main.nf` stops before any task and names the option a tool lacks.'
  if out=$(pgs_note "$planted"); then
    fail "control: an everything profile line without the --pgs_scoring exception passed"
  else
    pass "control: an everything profile line without the --pgs_scoring exception fails: ${out}"
  fi
else
  pass "main.nf stops on a missing --pgs_scoring or clinical.nf no longer warns: no exception to name"
fi

# anc_note TEXT: prints what TEXT lacks about the --ancestry_ref exception.
anc_note() {
  [[ "$1" == *"--ancestry_ref"* && "$1" == *"ancestry table"* ]] || { echo "lacks: the --ancestry_ref exception"; return 1; }
}
# The header comment of conf/everything.config, joined into one line.
CONF_NOTE=$(sed -n '/^\/\*/,/^\*\//p' "${REPO}/conf/everything.config" | tr '\n' ' ')
if [ -z "$(flags ancestry)" ] && grep -qF 'ancestry skipped: --ancestry_ref' "${REPO}/workflows/clinical.nf"; then
  for doc in getting-started everything.config; do
    if [ "$doc" = getting-started ]; then text=$EVERY; else text=$CONF_NOTE; fi
    if out=$(anc_note "$text"); then
      pass "${doc} names the --ancestry_ref exception to the stop before any task"
    else
      fail "${doc}: ${out}"
    fi
  done
  planted='Two options differ and only warn: without --pgs_scoring the run skips PRS (prs skipped).'
  if out=$(anc_note "$planted"); then
    fail "control: a line without the --ancestry_ref exception passed"
  else
    pass "control: a line without the --ancestry_ref exception fails: ${out}"
  fi
else
  pass "main.nf stops on a missing --ancestry_ref or clinical.nf no longer warns: no exception to name"
fi

if [ "$FAILS" -ne 0 ]; then
  echo "RESULT: ${FAILS} FAILED"
  exit 1
fi
echo "RESULT: ALL PASS"
