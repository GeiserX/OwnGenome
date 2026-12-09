#!/usr/bin/env bash
# quarantine.sh — the tests CI does not run for now, because they fail at
# random (tests/quarantine.tsv), and the check that each comes back.
#
# Usage: scripts/ci/quarantine.sh check [--today YYYY-MM-DD]
#        scripts/ci/quarantine.sh skip KIND
#
# The list, tab-separated, one row per test, after its header:
#
#   test_id  KIND:ID. The kinds with a runner that skips them:
#              unit  ID is a test file, tests/test_NAME.sh, which Guard's
#                    unit-tests job does not run
#   owner    who fixes it (a GitHub login)
#   issue    the issue that tracks the fix: #N or an https URL
#   expires  YYYY-MM-DD, at most MAX_DAYS (default 30) after today when the
#            row is added: the last day the test may stay out
#   reason   why, with a link to a failed run
#
# A quarantined test does not run at all; no result is filtered after the
# fact. check fails when a row is malformed, names a kind no runner skips
# (so a row could never take effect, or worse, look as if it had), names a
# test that does not exist, or is past its expiry date: then the test is
# fixed and its row removed, or the row gets a new date and a reason in a
# reviewed change. skip prints the IDs of KIND, one per line, for a runner.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/../.." && pwd)"
LIST=${QUARANTINE_LIST:-${REPO}/tests/quarantine.tsv}
HEADER=$'test_id\towner\tissue\texpires\treason'
MAX_DAYS=${QUARANTINE_MAX_DAYS:-30}

die() { echo "ERROR: quarantine.sh: $*" >&2; exit 1; }

# days DATE: whole days since 1970-01-01 of DATE (YYYY-MM-DD), GNU or BSD date.
days() {
  local s
  s=$(date -u -d "$1" +%s 2> /dev/null || date -u -j -f '%Y-%m-%d' "$1" +%s 2> /dev/null) || return 1
  echo $(( s / 86400 ))
}

rows() { awk 'NR > 1 && !/^#/ && NF' "$LIST"; }

check() {
  local today=$1 t n=0 bad=0 id owner issue expires reason rest e
  [ -f "$LIST" ] || die "no list at ${LIST}"
  [ "$(head -n 1 "$LIST")" = "$HEADER" ] || die "${LIST}: the first line must be the header: ${HEADER//$'\t'/<TAB>}"
  if ! [[ "$today" =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}$ ]] || ! t=$(days "$today"); then
    die "today must be YYYY-MM-DD, not '${today}'"
  fi
  while IFS= read -r line; do
    n=$((n + 1))
    IFS=$'\t' read -r id owner issue expires reason rest <<< "$line"
    err() { echo "ERROR: ${LIST} row ${n} (${id:-?}): $*" >&2; bad=1; }
    [ "$(awk -F'\t' '{print NF}' <<< "$line")" -eq 5 ] && [ -z "$rest" ] && [ -n "$reason" ] \
      || { err "needs exactly 5 tab-separated fields, none empty"; continue; }
    case "$id" in
      unit:tests/test_*.sh)
        [ -f "${REPO}/${id#unit:}" ] || err "${id#unit:} does not exist" ;;
      *) err "test_id must be unit:tests/test_NAME.sh; no runner skips any other kind yet, so such a row would change nothing" ;;
    esac
    [[ "$owner" =~ ^[A-Za-z0-9][A-Za-z0-9-]*$ ]] || err "owner must be a GitHub login"
    [[ "$issue" =~ ^(#[0-9]+|https://[^[:space:]]+)$ ]] || err "issue must be #N or an https URL"
    if [[ "$expires" =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}$ ]] && e=$(days "$expires"); then
      if [ "$e" -lt "$t" ]; then
        err "expired on ${expires}: fix the test and remove the row, or give it a new date and reason in a reviewed change"
      elif [ "$e" -gt $((t + MAX_DAYS)) ]; then
        err "expires ${expires}, more than ${MAX_DAYS} days after ${today}"
      fi
    else
      err "expires must be a date, YYYY-MM-DD"
    fi
  done < <(rows)
  [ "$bad" -eq 0 ] || return 1
  echo "quarantine.tsv: ${n} test(s) quarantined, none expired (today ${today})"
}

cmd=${1:-}
[ "$#" -gt 0 ] && shift
case "$cmd" in
  check)
    today=$(date -u +%Y-%m-%d)
    if [ "${1:-}" = --today ]; then today=${2:?--today YYYY-MM-DD}; fi
    check "$today" ;;
  skip)
    [ "$#" -eq 1 ] || die "usage: skip KIND"
    rows | awk -F'\t' -v k="$1:" 'index($1, k) == 1 { print substr($1, length(k) + 1) }' ;;
  *) die "usage: quarantine.sh check [--today YYYY-MM-DD] | skip KIND" ;;
esac
