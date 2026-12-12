#!/usr/bin/env bash
# check: every case has one tier and a reason, and a core run is possible.
# select: print the core shard cases and their transitive needs in name order.
# Every run already includes all base cases. A scheduled case needed by a
# core case runs with it, even when the need is several steps away.
# E2E_TIMES and E2E_CASE_DIR work as in e2e-shards.sh. E2E_TIERS overrides
# the case, tier, rationale table for tests.
set -euo pipefail
export LC_ALL=C
here=$(cd "$(dirname "$0")" && pwd)
times=${E2E_TIMES:-$here/e2e-case-times.tsv}
tiers=${E2E_TIERS:-$here/e2e-tiers.tsv}

case ${1:-} in
  check|select) ;;
  *) echo "Usage: $0 check|select" >&2; exit 2 ;;
esac

# This also checks all needs, including those outside the core, against the
# case files and their execution order. Never use the planner's time fallback.
"$here/e2e-shards.sh" check > /dev/null
awk -F '\t' -v mode="$1" '
  function error(msg) { print "ERROR: " msg > "/dev/stderr"; bad = 1 }
  /^[[:space:]]*(#|$)/ { next }
  FILENAME == ARGV[1] { stage[$1] = $2; needs[$1] = $4; next }
  {
    if (NF != 3 || $3 !~ /[^[:space:]]/) error("expected case, tier and reason at " FILENAME ":" FNR)
    if (!($1 in stage)) error("unknown case " $1)
    if ($1 in tier) error("duplicate tier for " $1)
    if ($2 != "core" && $2 != "scheduled") error("unknown tier for " $1 ": " $2)
    if (stage[$1] == "base" && $2 != "core") error("base case " $1 " must be core")
    tier[$1] = $2
  }
  END {
    for (c in stage) {
      if (!(c in tier)) error("missing tier for " c)
      if (stage[c] == "shard" && tier[c] == "core") {
        queue[++n] = c
        why[c] = "core"
      }
    }
    if (!n) error("no core shard cases")
    if (bad) exit 1
    for (i = 1; i <= n; i++) {
      c = queue[i]
      if (needs[c] == "-") continue
      m = split(needs[c], dep, ",")
      for (j = 1; j <= m; j++) {
        d = dep[j]
        if (!(d in why)) {
          queue[++n] = d
          why[d] = "needed by " c
        }
      }
    }
    if (mode == "select") for (c in why) {
      print "  " c ": " why[c] > "/dev/stderr"
      print c
    }
  }' "$times" "$tiers" | sort
