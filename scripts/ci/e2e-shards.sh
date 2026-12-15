#!/usr/bin/env bash
# e2e-shards.sh — split the e2e cases of tests/e2e over parallel jobs.
#
# Usage: scripts/ci/e2e-shards.sh base
#        scripts/ci/e2e-shards.sh plan N
#        scripts/ci/e2e-shards.sh count MAX
#        scripts/ci/e2e-shards.sh cover FILE
#        scripts/ci/e2e-shards.sh merge EXPECTED RESULTS...
#        scripts/ci/e2e-shards.sh times TRACE...
#        scripts/ci/e2e-shards.sh medians RESULTS...
#        scripts/ci/e2e-shards.sh seconds
#        scripts/ci/e2e-shards.sh check
#
#   base     prints the base cases, one per line, in name order. The job
#            "e2e base" runs them once, and every shard starts from what
#            they wrote.
#   plan N   prints "SHARD<TAB>CASE" for every other case, shards 1 to N, in
#            name order within a shard, and "SHARD<TAB>CASE<TAB>feed" for a
#            feeder copy. A case shares a shard with every case it needs (the
#            needs column of e2e-case-times.tsv, followed through), so cases
#            that read each other's outputs form a group. Groups go to the
#            least loaded shard, heaviest first. When the heaviest group
#            holds chains that share their first cases, plan may run the
#            shared cases in two shards, with part of the chains in each, so
#            the group ends sooner (units, below). The row without "feed" is
#            the canonical copy, and only it counts as the case's run. The
#            other copy is a feeder: it runs only so the cases after it in
#            its shard find its outputs. plan keeps a split only when it
#            makes the busiest shard's seconds fewer, and never runs a feeder
#            copy in the shard of the canonical one. With E2E_SELECT, only
#            the shard cases listed there.
#   count MAX  prints how many shard jobs to plan, 1 to MAX: the shard cases'
#            total seconds, feeder copies included, over the heaviest unit's
#            (the critical path) or over E2E_SHARD_FLOOR seconds when that
#            is larger, rounded down, plus one when what is left over is at
#            least E2E_SHARD_FLOOR seconds; never more than there are units.
#            It weighs the units after every split. With E2E_SELECT, only the
#            shard cases listed there.
#   cover FILE  exits 1 unless FILE lists every case exactly once (it names
#            each duplicate, missing and unknown case): with E2E_SELECT, every
#            base case and every listed shard case. Give it the canonical
#            rows of plan only.
#   merge EXPECTED RESULTS...  prints one markdown table of every case of
#            EXPECTED (a list of case names) from the result files the jobs
#            wrote ("CASE<TAB>RESULT<TAB>SECONDS<TAB>JOB" lines), and exits 1
#            unless each case has exactly one row and that row is a pass. A
#            row with a fifth column "feed" is a feeder copy (E2E_FEED in
#            e2e-run.sh): left out when it passed, a failure when it did not.
#   times TRACE...  prints a new e2e-case-times.tsv from the trace files of a
#            traced run ("CASE<TAB>SECONDS<TAB>WRITERS<TAB>READS" lines,
#            scripts/ci/e2e-run.sh with E2E_TRACE=true). Keeps each case's
#            stage and needs, adds the traced needs. Exits 1 when the trace
#            saw no case read another case's files, which means it saw nothing.
#   medians RESULTS...  prints a new e2e-case-times.tsv from result files of
#            several runs ("CASE<TAB>RESULT<TAB>SECONDS<TAB>JOB" lines, as
#            merge reads them). A case's seconds become the median of its
#            passing rows (the mean of the middle two, rounded, for an even
#            count); a case with no passing row keeps its seconds. Keeps the
#            header, each case's stage and needs. Exits 1 when no row passed.
#            scripts/ci/e2e-recal-times.sh feeds it the results of run ids.
#   seconds  prints "CASE<TAB>SECONDS" for every case, the time plan and
#            count weigh it by: its row, or E2E_SECONDS where that names it.
#   check    exits 1 unless the table is well formed and every case has a
#            row, naming each case with none (tests/test_e2e_shards.sh runs it
#            on the real table). The split itself still runs a case with no
#            row, as a shard case of 300 seconds that needs nothing.
#
# Env: E2E_CASE_DIR  the case directory (default tests/e2e)
#      E2E_TIMES     the table (default scripts/ci/e2e-case-times.tsv)
#      E2E_SELECT    a file of shard case names (scripts/ci/e2e-scope.sh
#                    select): plan and count only those. Every case one of
#                    them needs must be listed too.
#      E2E_SECONDS   "CASE=SECONDS ..." times that replace the table's for
#                    this run, for a case whose cost depends on the run:
#                    prs-3-panel-measure measures only on a dispatched run on
#                    a branch, which is where e2e.yml sets it. Every job of a
#                    run must see the same value, or their splits differ.
#      E2E_SHARD_FLOOR  the least seconds of cases worth a shard job of its
#                    own (default 900: a shard job spends 18 to 20 minutes
#                    besides its cases, run 41847167444), and the least
#                    seconds a split must take off the group it splits
set -euo pipefail

REPO="$(cd "$(dirname "$0")/../.." && pwd)"
CASE_DIR=${E2E_CASE_DIR:-${REPO}/tests/e2e}
TIMES=${E2E_TIMES:-${REPO}/scripts/ci/e2e-case-times.tsv}
DEFAULT_SECONDS=300
SELECT=${E2E_SELECT:-}
SHARD_FLOOR=${E2E_SHARD_FLOOR:-900}
SINK_CAP=12
OVERRIDE=${E2E_SECONDS:-}
export LC_ALL=C

die() { echo "ERROR: $*" >&2; exit 1; }

# cases: every case name, in the order e2e-run.sh runs them.
cases() {
  local f
  for f in "$CASE_DIR"/*.sh; do
    [ -f "$f" ] || continue
    f=${f##*/}
    [ "$f" = lib.sh ] || echo "${f%.sh}"
  done | sort
}

# table_rows: the table without comments and blank lines.
table_rows() { grep -vE '^[[:space:]]*(#|$)' "$TIMES" || true; }

# check_override: a name in E2E_SECONDS that has no row, or a time that is
# not a whole number, stops the script. Runs in the main shell, before any
# command, since rows runs in subshells where a stop would go unseen.
check_override() {
  local bad
  [ -n "$OVERRIDE" ] || return 0
  bad=$(table_rows | awk -F'\t' -v o="$OVERRIDE" '
    { have[$1] = 1 }
    END {
      n = split(o, kv, " ")
      for (i = 1; i <= n; i++) {
        if (kv[i] !~ /^[^=]+=[0-9]+$/) { print "E2E_SECONDS: " kv[i] " is not CASE=SECONDS"; continue }
        split(kv[i], p, "=")
        if (!(p[1] in have)) print "E2E_SECONDS names " p[1] ", which has no row in the table"
      }
    }')
  [ -z "$bad" ] || die "$bad"
}

# rows: table_rows with the seconds of E2E_SECONDS.
rows() {
  [ -n "$OVERRIDE" ] || { table_rows; return; }
  table_rows | awk -F'\t' -v OFS='\t' -v o="$OVERRIDE" '
    BEGIN { n = split(o, kv, " "); for (i = 1; i <= n; i++) { split(kv[i], p, "="); s[p[1]] = p[2] } }
    ($1 in s) { $3 = s[$1] }
    { print }'
}

# check_table: a malformed, duplicate or stale row, or a need that cannot be
# met, stops the split instead of silently moving a case.
check_table() {
  local bad
  bad=$(rows | awk -F'\t' -v list="$(cases | paste -sd' ' -)" '
    BEGIN { n = split(list, c, " "); for (i = 1; i <= n; i++) { known[c[i]] = 1; pos[c[i]] = i } }
    {
      if (NF != 4) { print "row " NR " has " NF " columns, not 4: " $0; next }
      if (seen[$1]++) print "case " $1 " has more than one row"
      if (!($1 in known)) print "row for " $1 ", which is not a file in the case directory"
      if ($2 != "base" && $2 != "shard") print "case " $1 ": stage is " $2 ", not base or shard"
      if ($3 !~ /^[0-9]+$/) print "case " $1 ": seconds is " $3 ", not a whole number"
      stage[$1] = $2; needs[$1] = $4
    }
    END {
      for (k in needs) {
        if (needs[k] == "-") continue
        if (stage[k] == "base") { print "base case " k " needs " needs[k] ": a base case needs nothing"; continue }
        m = split(needs[k], d, ",")
        for (j = 1; j <= m; j++) {
          if (!(d[j] in known)) print "case " k " needs " d[j] ", which is not a case"
          else if (stage[d[j]] == "base") print "case " k " needs base case " d[j] ": leave base cases out of needs"
          else if (pos[d[j]] >= pos[k]) print "case " k " needs " d[j] ", which does not run before it"
        }
      }
    }')
  [ -z "$bad" ] || die "$(printf '%s\n' "in ${TIMES}:" "$bad")"
}

base() {
  check_table
  awk -F'\t' 'FILENAME == ARGV[1] { if ($2 == "base") b[$1] = 1; next } ($1 in b)' <(rows) <(cases)
}

# selected: the shard cases to split, in name order: every one, or those of
# E2E_SELECT. A listed name that is no shard case, or a need left out of the
# list, stops the split.
selected() {
  local bad
  if [ -z "$SELECT" ]; then
    awk -F'\t' 'FILENAME == ARGV[1] { if ($2 == "base") b[$1] = 1; next } !($1 in b)' <(rows) <(cases)
    return
  fi
  [ -f "$SELECT" ] || die "E2E_SELECT names no file: ${SELECT}"
  bad=$(awk -F'\t' '
    FILENAME == ARGV[1] { stage[$1] = $2; needs[$1] = $4; next }
    FILENAME == ARGV[2] { known[$1] = 1; next }
    NF { want[$1] = 1; order[++n] = $1 }
    END {
      for (i = 1; i <= n; i++) {
        c = order[i]
        if (!(c in known)) { print "E2E_SELECT lists " c ", which is not a case"; continue }
        if (stage[c] == "base") { print "E2E_SELECT lists base case " c; continue }
        if (!(c in needs) || needs[c] == "-") continue
        m = split(needs[c], d, ",")
        for (j = 1; j <= m; j++) if (!(d[j] in want)) print "E2E_SELECT lists " c " but not " d[j] ", which it needs"
      }
    }' <(rows) <(cases) "$SELECT")
  [ -z "$bad" ] || die "$bad"
  awk 'FILENAME == ARGV[1] { if (NF) w[$1] = 1; next } ($1 in w)' "$SELECT" <(cases)
}

# units: the groups of the selected cases (union-find over needs), then the
# same groups with the heaviest one split, again and again, while that pays.
# One line per unit and level, "LEVEL<TAB>WEIGHT<TAB>FIRST<TAB>MEMBERS",
# where level 0 is the groups as they are and level L the units after L
# splits. A member "CASE:feed" is a feeder copy: it runs only to give its
# unit the outputs CASE writes, and its canonical copy is in another unit.
#
# A split takes the heaviest unit and its sinks, the members no other member
# needs. It tries every way to put the sinks on two sides (at most SINK_CAP
# sinks, so at most 2^(SINK_CAP-1) tries). Each side is its sinks plus every
# member they need, followed through; a member both sides need runs on both.
# The split with the lightest heavier side wins (the lowest try on a tie),
# and only when that side is at least E2E_SHARD_FLOOR seconds lighter than
# the unit. The side of the first sink in name order keeps the canonical copy
# of each shared member; the other side gets a feeder copy. The splitting
# stops at the first heaviest unit that no split shortens by the floor.
units() {
  local sel
  check_table
  [[ "$SHARD_FLOOR" =~ ^[1-9][0-9]*$ ]] || die "E2E_SHARD_FLOOR must be a positive whole number, got '${SHARD_FLOOR}'"
  sel=$(selected)
  [ -n "$sel" ] || return 0
  awk -F'\t' -v def="$DEFAULT_SECONDS" -v floor="$SHARD_FLOOR" -v cap="$SINK_CAP" '
    function find(x) { while (up[x] != x) x = up[x]; return x }
    function weight(u,   j, t) { t = 0; for (j = 1; j <= cnt[u]; j++) t += w[mem[u, j]]; return t }
    function emit(level,   u, j, out) {
      for (u = 1; u <= U; u++) {
        out = ""
        for (j = 1; j <= cnt[u]; j++) out = out (j > 1 ? " " : "") order[mem[u, j]] (feed[u, j] ? ":feed" : "")
        printf "%d\t%d\t%s\t%s\n", level, weight(u), order[mem[u, 1]], out
      }
    }
    # close_side(isb, mask): marks in on[] the members of unit H that the
    # sinks of that side need, followed through; returns their seconds.
    # Sink 1 is on side A (mask bit clear); sink t > 1 is on side B when bit
    # t - 2 of mask is set. Needs point to earlier members, so one pass from
    # the last member back reaches every need.
    function close_side(isb, mask,   t, j, k, d, tot) {
      split("", on)
      for (t = 1; t <= ns; t++) if ((t > 1 && int(mask / pw[t - 2]) % 2 == 1) == isb) on[sink[t]] = 1
      tot = 0
      for (j = cnt[H]; j >= 1; j--) {
        if (!(j in on)) continue
        tot += w[mem[H, j]]
        for (k = 1; k <= nn[mem[H, j]]; k++) { d = need[mem[H, j], k]; if (d in at) on[at[d]] = 1 }
      }
      return tot
    }
    # try_split: splits the heaviest unit H in two, or returns 0.
    function try_split(   j, k, d, t, m, tries, wa, wb, hv, best, bm, na, nb) {
      split("", at); split("", needed); ns = 0
      for (j = 1; j <= cnt[H]; j++) at[mem[H, j]] = j
      for (j = 1; j <= cnt[H]; j++)
        for (k = 1; k <= nn[mem[H, j]]; k++) { d = need[mem[H, j], k]; if (d in at) needed[at[d]] = 1 }
      for (j = 1; j <= cnt[H]; j++) if (!(j in needed)) sink[++ns] = j
      if (ns < 2 || ns > cap) return 0
      pw[0] = 1; for (t = 1; t < ns; t++) pw[t] = pw[t - 1] * 2
      tries = pw[ns - 1] - 1
      best = -1
      for (m = 1; m <= tries; m++) {
        wa = close_side(0, m); wb = close_side(1, m)
        hv = (wa > wb) ? wa : wb
        if (best < 0 || hv < best) { best = hv; bm = m }
      }
      if (weight(H) - best < floor) return 0
      # Side B becomes a new unit, side A takes the place of H.
      close_side(1, bm); split("", inb); for (j in on) inb[j] = 1
      close_side(0, bm)
      U++; nb = 0
      for (j = 1; j <= cnt[H]; j++) if (j in inb) { mem[U, ++nb] = mem[H, j]; feed[U, nb] = feed[H, j] || (j in on) }
      cnt[U] = nb
      na = 0
      for (j = 1; j <= cnt[H]; j++) if (j in on) { m = mem[H, j]; t = feed[H, j]; mem[H, ++na] = m; feed[H, na] = t }
      cnt[H] = na
      return 1
    }
    FILENAME == ARGV[1] { secs[$1] = $3; needs[$1] = $4; next }
    {
      c = $1
      order[++n] = c; idx[c] = n; up[c] = c
      w[n] = (c in secs) ? secs[c] : def
    }
    END {
      for (i = 1; i <= n; i++) {
        c = order[i]; nn[i] = 0
        if (!(c in needs) || needs[c] == "-") continue
        m = split(needs[c], d, ",")
        for (j = 1; j <= m; j++) {
          need[i, ++nn[i]] = idx[d[j]]
          a = find(c); b = find(d[j]); if (a != b) up[a] = b
        }
      }
      U = 0
      for (i = 1; i <= n; i++) {
        r = find(order[i])
        if (!(r in uid)) uid[r] = ++U
        u = uid[r]; mem[u, ++cnt[u]] = i; feed[u, cnt[u]] = 0
      }
      level = 0
      emit(level)
      while (1) {
        H = 1
        for (u = 2; u <= U; u++) {
          wu = weight(u); wh = weight(H)
          if (wu > wh || (wu == wh && order[mem[u, 1]] < order[mem[H, 1]])) H = u
        }
        if (!try_split()) break
        emit(++level)
      }
    }' <(rows) <(printf '%s\n' "$sel") \
  | sort -t "$(printf '\t')" -k1,1n -k2,2nr -k3,3
}

# plan N: plans every level of units that has at least N units (the last
# level when none has), then keeps the level whose busiest shard has the
# fewest seconds (the lowest level on a tie, so a split that does not shorten
# the longest shard is not made). Units go to the least
# loaded shard, heaviest first. A shard that got the canonical copy of a case
# runs no feeder copy of it, and a shard runs one feeder copy at most.
plan() {
  local n=$1
  [[ "$n" =~ ^[1-9][0-9]*$ ]] || die "plan: N must be a positive whole number, got '${n}'"
  units | awk -F'\t' -v n="$n" -v def="$DEFAULT_SECONDS" '
    FILENAME == ARGV[1] { secs[$1] = $3; next }
    FNR == 1 { top = 0 }
    { L = $1 + 0; if (L > top) top = L; k = ++nu[L]; uw[L, k] = $2; um[L, k] = $4 }
    END {
      # A level with fewer units than shards leaves a shard with no case, and
      # e2e.yml fails that job; count sizes N from the last level.
      # Enough units is not enough: units of 0 seconds all go to the same
      # least loaded shard, so a level can still leave a shard empty. Such a
      # level is kept only when no level fills every shard.
      L0 = top
      for (L = top; L >= 0; L--) if (nu[L] >= n) L0 = L
      bestL = -1
      for (L = L0; L <= top; L++) {
        split("", load); split("", kind); split("", cases)
        for (s = 1; s <= n; s++) load[s] = 0
        for (k = 1; k <= nu[L]; k++) {
          best = 1
          for (s = 2; s <= n; s++) if (load[s] < load[best]) best = s
          load[best] += uw[L, k]
          m = split(um[L, k], c, " ")
          for (j = 1; j <= m; j++) {
            f = sub(/:feed$/, "", c[j])
            key = best SUBSEP c[j]
            if (!(key in kind)) { kind[key] = f ? "feed" : "canon"; cases[++nc[L]] = key }
            else if (!f) kind[key] = "canon"
          }
        }
        for (s = 1; s <= n; s++) { real[s] = 0; occ[s] = 0 }
        for (i = 1; i <= nc[L]; i++) {
          split(cases[i], p, SUBSEP)
          real[p[1]] += (p[2] in secs) ? secs[p[2]] : def
          occ[p[1]]++
          out[L, i] = p[1] "\t" p[2] (kind[cases[i]] == "feed" ? "\tfeed" : "")
        }
        # A shard is filled when it got a case, not when its load is above
        # zero: a case of 0 seconds fills it too. A level that fills every
        # shard wins over one that does not, whatever their spans.
        full = 1
        for (s = 1; s <= n; s++) if (occ[s] == 0) full = 0
        span = 0
        for (s = 1; s <= n; s++) if (real[s] > span) span = real[s]
        if (bestL < 0 || full > bestfull || (full == bestfull && span < bestspan)) { bestL = L; bestspan = span; bestfull = full }
      }
      for (i = 1; i <= nc[bestL]; i++) print out[bestL, i]
    }' <(rows) - \
  | sort -t "$(printf '\t')" -k1,1n -k2,2
}

count() {
  local max=$1
  [[ "$max" =~ ^[1-9][0-9]*$ ]] || die "count: MAX must be a positive whole number, got '${max}'"
  # The units after every split: the most a plan can split.
  units | awk -F'\t' -v max="$max" -v floor="$SHARD_FLOOR" '
    BEGIN { top = 0 }
    { L[NR] = $1; W[NR] = $2; if ($1 + 0 > top) top = $1 + 0 }
    END {
      for (i = 1; i <= NR; i++) if (L[i] == top) { total += W[i]; k++; if (W[i] > big) big = W[i] }
      if (k == 0) { print 1; exit }
      t = (big > floor) ? big : floor
      n = int(total / t)
      if (total - n * t >= floor) n++
      if (n > k) n = k
      if (n > max) n = max
      if (n < 1) n = 1
      print n
    }'
}

cover() {
  local file=$1 dup missing extra rc=0 want
  [ -f "$file" ] || die "cover: no file ${file}"
  want=$( { base; selected; } | sort)
  dup=$(sort "$file" | uniq -d)
  missing=$(comm -23 <(echo "$want") <(sort -u "$file"))
  extra=$(comm -13 <(echo "$want") <(sort -u "$file"))
  if [ -n "$dup" ]; then echo "Listed more than once: $(paste -sd' ' - <<< "$dup")"; rc=1; fi
  if [ -n "$missing" ]; then echo "Not listed: $(paste -sd' ' - <<< "$missing")"; rc=1; fi
  if [ -n "$extra" ]; then echo "Not a case: $(paste -sd' ' - <<< "$extra")"; rc=1; fi
  [ "$rc" -eq 0 ] && echo "Every one of the $(wc -l <<< "$want" | tr -d ' ') ${SELECT:+picked }cases is listed once."
  return "$rc"
}

merge() {
  local expected=$1; shift
  [ -f "$expected" ] || die "merge: no file ${expected}"
  awk -F'\t' '
    FILENAME == ARGV[1] { if (NF) want[++n] = $1; next }
    # A feeder copy (fifth column feed) is no run of its case: a pass is
    # left out, anything else is a failure of its own.
    NF >= 3 && $5 == "feed" {
      if ($2 != "pass") fed[++nf] = sprintf("| %s (feeder copy) | %s | %ss | %s |", $1, $2, $3, ($4 == "" ? "?" : $4))
      next
    }
    NF >= 3 {
      rows[$1]++
      res[$1] = $2; secs[$1] = $3; job[$1] = ($4 == "" ? "?" : $4)
    }
    END {
      for (i = 1; i <= n; i++) wanted[want[i]] = 1
      bad = 0; neutral = 0
      print "| Case | Result | Time | Job |"
      print "|---|---|---|---|"
      for (i = 1; i <= n; i++) {
        c = want[i]
        if (!(c in rows)) { r = "FAIL (did not run)"; t = "-"; j = "-"; bad++ }
        else if (rows[c] > 1) { r = "FAIL (ran " rows[c] " times)"; t = secs[c] "s"; j = job[c]; bad++ }
        else {
          r = res[c]; t = secs[c] "s"; j = job[c]
          if (r == "external-slow") { neutral++; slow[neutral] = c }
          else if (r != "pass") bad++
        }
        printf "| %s | %s | %s | %s |\n", c, r, t, j
      }
      for (c in rows) if (!(c in wanted)) { printf "| %s | FAIL (not a planned case) | %ss | %s |\n", c, secs[c], job[c]; bad++ }
      for (i = 1; i <= nf; i++) { print fed[i]; bad++ }
      print ""
      if (neutral > 0) {
        for (i = 1; i <= neutral; i++) printf "::warning::%s external-slow: not counted as pass\n", slow[i] > "/dev/stderr"
        printf "EXTERNAL-SLOW: %d of %d cases failed or did not run once (%d external-slow, not counted as pass).\n", bad, n, neutral
      }
      else printf "%d of %d cases failed or did not run once.\n", bad, n
      exit (bad > 0)
    }' "$expected" "$@"
}

times() {
  check_table
  [ "$#" -gt 0 ] || die "times: no trace file given"
  # Header: the comment lines of the current table, kept as they are.
  grep -E '^[[:space:]]*#' "$TIMES" || true
  awk -F'\t' -v def="$DEFAULT_SECONDS" '
    FILENAME == ARGV[1] { order[++n] = $1; next }
    FILENAME == ARGV[2] { stage[$1] = $2; secs[$1] = $3; needs[$1] = $4; next }
    {
      if (NF < 4) next
      tsecs[$1] = $2; reads += $4
      if ($3 != "-" && $3 != "") tw[$1] = $3
      # An edge is a read of a file another case wrote, not the layout.
      m = split($3, e, ",")
      for (j = 1; j <= m; j++) if (e[j] != "setup" && e[j] != "-" && e[j] != "" && e[j] != $1) { edges++; break }
    }
    END {
      if (reads == 0 || edges == 0) {
        print "ERROR: the trace saw " reads + 0 " reads of earlier files and " edges + 0 " cases reading another case: atime tracing did not work" > "/dev/stderr"
        exit 1
      }
      for (i = 1; i <= n; i++) {
        c = order[i]
        st = (c in stage) ? stage[c] : "shard"
        s = (c in tsecs) ? tsecs[c] : ((c in secs) ? secs[c] : def)
        delete have
        out = ""
        if (st != "base") {
          k = 0
          if ((c in needs) && needs[c] != "-") k = split(needs[c], d, ",")
          if (c in tw) { m = split(tw[c], e, ","); for (j = 1; j <= m; j++) d[++k] = e[j] }
          for (j = 1; j <= k; j++) {
            x = d[j]
            if (x == "" || x == c || (x in have) || stage[x] == "base" || x == "setup") continue
            have[x] = 1; out = (out == "" ? x : out "," x)
          }
        }
        printf "%s\t%s\t%d\t%s\n", c, st, s, (out == "" ? "-" : out)
      }
    }' <(cases) <(table_rows) "$@"
}

medians() {
  check_table
  [ "$#" -gt 0 ] || die "medians: no result file given"
  grep -E '^[[:space:]]*#' "$TIMES" || true
  awk -F'\t' -v OFS='\t' -v def="$DEFAULT_SECONDS" '
    FILENAME == ARGV[1] { order[++n] = $1; next }
    FILENAME == ARGV[2] { stage[$1] = $2; secs[$1] = $3; needs[$1] = $4; next }
    NF >= 3 && $2 == "pass" && $3 ~ /^[0-9]+$/ {
      # Insertion into the case'"'"'s sorted list of seconds.
      c = $1; k = ++cnt[c]; v = $3 + 0
      while (k > 1 && val[c, k - 1] > v) { val[c, k] = val[c, k - 1]; k-- }
      val[c, k] = v; passed++
    }
    END {
      if (passed == 0) { print "ERROR: medians: no passing row in the result files" > "/dev/stderr"; exit 1 }
      for (i = 1; i <= n; i++) {
        c = order[i]
        st = (c in stage) ? stage[c] : "shard"
        if (c in cnt) {
          m = cnt[c]
          s = (m % 2) ? val[c, (m + 1) / 2] : int((val[c, m / 2] + val[c, m / 2 + 1]) / 2 + 0.5)
        } else s = (c in secs) ? secs[c] : def
        print c, st, s, ((c in needs) ? needs[c] : "-")
      }
    }' <(cases) <(table_rows) "$@"
}

# seconds: the weight of every case, as groups() reads it.
seconds() {
  check_table
  awk -F'\t' -v def="$DEFAULT_SECONDS" 'FILENAME == ARGV[1] { s[$1] = $3; next }
    { printf "%s\t%d\n", $1, ($1 in s) ? s[$1] : def }' <(rows) <(cases)
}

# check: the table checks of every command, plus a row for every case.
check() {
  local missing
  [ -r "$TIMES" ] || die "no table to check: ${TIMES}"
  [ -n "$(cases)" ] || die "no case in ${CASE_DIR}"
  check_table
  missing=$(awk -F'\t' 'FILENAME == ARGV[1] { r[$1] = 1; next } !($1 in r)' <(rows) <(cases))
  [ -z "$missing" ] || die "$(printf '%s\n' "in ${TIMES}, no row for:" "$missing" "Add each with its stage, its measured seconds and its needs.")"
  echo "OK: every case of ${CASE_DIR} has a row in ${TIMES}"
}

cmd=${1:-}
[ "$#" -gt 0 ] && shift
[ -r "$TIMES" ] && check_override
case "$cmd" in
  base)  base ;;
  plan)  plan "${1:?Usage: $0 plan N}" ;;
  count) count "${1:?Usage: $0 count MAX}" ;;
  cover) cover "${1:?Usage: $0 cover FILE}" ;;
  merge) [ "$#" -ge 1 ] || die "Usage: $0 merge EXPECTED RESULTS..."; merge "$@" ;;
  times) times "$@" ;;
  medians) medians "$@" ;;
  seconds) seconds ;;
  check) check ;;
  *) sed -n '2,81p' "$0" >&2; exit 2 ;;
esac
