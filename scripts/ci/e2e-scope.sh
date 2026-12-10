#!/usr/bin/env bash
# e2e-scope.sh — pick the e2e cases a pull request can affect.
#
# Usage: scripts/ci/e2e-scope.sh check
#        scripts/ci/e2e-scope.sh scope
#        scripts/ci/e2e-scope.sh rows < DIFF
#        scripts/ci/e2e-scope.sh select CHANGED [ROWS]
#
#   check    exits 1 unless every case of tests/e2e has exactly one row in
#            e2e-case-paths.tsv, every row names a case, a base case's row is
#            "-" and every glob matches a tracked file, and only files inside
#            the e2e scope. It names each fault.
#   scope    prints the e2e push path globs and single files, sorted.
#   rows     reads `git diff -U0` output of the two case tables
#            (e2e-case-paths.tsv, e2e-case-times.tsv) on stdin and prints the
#            case of every added or removed row, once each.
#   select CHANGED [ROWS]  prints the shard cases to run, one per line, in
#            name order, from CHANGED (the paths the pull request changed, one
#            per line) and ROWS (the cases whose table rows it changed, from
#            `rows`). Nothing when no path is in the e2e scope. Every shard
#            case when a path is shared wiring (FULL below). Otherwise the
#            smoke cases, every case whose own file or table row changed,
#            every case with a glob that matches a changed path, every case
#            with a glob that matches bin/og when a path under rust/ (og's
#            sources, OG_SOURCES below) changed, and the cases those need
#            (the needs column of e2e-case-times.tsv, followed through).
#            Base cases are never printed: whenever a case
#            runs, the base leg runs all of them. The reason for each pick
#            goes to stderr.
#   prune DIR  deletes from the checkout DIR every file under docs/ and
#            changelog.d/ but the pages of DOCS_READ below (CI only: e2e.yml
#            runs it after each checkout whose result a reuse stands in for).
#   reuse [PIN]  on a batch tip, finds the earlier run of the same pull
#            request whose legs this head may report instead of running
#            them, and prints its PIN, RUN_ID/ATTEMPT/HEAD_SHA. With PIN,
#            judges that run only and prints PIN again when it still holds.
#            Exits 1, with the reason on stderr, when there is none: then
#            every leg runs. The rule is at reuse() below.
#   reuse-paths CHANGED  exits 0 when every path in CHANGED (one per line)
#            may differ from a tested tree without a new run, else 1 and
#            names the first path that may not.
#
# A glob is matched as in bash [[ PATH == GLOB ]]: * matches any characters,
# slashes too, so modules/local/lpa/* covers the whole module.
#
# Env: E2E_CASE_DIR  the case directory (default tests/e2e)
#      E2E_PATHS     the paths table (default scripts/ci/e2e-case-paths.tsv)
#      E2E_TIMES     the times table (default scripts/ci/e2e-case-times.tsv)
#      reuse also reads GITHUB_REPOSITORY, GITHUB_RUN_ID (this run),
#      E2E_SHARDS (the shard legs of a full run), PR and HEAD_SHA (the pull
#      request's head), with GitHub's merge commit checked out with its
#      history.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/../.." && pwd)"
CASE_DIR=${E2E_CASE_DIR:-${REPO}/tests/e2e}
PATHS=${E2E_PATHS:-${REPO}/scripts/ci/e2e-case-paths.tsv}
TIMES=${E2E_TIMES:-${REPO}/scripts/ci/e2e-case-times.tsv}
export LC_ALL=C

# The paths the e2e cases exercise. A pull request that changes none of them
# runs no case. On the nightly run, e2e.yml passes these globs to push-paths.sh.
SCOPE_DIRS=(scripts modules workflows bin conf assets rust tests/e2e .github/actions)
SCOPE_FILES=(tests/fixtures/VERSION tests/fixtures/mirrors.tsv main.nf nextflow.config nextflow_schema.json versions.env .github/workflows/e2e.yml
  # The committed fixtures the cases read (their rows name them too).
  tests/fixtures/annotsv/class45.sh tests/fixtures/consumer_export/sites.tsv.gz
  tests/fixtures/families/stub_families.tsv tests/fixtures/pharmcat/refblocks.g.vcf tests/fixtures/sv/cnvpytor.vcf.in
  'tests/fixtures/sv/consensus-review-*.vcf.in' tests/fixtures/sv/delly.vcf.in tests/fixtures/sv/manta.vcf.in
  tests/fixtures/vcf/combined_allele_clinvar.vcf
  tests/fixtures/vcf/combined_allele_sample.vcf tests/fixtures/vcf/grch37_no_contigs.vcf
  tests/fixtures/vcf/stub-sample-countless.tbi tests/smoke/stranger_input.vcf.in tests/smoke/vntyper_testdata.sh)

# Shared wiring: every case runs through these, so a change to one runs every
# case. The pipeline's entry and config, the shared library and launcher, the
# step table, the alignment and calling steps whose BAM and VCF every case
# starts from, the fixture with its mirrored downloads, and the e2e runner
# and planner themselves.
FULL=(main.nf nextflow.config nextflow_schema.json versions.env assets/steps.tsv
  'workflows/*' 'conf/*' 'scripts/lib/*' scripts/run-all.sh
  scripts/02-alignment.sh scripts/03-deepvariant.sh
  tests/fixtures/VERSION scripts/ci/build-fixture.sh
  tests/fixtures/mirrors.tsv scripts/ci/mirror.sh scripts/ci/fixture-download.sh scripts/ci/e2e-run.sh scripts/ci/e2e-shards.sh scripts/ci/e2e-scope.sh
  tests/e2e/lib.sh 'tests/e2e/bin/*' .github/workflows/e2e.yml '.github/actions/*')

# Run on every pull request that runs any case: the bash steps and the
# Nextflow pipeline from the fixture's FASTQ, and the parity check of the two.
SMOKE=(nextflow-from-fastq-1-bash nextflow-from-fastq-2-nextflow)

# og's sources. The cases run og through bin/og, which runs the binary built
# from these, so a change here picks every case whose row has a glob that
# matches bin/og, as a change to bin/og itself does.
OG_SOURCES=('rust/*')

# The docs pages the e2e cases read: a case checks the text of each. Every
# job of e2e.yml whose result a reuse stands in for (the plan, og and each
# leg) runs `e2e-scope.sh prune .` right after its checkout, which deletes
# every other file under docs/ and changelog.d/. So a case that reads a page
# not listed here fails, and a run that passed never saw another page. A
# change to a page listed here runs every case, and the reuse rule never
# passes one. tests/test_e2e_docs_prune.sh holds each to a tracked regular file.
DOCS_READ=(docs/11-roh-analysis.md docs/25-prs.md docs/35-paralogs.md docs/nextflow.md docs/realignment.md docs/vcf-first.md)
# A .gitattributes can change the checked-out bytes of every file below it,
# whatever its blob: a change to one runs every case, and the reuse rule
# never passes one.
ATTRS=(.gitattributes '*/.gitattributes')
SCOPE_FILES+=("${DOCS_READ[@]}" "${ATTRS[@]}")
FULL+=("${DOCS_READ[@]}" "${ATTRS[@]}")

die() { echo "ERROR: $*" >&2; exit 1; }

cases() {
  local f
  for f in "$CASE_DIR"/*.sh; do
    [ -f "$f" ] || continue
    f=${f##*/}
    [ "$f" = lib.sh ] || echo "${f%.sh}"
  done | sort
}
rows_of() { grep -vE '^[[:space:]]*(#|$)' "$1" || true; }
base_cases() { rows_of "$TIMES" | awk -F'\t' '$2 == "base" {print $1}' | sort; }

tracked() {
  if git -C "$REPO" rev-parse --is-inside-work-tree > /dev/null 2>&1; then
    git -C "$REPO" ls-files
  else
    (cd "$REPO" && find . -type f ! -path './.git/*' | sed 's|^\./||')
  fi
}

check() {
  local bad="" all base c globs g f hit gl out
  [ -f "$PATHS" ] || die "no table ${PATHS}"
  all=$(cases); base=$(base_cases)
  for c in "${SMOKE[@]}"; do
    grep -qx -- "$c" <<< "$all" || bad+="smoke case ${c} is not a file in the case directory"$'\n'
  done
  bad+=$(rows_of "$PATHS" | awk -F'\t' -v list="$(paste -sd' ' - <<< "$all")" -v blist="$(paste -sd' ' - <<< "$base")" '
    BEGIN { n = split(list, c, " "); for (i = 1; i <= n; i++) known[c[i]] = 1
            m = split(blist, b, " "); for (i = 1; i <= m; i++) isbase[b[i]] = 1 }
    {
      if (NF != 2 || $2 == "") { print "row " NR " has " NF " columns, not 2: " $0; next }
      if (seen[$1]++) print "case " $1 " has more than one row"
      if (!($1 in known)) print "row for " $1 ", which is not a file in the case directory"
      if (($1 in isbase) && $2 != "-") print "base case " $1 ": its row must be -, the base leg runs every base case"
    }
    END { for (k in known) if (!(k in seen)) print "case " k " has no row: add one with the globs of the files it runs" }' | sort)
  local -A have=()
  local scope_globs=() p
  for p in "${SCOPE_DIRS[@]}"; do scope_globs+=("${p}/*"); done
  scope_globs+=("${SCOPE_FILES[@]}")
  mapfile -t files < <(tracked)
  for f in "${files[@]}"; do have[$f]=1; done
  while IFS=$'\t' read -r c globs; do
    [ "$globs" = "-" ] && continue
    read -ra gl <<< "$globs"
    for g in "${gl[@]}"; do
      hit=0
      if [[ $g != *[*?[]* ]]; then
        [ -n "${have[$g]:-}" ] && hit=1
      else
        for f in "${files[@]}"; do
          # shellcheck disable=SC2053  # g is a glob on purpose
          if [[ $f == $g ]]; then hit=1; break; fi
        done
      fi
      [ "$hit" = 1 ] || bad+=$'\n'"case ${c}: ${g} matches no tracked file"
      # A file outside the e2e scope never starts a run, so a glob that
      # reaches one would let a change to it merge untested.
      out=""
      if [[ $g != *[*?[]* ]]; then
        in_list "$g" "${scope_globs[@]}" || out=$g
      else
        for f in "${files[@]}"; do
          # shellcheck disable=SC2053  # g is a glob on purpose
          if [[ $f == $g ]] && ! in_list "$f" "${scope_globs[@]}"; then out=$f; break; fi
        done
      fi
      [ -z "$out" ] || bad+=$'\n'"case ${c}: ${g} matches ${out}, which is outside the e2e scope (SCOPE_DIRS, SCOPE_FILES): a change to it would run no case"
    done
  done < <(rows_of "$PATHS" | awk -F'\t' 'NF == 2')
  bad=$(sed '/^$/d' <<< "$bad")
  [ -z "$bad" ] || die "$(printf '%s\n' "in ${PATHS}:" "$bad")"
  echo "Every one of the $(wc -l <<< "$all" | tr -d ' ') cases has one paths row, and every glob matches a file, inside the e2e scope."
}

scope() { { printf '%s/**\n' "${SCOPE_DIRS[@]}"; printf '%s\n' "${SCOPE_FILES[@]}"; } | sort; }

rows() {
  # "+case<TAB>..." or "-case<TAB>...", never the "+++"/"---" file headers.
  awk '/^(\+\+\+|---) / {next} /^[+-][^#[:space:]]/ {s = substr($0, 2); sub(/\t.*/, "", s); if (!seen[s]++) print s}'
}

# in_list PATH GLOB...: whether PATH matches one of the globs.
in_list() {
  local x=$1 g; shift
  # shellcheck disable=SC2053  # g is a glob on purpose
  for g in "$@"; do [[ $x == $g ]] && return 0; done
  return 1
}

select_cases() {
  local changed=$1 rowsf=${2:-/dev/null} p c globs g full="" inscope="" og_src="" picked out gl
  [ -f "$changed" ] || die "select: no file ${changed}"
  [ -e "$rowsf" ] || die "select: no file ${rowsf}"
  check > /dev/null
  local scope_globs=()
  for p in "${SCOPE_DIRS[@]}"; do scope_globs+=("${p}/*"); done
  scope_globs+=("${SCOPE_FILES[@]}")
  while IFS= read -r p; do
    [ -n "$p" ] || continue
    in_list "$p" "${scope_globs[@]}" && inscope=1
    [ -z "$og_src" ] && in_list "$p" "${OG_SOURCES[@]}" && og_src=$p
    if in_list "$p" "${FULL[@]}"; then full=$p; break; fi
  done < "$changed"
  [ -s "$rowsf" ] && inscope=1
  if [ -z "$inscope" ]; then
    echo "No changed path is in the e2e scope: no case runs." >&2
    return 0
  fi
  local base; base=$(base_cases)
  if [ -n "$full" ]; then
    echo "${full} is shared wiring: every case runs." >&2
    comm -23 <(cases) <(echo "$base")
    return 0
  fi
  picked=$(
    for c in "${SMOKE[@]}"; do printf '%s\tsmoke\n' "$c"; done
    while IFS= read -r p; do
      [[ $p == tests/e2e/*.sh ]] && { c=${p#tests/e2e/}; printf '%s\tits file changed\n' "${c%.sh}"; }
    done < "$changed"
    while IFS= read -r c; do [ -n "$c" ] && printf '%s\tits table row changed\n' "$c"; done < "$rowsf"
    while IFS=$'\t' read -r c globs; do
      [ "$globs" = "-" ] && continue
      read -ra gl <<< "$globs"
      while IFS= read -r p; do
        [ -n "$p" ] || continue
        for g in "${gl[@]}"; do
          # shellcheck disable=SC2053  # g is a glob on purpose
          if [[ $p == $g ]]; then printf '%s\truns %s\n' "$c" "$p"; continue 3; fi
        done
      done < "$changed"
      [ -n "$og_src" ] || continue
      for g in "${gl[@]}"; do
        # shellcheck disable=SC2053  # g is a glob on purpose
        if [[ bin/og == $g ]]; then printf '%s\truns og, built from %s\n' "$c" "$og_src"; continue 2; fi
      done
    done < <(rows_of "$PATHS")
  )
  # Keep only real cases outside the base stage, then add their needs.
  out=$(awk -F'\t' -v list="$(cases | paste -sd' ' -)" -v blist="$(paste -sd' ' - <<< "$base")" '
    BEGIN { n = split(list, cs, " "); for (i = 1; i <= n; i++) known[cs[i]] = 1
            m = split(blist, b, " "); for (i = 1; i <= m; i++) isbase[b[i]] = 1 }
    FILENAME == ARGV[1] { if ($0 !~ /^[[:space:]]*(#|$)/ && $4 != "-") needs[$1] = $4; next }
    ($1 in known) && !($1 in isbase) && !($1 in why) { why[$1] = $2; order[++k] = $1 }
    END {
      for (i = 1; i <= k; i++) {
        c = order[i]
        if (!(c in needs)) continue
        m = split(needs[c], d, ",")
        for (j = 1; j <= m; j++) if (!(d[j] in why)) { why[d[j]] = "needed by " c; order[++k] = d[j] }
      }
      for (i = 1; i <= k; i++) print order[i] "\t" why[order[i]]
    }' "$TIMES" <(printf '%s\n' "$picked") | sort)
  awk -F'\t' '{print "  " $1 ": " $2}' <<< "$out" >&2
  echo "$(grep -c . <<< "$out") of $(comm -23 <(cases) <(echo "$base") | wc -l | tr -d ' ') shard cases run, and the base cases." >&2
  cut -f1 <<< "$out"
}

# prune DIR: in the checkout DIR, deletes every file and symlink under docs/
# and changelog.d/ but the pages of DOCS_READ (a listed page that is a
# symlink goes too), then the empty folders, and fails unless only those
# pages are left.
prune() {
  local dir=$1 d f n=0 found=()
  [ -d "$dir" ] || die "prune: no folder ${dir}"
  cd "$dir"
  for d in docs changelog.d; do if [ -e "$d" ] || [ -L "$d" ]; then found+=("$d"); fi; done
  [ "${#found[@]}" -gt 0 ] || die "prune: neither docs/ nor changelog.d/ is in ${dir}"
  find -P "${found[@]}" ! -type d -print0 > "${TMPF}" || die "prune: could not list ${found[*]}"
  while IFS= read -r -d '' f; do
    if [ -f "$f" ] && [ ! -L "$f" ] && in_list "$f" "${DOCS_READ[@]}"; then continue; fi
    rm -f -- "$f" || die "prune: could not delete ${f}"
    n=$((n + 1))
  done < "$TMPF"
  for d in "${found[@]}"; do
    if [ -d "$d" ] && [ ! -L "$d" ]; then find -P "$d" -depth -type d -empty -delete || die "prune: could not clear ${d}"; fi
  done
  found=(); for d in docs changelog.d; do if [ -e "$d" ] || [ -L "$d" ]; then found+=("$d"); fi; done
  if [ "${#found[@]}" -gt 0 ]; then
    find -P "${found[@]}" ! -type d -print0 > "${TMPF}" || die "prune: could not list ${found[*]}"
    while IFS= read -r -d '' f; do
      if ! { [ -f "$f" ] && [ ! -L "$f" ] && in_list "$f" "${DOCS_READ[@]}"; }; then die "prune: ${f} is still there"; fi
    done < "$TMPF"
  fi
  echo "Deleted ${n} files under docs/ and changelog.d/ that no case reads. Kept DOCS_READ (scripts/ci/e2e-scope.sh): ${DOCS_READ[*]}. A case that reads another page fails: list the page there."
}

# Reusing an earlier run's legs. A batch tip runs every case, about two
# hours, and is often pushed again only to fix a page. Then this run may
# report an earlier run's legs instead of running them. The rule is small
# on purpose, and any doubt runs every leg.
#
# The earlier run R, pinned by its id, its attempt and its head SHA, must be:
#   - a completed pull_request run of e2e.yml for this pull request, from a
#     lander/ or review/ branch of this repository (never a fork), started
#     before this run (a lower run id), whose latest attempt ended success;
#   - whole in that attempt: its job list holds every job (total_count),
#     each of that attempt, and e2e-scope, e2e-plan, og, the base leg,
#     exactly E2E_SHARDS shard legs and e2e each ended success. A run whose
#     legs were skipped, as one that reused, never counts, so a reuse never
#     chains on a reuse. A tip runs every case whenever its legs run;
#   - tested on this run's base: its e2e-scope job recorded the merge it
#     tested (the annotation e2e-tested, base=<main> head=<head>). That head
#     is R's head, that base is this run's base, and the base is an
#     ancestor of R's head, so R tested exactly the tree of R's head.
#   - still that attempt, completed success, when read again after its jobs.
# And `git diff --no-renames --ignore-submodules=none <R's head> HEAD` holds
# only regular files (modes 100644 and 100755 on both sides) that are pages
# under docs/ or fragments under changelog.d/: never a page the cases read
# (DOCS_READ) and never a .gitattributes, which can change how other files
# are checked out. Each page of DOCS_READ, and each folder above it, is a
# regular file and a folder in both trees, so no listed page can be a
# symlink to a page that may change. The workflows and scripts are then the
# ones R ran, and R's jobs ran without any other file under docs/ or
# changelog.d/ (prune): what may differ was not there when R passed.
# The pull request carries no label e2e-full, read on every page; a failed
# read is a no.
#
# reuse takes the newest run that holds. The job e2e calls reuse PIN again
# and passes only when that same run still holds.

# reusable_path PATH: whether PATH may differ from a tested tree; when not,
# prints why.
reusable_path() {
  local p=$1
  if [[ ${p##*/} == .gitattributes ]]; then echo "${p} can change how other files are checked out"; return 1; fi
  if [[ $p != docs/* && $p != changelog.d/* ]]; then echo "${p} is not a docs page or a changelog fragment"; return 1; fi
  if in_list "$p" "${DOCS_READ[@]}"; then echo "${p} is a page the e2e cases read (DOCS_READ)"; return 1; fi
}

reuse_paths() {
  local changed=$1 p why
  [ -f "$changed" ] || die "reuse-paths: no file ${changed}"
  while IFS= read -r p; do
    [ -n "$p" ] || continue
    if ! why=$(reusable_path "$p"); then echo "$why" >&2; return 1; fi
  done < "$changed"
}

need_env() {
  local v
  for v in "$@"; do [ -n "${!v:-}" ] || die "$v is not set"; done
  [[ $PR =~ ^[0-9]+$ ]] || die "PR is '${PR}', not a number"
  [[ $E2E_SHARDS =~ ^[0-9]+$ ]] || die "E2E_SHARDS is '${E2E_SHARDS}', not a number"
  [[ $GITHUB_RUN_ID =~ ^[0-9]+$ ]] || die "GITHUB_RUN_ID is '${GITHUB_RUN_ID}', not a number"
}

# judge_run ID [ATTEMPT HEAD_SHA]: sets JUDGED to ID/ATTEMPT/HEAD_SHA when
# run ID holds (rule above, on base BASE), else prints why it does not.
JUDGED=""
judge_run() {
  local id=$1 pa=${2:-} ps=${3:-} d a why sid ann head
  JUDGED=""
  d=$(mktemp -d); TMPS+=("$d")
  gh api "repos/${GITHUB_REPOSITORY}/actions/runs/${id}" > "$d/run.json" || { echo "run ${id} could not be read"; return 0; }
  a=$(jq -r '.run_attempt' "$d/run.json") || a=""
  [[ $a =~ ^[0-9]+$ ]] || { echo "run ${id} names no attempt"; return 0; }
  gh api "repos/${GITHUB_REPOSITORY}/actions/runs/${id}/attempts/${a}/jobs?per_page=100" > "$d/jobs.json" \
    || { echo "the jobs of run ${id} could not be read"; return 0; }
  why=$(jq -nr --slurpfile r "$d/run.json" --slurpfile j "$d/jobs.json" --arg repo "$GITHUB_REPOSITORY" \
    --arg this "$GITHUB_RUN_ID" --argjson pr "$PR" --argjson shards "$E2E_SHARDS" --arg pa "$pa" --arg ps "$ps" '
    $r[0] as $r | $j[0] as $j | ($j.jobs // []) as $jobs
    | def need(c; why): if c then empty else why end;
      def ok(name): [$jobs[] | select(.name | test(name))] as $m
        | need(($m | length) == 1 and $m[0].status == "completed" and $m[0].conclusion == "success";
               "its job matching \(name) is \([$m[] | "\(.status) \(.conclusion)"] | if length == 0 then "missing" else join(", ") end)");
      [$jobs[] | select(.name | test("^e2e shard [0-9]+$"))] as $sh
    | need($r.path == ".github/workflows/e2e.yml"; "it is a run of \($r.path), not of e2e.yml"),
      need($r.event == "pull_request"; "it ran on \($r.event), not on a pull request"),
      need($r.status == "completed" and $r.conclusion == "success"; "it is \($r.status) \($r.conclusion), not completed success"),
      need($r.repository.full_name == $repo and $r.head_repository.full_name == $repo; "its head is in \($r.head_repository.full_name), not \($repo)"),
      need(($r.head_branch // "") | test("^(lander|review)/"); "its branch \($r.head_branch) is not a batch tip"),
      need($r.id < ($this | tonumber); "it did not start before this run"),
      need([$r.pull_requests[]?.number] | index($pr) != null; "it is not a run of pull request #\($pr)"),
      need($pa == "" or ($r.run_attempt | tostring) == $pa; "its latest attempt is \($r.run_attempt), not the pinned \($pa)"),
      need($ps == "" or $r.head_sha == $ps; "its head is \($r.head_sha), not the pinned \($ps)"),
      need($j.total_count == ($jobs | length); "its attempt lists \($jobs | length) of \($j.total_count) jobs"),
      need(all($jobs[]; .run_attempt == $r.run_attempt); "a job it lists is from another attempt"),
      ok("^e2e-scope$"), ok("^e2e-plan$"), ok("^og$"), ok("^e2e base( \\(base\\))?$"), ok("^e2e$"),
      need(($sh | length) == $shards and ([$sh[].name] | unique | length) == $shards;
           "it has \($sh | length) shard legs (\([$sh[].name] | unique | length) distinct), not \($shards)"),
      ($sh[] | select(.status != "completed" or .conclusion != "success")
         | "its leg \(.name) is \(.status) \(.conclusion)")') || { echo "run ${id} could not be judged"; return 0; }
  [ -z "$why" ] || { echo "$why"; return 0; }
  head=$(jq -r .head_sha "$d/run.json")
  sid=$(jq -r '.jobs[] | select(.name == "e2e-scope") | .id' "$d/jobs.json")
  gh api "repos/${GITHUB_REPOSITORY}/check-runs/${sid}/annotations?per_page=100" > "$d/ann.json" \
    || { echo "the annotations of run ${id} could not be read"; return 0; }
  ann=$(jq -r '[.[] | select(.title == "e2e-tested") | .message] | if length == 1 then .[0] else "" end' "$d/ann.json") || ann=""
  [[ $ann =~ ^base=([0-9a-f]{40})\ head=([0-9a-f]{40})$ ]] \
    || { echo "run ${id} recorded no single e2e-tested base and head"; return 0; }
  [ "${BASH_REMATCH[2]}" = "$head" ] || { echo "run ${id} tested head ${BASH_REMATCH[2]}, not its own head ${head}"; return 0; }
  [ "${BASH_REMATCH[1]}" = "$BASE" ] || { echo "run ${id} tested on base ${BASH_REMATCH[1]}, not on this run's base ${BASE}"; return 0; }
  # A re-run started while the jobs were read supersedes the attempt judged.
  gh api "repos/${GITHUB_REPOSITORY}/actions/runs/${id}" > "$d/again.json" || { echo "run ${id} could not be read again"; return 0; }
  jq -e --argjson a "$a" '.run_attempt == $a and .status == "completed" and .conclusion == "success"' "$d/again.json" > /dev/null \
    || { echo "run ${id} changed while it was judged: it is now attempt $(jq -r '"\(.run_attempt) \(.status) \(.conclusion)"' "$d/again.json" 2> /dev/null)"; return 0; }
  JUDGED="${id}/${a}/${head}"
}

BASE=""
reuse() {
  local pin=${1:-} tmp ref ids id pa="" ps="" e labels meta sm dm m p t d
  need_env GITHUB_REPOSITORY GITHUB_RUN_ID PR E2E_SHARDS HEAD_SHA
  tmp=$(mktemp -d); TMPS+=("$tmp")
  [ "$(git rev-parse -q --verify 'HEAD^2' 2> /dev/null)" = "$HEAD_SHA" ] \
    || die "HEAD is not GitHub's merge of ${HEAD_SHA} into main"
  BASE=$(git rev-parse HEAD^1)
  labels=$(gh api --paginate "repos/${GITHUB_REPOSITORY}/issues/${PR}/labels?per_page=100" --jq '.[].name') \
    || die "could not read the labels of pull request #${PR}"
  if grep -qx e2e-full <<< "$labels"; then die "pull request #${PR} carries the label e2e-full"; fi
  if [ -n "$pin" ]; then
    [[ $pin =~ ^([0-9]+)/([0-9]+)/([0-9a-f]{40})$ ]] || die "the pin '${pin}' is not RUN_ID/ATTEMPT/HEAD_SHA"
    ids=${BASH_REMATCH[1]} pa=${BASH_REMATCH[2]} ps=${BASH_REMATCH[3]}
  else
    # The branch comes from the pull request, not from the workflow, where
    # every branch rule must be the tip key or the dependency key
    # (scripts/ci/check-ci-keys.sh).
    gh api "repos/${GITHUB_REPOSITORY}/pulls/${PR}" > "$tmp/pr.json" || die "could not read pull request #${PR}"
    ref=$(jq -er '.head.ref | @uri' "$tmp/pr.json") || die "could not read the branch of pull request #${PR}"
    gh api "repos/${GITHUB_REPOSITORY}/actions/workflows/e2e.yml/runs?event=pull_request&branch=${ref}&status=completed&per_page=50" \
      > "$tmp/runs.json" || die "could not list the earlier runs"
    ids=$(jq -r --argjson pr "$PR" --arg this "$GITHUB_RUN_ID" '
      [.workflow_runs[] | select(.conclusion == "success" and .id < ($this | tonumber)
                                 and ([.pull_requests[]?.number] | index($pr) != null))]
      | sort_by(-.id) | .[].id' "$tmp/runs.json") || die "could not read the earlier runs"
  fi
  for id in $ids; do
    judge_run "$id" "$pa" "$ps" > "$tmp/why"
    [ -z "$JUDGED" ] || break
    echo "Run ${id} is passed over: $(head -n 1 "$tmp/why")" >&2
  done
  [ -n "$JUDGED" ] || die "no earlier run of pull request #${PR} holds"
  e=${JUDGED##*/}
  git cat-file -e "${e}^{commit}" 2> /dev/null || git fetch -q --no-tags origin "$e" || die "could not fetch ${e}"
  git merge-base --is-ancestor "$BASE" "$e" || die "the base ${BASE} is not an ancestor of ${e}"
  git diff --no-renames --ignore-submodules=none --raw "$e" HEAD > "$tmp/raw.txt" || die "could not diff ${e} with HEAD"
  # :<mode> <mode> <blob> <blob> <status><TAB><path>, one per path.
  while IFS=$'\t' read -r meta p; do
    read -r sm dm _ <<< "${meta#:}"
    for m in "$sm" "$dm"; do
      case $m in 000000|100644|100755) ;; *) die "${p} is a ${m} entry, not a regular file" ;; esac
    done
    printf '%s\n' "$p"
  done < "$tmp/raw.txt" > "$tmp/changed.txt"
  for t in "$e" HEAD; do
    for p in "${DOCS_READ[@]}"; do
      d=$p
      while [[ $d == */* ]]; do
        d=${d%/*}
        m=$(git ls-tree "$t" -- "$d" | cut -d' ' -f1)
        [ "$m" = 040000 ] || die "in ${t}, ${d} (above ${p}) is ${m:-missing}, not a folder"
      done
      m=$(git ls-tree "$t" -- "$p" | cut -d' ' -f1)
      [[ $m == 100644 || $m == 100755 ]] || die "in ${t}, ${p} is ${m:-missing}, not a regular file"
    done
  done
  echo "Changed since ${e} (run ${JUDGED%%/*}): $(paste -sd' ' "$tmp/changed.txt")" >&2
  reuse_paths "$tmp/changed.txt" || die "so run ${JUDGED%%/*} cannot stand in for this tree"
  echo "$JUDGED"
}

# Read by reuse, which refuses to run when one is empty (need_env).
GITHUB_REPOSITORY=${GITHUB_REPOSITORY:-} GITHUB_RUN_ID=${GITHUB_RUN_ID:-} PR=${PR:-}
E2E_SHARDS=${E2E_SHARDS:-} HEAD_SHA=${HEAD_SHA:-}
TMPS=()
TMPF=$(mktemp); TMPS+=("$TMPF")
trap 'rm -rf "${TMPS[@]}"' EXIT
cmd=${1:-}
[ "$#" -gt 0 ] && shift
case "$cmd" in
  check)  check ;;
  scope)  scope ;;
  rows)   rows ;;
  select) select_cases "${1:?Usage: $0 select CHANGED [ROWS]}" "${2:-}" ;;
  prune)  prune "${1:?Usage: $0 prune DIR}" ;;
  reuse)  reuse "${1:-}" ;;
  reuse-paths) reuse_paths "${1:?Usage: $0 reuse-paths CHANGED}" ;;
  *) sed -n '2,52p' "$0" >&2; exit 2 ;;
esac
