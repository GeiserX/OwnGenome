#!/usr/bin/env bash
# check-links.sh: check that every download URL in scripts/ and docs/ answers.
#
# The reference FASTA URL answered 403 and four groups of doc links answered
# 404 while CI stayed green, because nothing ever requested them. This script
# collects the URLs a user is told to download and asks each one:
#   - scripts/**/*.sh (not scripts/ci/): every URL on a line that is not a
#     comment (download calls, URL variables and the "try manually" hints);
#   - docs/**/*.md: every URL inside a fenced code block (the commands a
#     user pastes);
#   - assets/data-sources.tsv: the url and value columns of each row that
#     are URLs, one per part for a family ({part}, A..B), so a source setup
#     downloads through og setup fetch is checked where its pin lives.
# ${NAME} and $NAME are filled in from versions.env, so a URL built from a pin
# (the PCGR bundle date, the GRIDSS commit) is checked at that pin. A URL that
# still holds a variable, a printf %s or a glob is listed as skipped.
#
# Each URL gets a HEAD request with redirects followed. A HEAD error can
# fall back to a one-byte Range GET. A 200 or 206 passes when curl completes
# or stops at the Range size cap. A 404, a 410, or a redirect from a resource
# to a homepage fails. The checker retries one transport failure and backs
# off for HTTP 408, 429 and 5xx.
# Requests are capped at 8 seconds each, 25 seconds per URL and 240 seconds
# per batch by default. A confirmed upstream 5xx can be listed in the dated
# check-links-outages.tsv file. The checker still probes it and reports it.
#
# Usage:
#   scripts/ci/check-links.sh [ROOT]     check the tree at ROOT (default: repo)
#   scripts/ci/check-links.sh --since REF [ROOT]   only URLs that REF did not
#                                        have (a pull request's new links)
#   scripts/ci/check-links.sh --list [ROOT]   print the URLs, request nothing
#   scripts/ci/check-links.sh --self-test
#
# Prints Markdown on stdout. Exit 0 when every URL answers, 1 when one does
# not or when no URL was found (an empty check is a failure).
set -euo pipefail
# Bash 3.2 retains errexit in substitutions in POSIX mode.
shopt -s inherit_errexit 2>/dev/null || set -o posix

script_dir=$(dirname "$0")
REPO_ROOT=$(cd "$script_dir/../.." && pwd)
# og fills the versions.env variables (og dev versions expand,
# rust/crates/og-dev; bin/og picks the build for this machine); OG names
# another og binary.
OG=${OG:-${REPO_ROOT}/bin/og}
JOBS=${LINKS_JOBS:-8}
LINKS_REQUEST_TIMEOUT=${LINKS_REQUEST_TIMEOUT:-8}
LINKS_URL_TIMEOUT=${LINKS_URL_TIMEOUT:-25}
LINKS_BATCH_TIMEOUT=${LINKS_BATCH_TIMEOUT:-240}
LINKS_5XX_TRIES=${LINKS_5XX_TRIES:-3}
LINKS_5XX_DELAY=${LINKS_5XX_DELAY:-2}
LINKS_OUTAGES_FILE=${LINKS_OUTAGES_FILE:-$REPO_ROOT/scripts/ci/check-links-outages.tsv}

# A missing match is meaningful to callers. A grep error is always fatal,
# including when the caller uses grep_checked in a condition.
grep_checked() {
  local context=$1 status=0
  shift
  grep "$@" || status=$?
  if [ "$status" -gt 1 ]; then
    printf 'ERROR: %s (grep exited %s)\n' "$context" "$status" >&2
    exit "$status"
  fi
  return "$status"
}

# Prints "URL<TAB>file:line" for every script or fenced-doc candidate, before
# variable expansion. Check each producer before consuming its file.
raw_urls() {
  local root=$1 tmp=$2 f loc line u
  : > "$tmp/source-lines" || return 1
  if [ -d "$root/scripts" ]; then
    find "$root/scripts" -name '*.sh' -type f -not -path '*/scripts/ci/*' > "$tmp/files" || return 1
    sort < "$tmp/files" > "$tmp/sorted-files" || return 1
    while IFS= read -r f; do
      awk -v F="${f#"$root"/}" '!/^[[:space:]]*#/ && /https?:\/\// { print F ":" FNR "\t" $0 }' "$f" \
        >> "$tmp/source-lines" || return 1
    done < "$tmp/sorted-files"
  fi
  if [ -d "$root/docs" ]; then
    find "$root/docs" -name '*.md' -type f > "$tmp/files" || return 1
    sort < "$tmp/files" > "$tmp/sorted-files" || return 1
    while IFS= read -r f; do
      awk -v F="${f#"$root"/}" '
        /^[[:space:]]*(```|~~~)/ { inb = !inb; next }
        inb && /https?:\/\// { print F ":" FNR "\t" $0 }' "$f" >> "$tmp/source-lines" || return 1
    done < "$tmp/sorted-files"
  fi
  while IFS=$'\t' read -r loc line; do
    grep_checked 'could not scan sources' -oE "https?://[^[:space:]\"'\`<>()]+" \
      <<< "$line" > "$tmp/line-urls" || [ "$?" -eq 1 ] || return 1
    while IFS= read -r u; do
      printf '%s\t%s\n' "$u" "$loc" || return 1
    done < "$tmp/line-urls"
  done < "$tmp/source-lines"
}

# Fills ${NAME} and $NAME from the versions.env under $1, reading stdin, and
# drops trailing punctuation. A versions.env line that is not a plain
# NAME="value" fails the check instead of being left out.
expand_vars() {
  "$OG" dev versions expand --env "${1}/versions.env"
}

# Enumerate the URL and checksum-list fields, then resolve them with setup's
# own parser. Only a whole-field bare $NAME pin needs conversion. In a
# literal HTTP field, a dollar sign is part of the URL unless setup expands it.
table_urls() (
  local root table tmp file id line field part url
  local -a args
  root=$(cd -- "$1" && pwd) || return 1
  table="$root/assets/data-sources.tsv"
  [ -f "$table" ] || return 0
  tmp=$(mktemp -d) || return 1
  trap 'rm -rf "$tmp"' EXIT
  mkdir -p "$tmp/assets" "$tmp/scripts/lib" || return 1
  if [ -f "$root/versions.env" ]; then
    ln -s "$root/versions.env" "$tmp/versions.env" || return 1
  else
    : > "$tmp/versions.env" || return 1
  fi
  for file in scripts/lib/common.sh scripts/setup.sh; do
    if [ -f "$root/$file" ]; then
      ln -s "$root/$file" "$tmp/$file" || return 1
    fi
  done

  awk -F '\t' -v OFS='\t' -v dest="$tmp/assets/data-sources.tsv" '
    function brace(s) {
      return s ~ /^\$[A-Z][A-Z0-9_]*$/ ? "$" "{" substr(s, 2) "}" : s
    }
    function emit(field, part) { print $1, FNR, field, part }
    !/^#/ && $1 != "id" && NF >= 8 {
      $6 = brace($6)
      $8 = brace($8)
      for (col = 6; col <= 8; col += 2) {
        if (col == 6 ? ($6 == "" || $6 == "-") : ($8 !~ /^(https?:\/\/|\$)/)) continue
        field = (col == 6 ? "url" : "value")
        if ($5 == "") { emit(field, ""); continue }
        count = split($5, parts, " "); for (i = 1; i <= count; i++) {
          if (split(parts[i], range, /\.\./) == 2 && range[1] ~ /^[0-9]+$/ && range[2] ~ /^[0-9]+$/ && range[1]+0 <= range[2]+0) {
            for (j = range[1]+0; j <= range[2]+0; j++) emit(field, j)
          } else {
            emit(field, parts[i])
          }
        }
      }
    }
    { print > dest }
  ' "$table" > "$tmp/fields" || return 1
  while IFS=$'\t' read -r id line field part; do
    args=(setup source "$id" "$field" --root "$tmp")
    if [ -n "$part" ]; then args+=(--part "$part"); fi
    if ! url=$("$OG" "${args[@]}"); then
      echo "ERROR: assets/data-sources.tsv:$line: cannot resolve $field for $id" >&2
      return 1
    fi
    case "$url" in
      http://*|https://*)
        if [[ "$url" == *[[:space:]]* ]]; then
          echo "ERROR: assets/data-sources.tsv:$line: $field for $id contains whitespace" >&2
          return 1
        fi
        printf '%s\tassets/data-sources.tsv:%s\n' "$url" "$line" || return 1
        ;;
      *)
        if [ "$field" = url ] && [ "$url" != "-" ]; then
          echo "ERROR: assets/data-sources.tsv:$line: $field for $id is not an HTTP URL" >&2
          return 1
        fi
        ;;
    esac
  done < "$tmp/fields"
)

# Prints "URL<TAB>locations" (locations joined by ", "), one line per URL.
collect() (
  local root=$1 tmp
  tmp=$(mktemp -d) || return 1
  trap 'rm -rf "$tmp"' EXIT
  raw_urls "$root" "$tmp" > "$tmp/raw-urls" || return 1
  expand_vars "$root" < "$tmp/raw-urls" > "$tmp/urls" || return 1
  table_urls "$root" >> "$tmp/urls" || return 1
  awk -F'\t' '
    $1 !~ /^https?:\/\// { next }
    !seen[$1,$2]++ {
      if ($1 in loc) { loc[$1] = loc[$1] ", " $2 }
      else { order[++n] = $1; loc[$1] = $2 }
    }
    END { for (i = 1; i <= n; i++) print order[i] "\t" loc[order[i]] }' "$tmp/urls"
)

# True when URL $1 cannot be requested as written.
unresolved() {
  local url=$1
  while [[ "$url" =~ %[[:xdigit:]]{2} ]]; do
    url=${url/"${BASH_REMATCH[0]}"/}
  done
  case "$url" in
    *'%'*|*'{'*|*'}'*) return 0 ;;
  esac
  if [[ "$2" != *assets/data-sources.tsv:* && ( "$url" == *'$'* || "$url" == *'*'* ) ]]; then
    return 0
  fi
  local host=${1#*://}
  host=${host%%/*}
  case "$host" in
    *.invalid|*.example|example.com|*.example.com|localhost|localhost:*|127.0.0.1*) return 0 ;;
    *.*) ;;
    *) return 0 ;;  # no dot: a placeholder such as https://url/to/your/data
  esac
  return 1
}

# Clip each curl attempt, including redirects and a Range GET, to both
# the URL and batch deadlines.
request() {
  local url=$1 deadline=$2 method=$3 now remaining limit response code effective bytes error rc=0
  local -a args
  now=$(date +%s)
  remaining=$((deadline - now))
  if [ "$now" -ge "$LINKS_BATCH_DEADLINE" ]; then
    code='batch budget exhausted'
  elif [ "$remaining" -le 0 ]; then
    code='timed out'
  else
    limit=$((remaining < LINKS_REQUEST_TIMEOUT ? remaining : LINKS_REQUEST_TIMEOUT))
    if [ "$method" = head ]; then args=(-I); else args=(-r 0-0 --max-filesize 1); fi
    response=$(curl -q -s -o /dev/null -w '%{http_code}\t%{url_effective}\t%{size_download}\t%{errormsg}' -L --globoff --path-as-is \
      --connect-timeout "$limit" --max-time "$limit" \
      -A 'OwnGenome link check (curl)' "${args[@]}" "$url" 2>/dev/null) || rc=$?
    IFS=$'\t' read -r code effective bytes error <<< "$response"

    case "$code" in
      [45][0-9][0-9]) ;;  # Keep a known HTTP error even if the body did not finish.
      *)
        if [ "$rc" -eq 28 ]; then
          code='timed out'
        elif [ "$rc" -ne 0 ]; then
          # Some curl versions use exit 56 when a streaming transfer hits the cap.
          if ! [[ "$method" = get && ( "$code" = 200 || "$code" = 206 ) && ( "$rc" -eq 63 || \
              ( "$rc" -eq 56 && "$bytes" = 1 && "$error" == 'Exceeded the maximum allowed file size '* ) ) ]]; then
            code=000
          fi
        fi
        ;;
    esac
    if [[ "$code" = 200 || "$code" = 206 ]]; then
      local origin=${url%%[?#]*} target=${effective%%[?#]*} authority
      local root_url='^https?://[^/]+/?$'
      if [[ "$target" =~ $root_url && ! "$origin" =~ $root_url ]]; then
        authority=${target#*://}
        # Report the destination without signed parameters or user info.
        code="homepage redirect to ${target%%://*}://${authority##*@}"
      fi
    fi
  fi
  printf '%s\n' "${code:-000}"
}

probe_url() {
  local url=$1 code deadline now delay method=head http_attempt=1 transport_retried=0
  now=$(date +%s)
  deadline=$((now + LINKS_URL_TIMEOUT))
  if [ "$deadline" -gt "$LINKS_BATCH_DEADLINE" ]; then deadline=$LINKS_BATCH_DEADLINE; fi
  while :; do
    code=$(request "$url" "$deadline" "$method")
    case "$code" in
      200|206|404|410|'batch budget exhausted'|'homepage redirect to '*) break ;;
      'timed out'|000)
        [ "$transport_retried" -eq 0 ] || break
        transport_retried=1
        delay=$LINKS_5XX_DELAY
        ;;
      408|429|5[0-9][0-9])
        [ "$http_attempt" -lt "$LINKS_5XX_TRIES" ] || break
        delay=$((LINKS_5XX_DELAY * http_attempt))
        http_attempt=$((http_attempt + 1))
        method='get'
        ;;
      *)
        [ "$method" = head ] || break
        method='get'
        delay=0
        ;;
    esac
    now=$(date +%s)
    [ "$((now + delay))" -lt "$deadline" ] || break
    if [ "$delay" -gt 0 ]; then sleep "$delay"; fi
  done
  printf '%s\t%s\n' "$code" "$url"
}

probe_host() {
  local url
  while IFS= read -r url; do
    probe_url "$url"
  done < "$1"
}

count_urls() {
  local count
  if ! count=$(wc -l < "$1") || ! [[ "$count" =~ ^[[:space:]]*([0-9]+)[[:space:]]*$ ]]; then
    echo 'ERROR: could not count URLs' >&2
    return 1
  fi
  printf '%s\n' "${BASH_REMATCH[1]}"
}

report_skips() {
  local url loc nskip=$2
  if [ "$nskip" -gt 0 ]; then
    printf '\n<details><summary>Not checked, because they hold a run-time value: %s</summary>\n\n' "$nskip"
    while IFS=$'\t' read -r url loc; do
      # shellcheck disable=SC2016  # literal backticks for Markdown
      printf -- '- `%s` (%s)\n' "$url" "$loc"
    done < "$1"
    printf '\n</details>\n'
  fi
}

# Keep the original expiry as a failure, even for an unchanged or recovered URL.
# Only active rows can match a probe or generate a recovery note.
read_outages() {
  local active=$1 failures=$2 today expires status url reason
  today=$(date -u +%F) || return 1
  while IFS=$'\t' read -r expires status url reason || [ -n "$expires" ]; do
    case "$expires" in ""|\#*) continue ;; esac
    if ! [[ "$expires" =~ ^[0-9]{4}-(0[1-9]|1[0-2])-(0[1-9]|[12][0-9]|3[01])$ \
        && "$status" =~ ^5[0-9]{2}$ && "$url" =~ ^https?://[^[:space:]]+$ && -n "$reason" ]]; then
      echo "ERROR: invalid outage entry in $LINKS_OUTAGES_FILE" >&2
      return 1
    fi
    if [[ "$expires" < "$today" || "$expires" == "$today" ]]; then
      printf 'outage exception expired on %s UTC\t%s\t%s\n' "$expires" "$url" "outage exception list" >> "$failures" || return 1
    else
      printf '%s\t%s\t%s\n' "$expires" "$status" "$url" >> "$active" || return 1
    fi
  done < "$LINKS_OUTAGES_FILE"
}

# check_tree ROOT [SINCE]: check the URLs under ROOT; with SINCE (a git ref of
# ROOT's repository), only the URLs that tree did not already have.
check_tree() (
  local root=$1 since=${2:-} tmp n nskip ngood=0 nbad=0 nold=0 noutages=0 url loc code expires
  if ! [[ "$JOBS" =~ ^[1-9][0-9]?$ && "$LINKS_REQUEST_TIMEOUT" =~ ^[1-9][0-9]?$ \
      && "$LINKS_URL_TIMEOUT" =~ ^[1-9][0-9]?$ && "$LINKS_BATCH_TIMEOUT" =~ ^[1-9][0-9]{0,2}$ \
      && "$LINKS_5XX_TRIES" =~ ^[1-5]$ && "$LINKS_5XX_DELAY" =~ ^[0-5]$ \
      && "${LINKS_BATCH_DEADLINE:-0}" =~ ^[0-9]{1,12}$ ]]; then
    echo "ERROR: invalid link worker, timeout or retry setting" >&2
    return 1
  fi
  tmp=$(mktemp -d) || return 1
  trap 'rm -rf "$tmp"' EXIT
  touch "$tmp/check" "$tmp/skip" "$tmp/old" "$tmp/active" "$tmp/outages" "$tmp/failures" "$tmp/codes"
  read_outages "$tmp/active" "$tmp/failures" || return 1
  collect "$root" > "$tmp/list" || { echo "ERROR: could not scan sources under $root" >&2; return 1; }
  if [ -n "$since" ] && [ -s "$tmp/list" ]; then
    mkdir "$tmp/base"
    if ! git -C "$root" archive "$since" 2>/dev/null | tar -x -C "$tmp/base"; then
      echo "ERROR: could not read the tree of $since" >&2
      return 1
    fi
    if ! collect "$tmp/base" > "$tmp/base-urls" || ! cut -f1 "$tmp/base-urls" > "$tmp/old"; then
      echo "ERROR: could not scan sources in $since" >&2
      return 1
    fi
  fi
  while IFS=$'\t' read -r url loc; do
    [ -n "$url" ] || continue
    if grep_checked 'could not scan sources' -xF -- "$url" "$tmp/old" >/dev/null; then
      nold=$((nold + 1))
    elif unresolved "$url" "$loc"; then
      printf '%s\t%s\n' "$url" "$loc" >> "$tmp/skip"
    else
      printf '%s\n' "$url" >> "$tmp/check"
    fi
  done < "$tmp/list"
  n=$(count_urls "$tmp/check") || return 1
  nskip=$(count_urls "$tmp/skip") || return 1

  if [ "$n" -gt 0 ]; then
    local now deadline
    now=$(date +%s)
    deadline=$((now + LINKS_BATCH_TIMEOUT))
    if [ -z "${LINKS_BATCH_DEADLINE:-}" ] || [ "$LINKS_BATCH_DEADLINE" -gt "$deadline" ]; then
      LINKS_BATCH_DEADLINE=$deadline
    fi
    export -f request probe_url probe_host
    export LINKS_BATCH_DEADLINE LINKS_REQUEST_TIMEOUT LINKS_URL_TIMEOUT LINKS_5XX_TRIES LINKS_5XX_DELAY
    # Keep each host serial. Pass only the file names through xargs.
    awk -F/ -v dir="$tmp" '
      { host = tolower($3); sub(/[?#].*$/, "", host); sub(/^.*@/, "", host); sub(/:[0-9]+$/, "", host)
        if (!(host in slot)) slot[host] = ++n
        file = dir "/host." slot[host]; print > file }
    ' "$tmp/check"
    # shellcheck disable=SC2016  # $1 expands in the child bash
    if ! printf '%s\0' "$tmp"/host.* | xargs -0 -P "$JOBS" -n 1 "$BASH" -euo pipefail -c '
      shopt -s inherit_errexit 2>/dev/null || set -o posix
      probe_host "$1"
    ' _ > "$tmp/codes"; then
      printf 'URL probe workers failed\t%s\t-\n' "$root" >> "$tmp/failures"
    fi

    # A worker that did not produce a result cannot make a link pass.
    awk -F '\t' 'FILENAME == ARGV[1] { seen[$2] = 1; next }
      !($0 in seen) { print "not checked\t" $0 }' "$tmp/codes" "$tmp/check" > "$tmp/missing"
    cat "$tmp/missing" >> "$tmp/codes"

    if [ -n "$since" ]; then
      echo "Checked ${n} download URLs that are new since ${since} (${nold} unchanged, not requested)."
    else
      echo "Checked ${n} download URLs from scripts/, docs/ code blocks and assets/data-sources.tsv."
    fi
  elif [ ! -s "$tmp/list" ]; then
    printf 'no URL found\t%s\t-\n' "$root" >> "$tmp/failures"
  elif [ -n "$since" ]; then
    echo "No new or changed download URL since ${since} (${nold} unchanged, not requested)."
  else
    printf 'no URL to check\t%s\t-\n' "$root" >> "$tmp/failures"
  fi

  if ! sort -t$'\t' -k2 "$tmp/codes" > "$tmp/results"; then
    echo "ERROR: could not sort results" >&2
    return 1
  fi
  while IFS=$'\t' read -r code url; do
    case "$code" in
      200|206) ngood=$((ngood + 1)) ;;
      *)
        loc=$(CHECK_URL="$url" awk -F'\t' '$1 == ENVIRON["CHECK_URL"] { print $2; exit }' "$tmp/list")
        expires=$(OUTAGE_URL="$url" awk -F '\t' -v code="$code" '
          $2 == code && $3 == ENVIRON["OUTAGE_URL"] { print $1; exit }
        ' "$tmp/active")
        if [ -n "$expires" ]; then
          noutages=$((noutages + 1))
          printf -- '- HTTP %s %s (%s), expires %s UTC\n' "$code" "$url" "$loc" "$expires" >> "$tmp/outages"
        else
          nbad=$((nbad + 1))
          if [ "$code" = 000 ]; then code="no answer"; fi
          printf '%s\t%s\t%s\n' "$code" "$url" "$loc" >> "$tmp/failures"
        fi
        ;;
    esac
  done < "$tmp/results"
  if [ -s "$tmp/failures" ]; then
    printf '\n| HTTP or check failure | URL or input | Where |\n|---|---|---|\n'
    while IFS=$'\t' read -r code url loc; do
      printf '| %s | %s | %s |\n' "$code" "$url" "$loc"
    done < "$tmp/failures"
  fi
  if [ "$nbad" -gt 0 ]; then
    printf '\n%s of %s failed.\n' "$nbad" "$n"
  fi
  if [ "$n" -gt 0 ]; then
    printf '\n%s of %s answered successfully.\n' "$ngood" "$n"
  fi
  if [ "$noutages" -gt 0 ]; then
    printf '\nTemporary upstream outages\n\n'
    cat "$tmp/outages"
  fi
  # Report successful probes that still have active outage entries.
  awk -F '\t' '
    FILENAME == ARGV[1] { active[$3] = 1; next }
    ($1 == 200 || $1 == 206) && ($2 in active) {
      printf "- HTTP %s %s. Exception no longer needed, remove it.\n", $1, $2
    }
  ' "$tmp/active" "$tmp/results" > "$tmp/recovered"
  if [ -s "$tmp/recovered" ]; then
    printf '\nRecovered upstream URLs\n\n'
    cat "$tmp/recovered"
  fi
  report_skips "$tmp/skip" "$nskip"
  [ ! -s "$tmp/failures" ]
)

# outage OUTPUT_FILE MATCHES_FILE: print a SELF-TEST FAIL line for each URL that answered 5xx on
# every try, naming its host, and return 1 when there is one. The controls ask
# github.com, so its outage fails the self-test with a reason, never a pass.
outage() {
  local code url host n=0
  grep_checked 'could not check smoke-test output' -E '^\| 5[0-9]{2} \|' "$1" > "$2" \
    || [ "$?" -eq 1 ] || return 1
  while IFS='|' read -r _ code url _; do
    code=${code// /} url=${url// /}
    [[ "$code" == 5[0-9][0-9] ]] || continue
    host=${url#*://}; host=${host%%/*}
    echo "SELF-TEST FAIL: ${host} answered ${code} to ${url} after its allowed attempts: that is an outage at ${host}, not a fault in this check. Rerun the job once ${host} answers again."
    n=$((n + 1))
  done < "$2"
  [ "$n" -eq 0 ]
}

self_test() {
  local rc fail=0 output grep_error='could not check smoke-test output'
  d=$(mktemp -d)
  trap 'rm -rf "$d"' EXIT
  # Smoke controls use a fixture list independent of the live exceptions.
  local LINKS_OUTAGES_FILE="$d/outages.tsv"
  export LINKS_OUTAGES_FILE
  output="$d/result"
  : > "$LINKS_OUTAGES_FILE"
  local good=https://github.com/GeiserX/OwnGenome
  local bad=https://github.com/GeiserX/OwnGenome/blob/main/no-such-file-link-check-control
  mkdir -p "${d}/scripts/ci" "${d}/docs"
  printf '%s\n' 'TESTREPO="OwnGenome"' \
    "TABLE_URL=\"${bad}/pinned-download\"" \
    "TABLE_CHECKSUMS_URL=\"${bad}/pinned-checksums\"" \
    'TABLE_SHA256="0123456789abcdef0123456789abcdef0123456789abcdef0123456789abcdef"' \
    > "${d}/versions.env"
  cat > "${d}/scripts/a.sh" <<EOF
#!/usr/bin/env bash
# ${bad}/in-a-comment
fetch "https://github.com/GeiserX/\${TESTREPO}" out
wget -O x "${bad}"
URL=\${URL:-https://github.com/GeiserX/OwnGenome/blob/main/README.md}
echo "https://ftp.example.invalid/x/\${UNKNOWN_VAR}.tgz"
EOF
  echo "wget ${bad}/in-scripts-ci" > "${d}/scripts/ci/tool.sh"
  # A dead URL with a part number and two dead URLs held in versions.env pins.
  mkdir -p "${d}/assets"
  {
    printf '# a table\nid\tinstallers\tsteps\tpath\tparts\turl\tcheck\tvalue\tbytes\tlicence\tinstalled\n'
    # shellcheck disable=SC2016  # the table holds variable names until collection
    printf 'x\tsetup\t1\tdownloads/x{part}\t7..7\t%s/in-the-table-{part}\tsha256\t%s\t\t\tx{part}.done\n' "$bad" '${TABLE_SHA256}'
    # shellcheck disable=SC2016  # check both variable spellings and both URL columns
    printf 'y\tsetup\t1\tdownloads/y\t\t%s\tsha256\t%s\t\t\ty.done\n' '${TABLE_URL}' '$TABLE_CHECKSUMS_URL'
  } > "${d}/assets/data-sources.tsv"
  cat > "${d}/docs/a.md" <<EOF
Prose link, not checked: ${bad}/in-prose

\`\`\`bash
curl -O https://192.0.2.1/unreachable.tgz
wget ${good}/blob/main/LICENSE
\`\`\`
EOF
  rc=0; "$BASH" "$0" "$d" > "$output" 2>&1 || rc=$?
  cat "$output"
  outage "$output" "$d/outage-rows" || fail=1
  [ "$rc" -ne 0 ] || { echo "SELF-TEST FAIL: a tree with a dead URL passed"; fail=1; }
  grep_checked "$grep_error" -F "| 404 | ${bad} | scripts/a.sh:4 |" "$output" >/dev/null || { echo "SELF-TEST FAIL: the 404 URL was not reported"; fail=1; }
  grep_checked "$grep_error" -F "| 404 | ${bad}/in-the-table-7 | assets/data-sources.tsv:3 |" "$output" >/dev/null || { echo "SELF-TEST FAIL: the dead URL of the sources table was not reported"; fail=1; }
  grep_checked "$grep_error" -F "| 404 | ${bad}/pinned-download | assets/data-sources.tsv:4 |" "$output" >/dev/null || { echo "SELF-TEST FAIL: the pinned download URL was not reported"; fail=1; }
  grep_checked "$grep_error" -F "| 404 | ${bad}/pinned-checksums | assets/data-sources.tsv:4 |" "$output" >/dev/null || { echo "SELF-TEST FAIL: the pinned checksum-list URL was not reported"; fail=1; }
  grep_checked "$grep_error" -F -e "| no answer | https://192.0.2.1/unreachable.tgz |" -e "| timed out | https://192.0.2.1/unreachable.tgz |" "$output" >/dev/null || { echo "SELF-TEST FAIL: a URL with no answer was not a failure"; fail=1; }
  grep_checked "$grep_error" -F 'Checked 8 download URLs' "$output" >/dev/null || { echo "SELF-TEST FAIL: expected 8 URLs from scripts, docs and the sources table"; fail=1; }
  grep_checked "$grep_error" -F '5 of 8 failed' "$output" >/dev/null || { echo "SELF-TEST FAIL: expected 5 of the 8 URLs to fail"; fail=1; }
  if grep_checked "$grep_error" -F 'TESTREPO' "$output" >/dev/null; then
    echo "SELF-TEST FAIL: \${TESTREPO} was not filled in from versions.env"; fail=1
  fi
  if grep_checked "$grep_error" -F -e 'in-a-comment' -e 'in-prose' -e 'in-scripts-ci' "$output" >/dev/null; then
    echo "SELF-TEST FAIL: a comment, prose or scripts/ci URL was checked"; fail=1
  fi
  grep_checked "$grep_error" -F 'UNKNOWN_VAR' "$output" >/dev/null || { echo "SELF-TEST FAIL: an unresolved URL was not listed as skipped"; fail=1; }

  # --since: only the URL a commit adds is requested, and a tree that adds
  # none passes.
  local g=${d}/since
  mkdir -p "${g}/scripts"
  echo "wget ${good}/blob/main/README.md" > "${g}/scripts/b.sh"
  git -C "$g" init -q
  git -C "$g" add scripts
  git -C "$g" -c user.name=link-check -c user.email=link-check@example.invalid commit -q -m base
  rc=0; "$BASH" "$0" --since HEAD "$g" > "$output" 2>&1 || rc=$?
  outage "$output" "$d/outage-rows" || fail=1
  if [ "$rc" -ne 0 ] || ! grep_checked "$grep_error" -F 'No new or changed download URL since HEAD (1 unchanged' "$output" >/dev/null; then
    cat "$output"; echo "SELF-TEST FAIL: --since with no new URL did not pass"; fail=1
  fi
  echo "wget ${bad}/added-by-the-change" >> "${g}/scripts/b.sh"
  rc=0; "$BASH" "$0" --since HEAD "$g" > "$output" 2>&1 || rc=$?
  cat "$output"
  outage "$output" "$d/outage-rows" || fail=1
  if [ "$rc" -eq 0 ] || ! grep_checked "$grep_error" -F "| 404 | ${bad}/added-by-the-change |" "$output" >/dev/null \
     || ! grep_checked "$grep_error" -F 'Checked 1 download URLs that are new since HEAD (1 unchanged' "$output" >/dev/null; then
    echo "SELF-TEST FAIL: --since did not request exactly the added URL"; fail=1
  fi

  # A versions.env line that is not NAME="value" fails: the URLs built from
  # it would otherwise go unfilled and be skipped.
  mkdir -p "${d}/strict/scripts"
  echo "wget ${good}/blob/main/README.md" > "${d}/strict/scripts/c.sh"
  # shellcheck disable=SC2016  # the ${...} is the text planted in the file
  echo 'TESTREPO="${OTHER}"' > "${d}/strict/versions.env"
  rc=0; "$BASH" "$0" "${d}/strict" > "$output" 2>&1 || rc=$?
  if [ "$rc" -eq 0 ] || ! grep_checked "$grep_error" -F 'versions.env:1: not a NAME="value" line' "$output" >/dev/null; then
    cat "$output"; echo "SELF-TEST FAIL: a versions.env line with an expansion was read"; fail=1
  fi

  # An empty tree is a failure.
  mkdir -p "${d}/empty"
  rc=0; "$BASH" "$0" "${d}/empty" > "$output" 2>&1 || rc=$?
  [ "$rc" -ne 0 ] || { echo "SELF-TEST FAIL: an empty tree passed"; fail=1; }

  if [ "$fail" -eq 0 ]; then
    echo "SELF-TEST OK: a 404 (in a script and in the sources table), no answer, an unreadable versions.env line and an empty tree fail; comments, prose and scripts/ci are left out; \${VAR} is filled from versions.env; --since requests only added URLs."
  fi
  return "$fail"
}

case "${1:-}" in
  --self-test) self_test ;;
  --list)
    root="${2:-$REPO_ROOT}"
    collect "$root" || { echo "ERROR: could not scan sources under $root" >&2; exit 1; }
    ;;
  --since) check_tree "${3:-$REPO_ROOT}" "${2:?--since needs a git ref}" ;;
  -h|--help) sed -n '2,30p' "$0" ;;
  *) check_tree "${1:-$REPO_ROOT}" ;;
esac
