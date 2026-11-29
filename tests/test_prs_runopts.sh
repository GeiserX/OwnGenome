#!/usr/bin/env bash
# The outer run's docker flags reach pgsc_calc's own containers.
#
# PRS (modules/local/prs/main.nf) runs pgsc_calc, a Nextflow pipeline of its
# own, with a config it writes, images.config. Its docker.runOptions line
# starts with --network none and the sex folder's mount. It carries options
# from the outer run and PRS process with inherited network flags removed,
# then appends --user UID:GID for the caller.
#
#   bash tests/test_prs_runopts.sh [MODULE]
#       No Docker, no Nextflow (guard.yml runs it on every pull request).
#       Runs the task script's "outer docker flags" block, with Groovy's
#       escapes undone, on several outer values and reads the line back from
#       the images.config it wrote. MODULE defaults to the PRS module.
#       Without the block (the module before it existed) the test fails.
#
# The new task block runs the same Docker option scanner as the CI wrapper
# check. The PRS E2E case also verifies the flags the container receives.
#
# It also checks the docker profile itself (nextflow.config), whose
# docker.runOptions every task gets: expanded by bash, as a task's
# .command.run expands it, its user is the caller's $(id -u):$(id -g), as
# with the bash steps' run_in. The old --user root:root fails the first check.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
MODULE=${1:-${REPO}/modules/local/prs/main.nf}
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
FAILS=0

# The block between the markers, as bash sees it: Groovy turns \\ into \ and
# \$ into $; any other escape in the block is refused, so it cannot be misread.
# shellcheck disable=SC2016  # the dollar signs are awk's and the block's
if ! awk '
  { text = text $0 "\n" }
  END {
    begin = "# >>> outer docker flags"; end = "# <<< outer docker flags"
    b = index(text, begin)
    if (!b) { print "no '\''" begin "'\'' ... '\''" end "'\'' block in " FILENAME > "/dev/stderr"; exit 1 }
    rest = substr(text, b + length(begin))
    e = index(rest, end)
    if (!e) { print "no '\''" begin "'\'' ... '\''" end "'\'' block in " FILENAME > "/dev/stderr"; exit 1 }
    block = substr(rest, 1, e - 1)
    nl = index(block, "\n")
    block = nl ? substr(block, nl + 1) : ""
    out = ""
    for (i = 1; i <= length(block); i++) {
      c = substr(block, i, 1)
      if (c == "\\") {
        nxt = substr(block, i + 1, 1)
        if (nxt != "\\" && nxt != "$") { print "unexpected Groovy escape \\" nxt " in the block" > "/dev/stderr"; exit 1 }
        out = out nxt; i++
      } else out = out c
    }
    print out
  }' "$MODULE" > "${WORK}/block.sh"
then
  echo "FAIL: the outer docker flags block of ${MODULE} could not be read"
  exit 1
fi

# line OUTER MOUNT: the docker.runOptions line the task block writes.
line() {
  local d
  d=$(mktemp -d "${WORK}/case.XXXXXX")
  printf 'process {\n}\n' > "${d}/images.config"
  (cd "$d" && DOCKER_OPTIONS_FILTER="${REPO}/bin/docker_run_options" OUTER_DOCKER=$1 MOUNT=$2 bash -euo pipefail "${WORK}/block.sh" > /dev/null) || { echo "the block failed"; return; }
  grep '^docker\.runOptions' "${d}/images.config" || echo "no docker.runOptions line"
}

FIXED="--network none"
CALLER="--user $(id -u):$(id -g)"
# expect DESCRIPTION OUTER MOUNT WANT
expect() {
  local got
  got=$(line "$2" "$3")
  if [ "$got" = "docker.runOptions = '$4 $CALLER'" ]; then
    echo "ok:   $1"
  else
    echo "FAIL: $1"
    echo "      outer: $2"
    echo "      got:   ${got}"
    echo "      want:  docker.runOptions = '$4 $CALLER'"
    FAILS=$((FAILS + 1))
  fi
}

expect "no outer flags: network none and the caller" "" "" "$FIXED"
expect "an inherited user flag is kept and a duplicate network is removed" \
  "--user root:root --network none" "" "$FIXED --user root:root"
expect "low CPU shares reach pgsc_calc" \
  "--user root:root --cpu-shares 256" "" "${FIXED} --user root:root --cpu-shares 256"
expect "only network flags are dropped" \
  "-u 0:0 --cpu-shares 256 --user=1:1 --net host -u0 --network=bridge --memory-swappiness 0 --network none --label a=b" "" \
  "${FIXED} -u 0:0 --cpu-shares 256 --user=1:1 -u0 --memory-swappiness 0 --label a=b"
expect "the sex folder's mount stays before the outer flags" \
  "--cpu-shares 256" ' -v "/w/sex:/w/sex:ro"' "${FIXED}"' -v "/w/sex:/w/sex:ro" --cpu-shares 256'
expect "a glob in an option value is passed through without expansion" \
  "--label name=* --cpu-shares 256" "" "${FIXED} --label name=* --cpu-shares 256"
expect "grouped and shell-quoted user flags keep their original spelling" \
  '-itu23:42 --us"er"=0:0 --label a=b' "" "${FIXED}"' -itu23:42 --us"er"=0:0 --label a=b'
expect "quoted letters in a grouped flag keep their spelling" \
  '-"i"u0:0 "-tiu"0:0 --la"bel" a=b' "" "${FIXED}"' -"i"u0:0 "-tiu"0:0 --la"bel" a=b'
expect "a flag-like label value is kept whole" \
  '--label -update=kept --user 0:0' "" "${FIXED} --label -update=kept --user 0:0"
expect "an unknown Docker flag passes through" \
  "--not-a-docker-option --net=host" "" "$FIXED --not-a-docker-option"
# A quote and a backslash, escaped for the single-quoted config string.
expect "a quote and a backslash are escaped for the config" \
  "--label 'a=b c' --env X=a\\b" "" "${FIXED} --label \\'a=b c\\' --env X=a\\\\b"
read -r ansi_label <<'OPTIONS'
--label $'note=he said "yes and it\'s ok'
OPTIONS
read -r ansi_config <<'OPTIONS'
--label $\'note=he said "yes and it\\\'s ok\'
OPTIONS
expect "an ANSI-C quoted label keeps its quotes and escape in the config" \
  "$ansi_label" "" "$FIXED $ansi_config"
expect "Docker's API socket alias keeps its explicit false value" \
  "--use-api-socket=false" "" "$FIXED --use-api-socket=false"
# shellcheck disable=SC2016  # the options expand in the nested Docker wrapper
users='-u $(id -u):$(id -g) --user "$(id -u):$(id -g)" -u `id -u`:`id -g`'
expect "user values with substitutions keep their spelling" \
  "$users --cpu-shares 256" "" "$FIXED $users --cpu-shares 256"
# shellcheck disable=SC2016
expect "the caller placeholder is forwarded for the nested wrapper to expand" \
  '-u ${UID}:${GROUPS} -e HOME=/tmp' "" "$FIXED "'-u ${UID}:${GROUPS} -e HOME=/tmp'
expect "--userns is kept" \
  "--userns host --cpu-shares 256" "" "${FIXED} --userns host --cpu-shares 256"
expect "an escaped quote in a user value is escaped for the config" \
  '-u "a\"b" --label c' "" "$FIXED "'-u "a\\"b" --label c'

expect "a user-like flag in quoted label text is preserved" \
  '--label "note=starts -u 42 ends" --user real' "" "$FIXED "'--label "note=starts -u 42 ends" --user real'
# shellcheck disable=SC2016  # the substitutions are option text
nested='--label "note=$(printf "%s -u 42 ends" "$(id -u)")" --user real'
expect "a user-like flag inside nested substitutions is preserved" "$nested" "" "$FIXED $nested"
long_user=$(printf '%04096d' 1)
expect "a 4096-character user value is forwarded whole" \
  "--user=${long_user} --label a=b" "" "$FIXED --user=${long_user} --label a=b"

process_values='--env-file <(printf %s KEY=VALUE) --label log=>(cat <(printf %s log))'
expect "nested process substitutions without a network flag pass through" \
  "$process_values --cpu-shares 256" "" "$FIXED $process_values --cpu-shares 256"
expect "an equals-form substitution and a quoted literal stay intact" \
  '--env-file=<(printf %s KEY=VALUE) --label "note=<(literal text)"' "" \
  "$FIXED "'--env-file=<(printf %s KEY=VALUE) --label "note=<(literal text)"'
# shellcheck disable=SC2016  # command substitutions are source, not test code
dynamic_network='--net$(printf work)=host'
expect "a flag produced by expansion is outside the literal network filter" \
  "$dynamic_network" "" "$FIXED $dynamic_network"

case_value='--env-file <(case env in env) printf "%s\n" KEY=VALUE;; esac)'
expect "a case statement stays intact without a network-shaped word" \
  "$case_value -it --cpu-shares 256" "" "$FIXED ${case_value//\\/\\\\} -it --cpu-shares 256"

# shellcheck disable=SC2016  # quote the value before presenting it to the filter
command_value='--label "note=$(printf %s --network=inside)"'
expect "only literal top-level network words are removed" \
  "$command_value --network host --net=host --network=none \"--network=host\" -it --cpu-shares 256" "" \
  "$FIXED $command_value -it --cpu-shares 256"

if [ "$("${REPO}/bin/docker_run_options" filter $'  -it\t--cpu-shares 256  ')" = $'  -it\t--cpu-shares 256  ' ]; then
  echo "ok:   unfiltered words and their separators are byte-identical"
else
  echo "FAIL: the filter changed unfiltered words or their separators"
  FAILS=$((FAILS + 1))
fi

expect_filter() {
  printf '%s' "$3" > "${WORK}/want"
  if "${REPO}/bin/docker_run_options" filter "$2" > "${WORK}/got" && cmp -s "${WORK}/want" "${WORK}/got"; then
    echo "ok:   $1"
  else
    echo "FAIL: $1"
    FAILS=$((FAILS + 1))
  fi
}
expect_ambiguous() {
  local status=0
  "${REPO}/bin/docker_run_options" filter "$2" > "${WORK}/out" 2> "${WORK}/err" || status=$?
  if [ "$status" -eq 2 ] && [ ! -s "${WORK}/out" ] &&
     grep -Fxq "ERROR: Cannot locate $3 alongside an unquoted substitution. Move network settings out of docker.runOptions or quote the substitution." "${WORK}/err" &&
     [ "$(wc -l < "${WORK}/err")" -eq 1 ]; then
    echo "ok:   $1"
  else
    echo "FAIL: $1"
    FAILS=$((FAILS + 1))
  fi
}

unclosed='--label "--network=host'
expect_filter "an unfinished quoted label is preserved whole" "$unclosed" "$unclosed"
unclosed='--network="host -it --cpu-shares 256'
expect_filter "an unfinished quoted network word is preserved whole" "$unclosed" "$unclosed"
unclosed='--net=host --env-file <(printf %s x) --label "unfinished'
expect_filter "unbalanced quotes win over removal and ambiguity" "$unclosed" "$unclosed"
expect_filter "two-word removal preserves the preceding tab run" \
  $'-it\t \t--network \t host  \t --cpu-shares 256  ' $'-it\t \t--cpu-shares 256  '
expect_filter "removal at EOF takes the preceding separator" \
  $'-it\t \t--net=host' '-it'
expect_filter "an all-flag input retains its leading separator" \
  $' \t--net=host\t  ' $' \t'
expect_filter "adjacent removals preserve only the surviving separator runs" \
  $' \t-it\t --net=host  \t--network none\t\t--cpu-shares 256 \t' $' \t-it\t --cpu-shares 256 \t'
expect_filter "an escaped newline outside the removed span survives" \
  $'-it  \\\n \t--net=host' $'-it  \\\n'
expect_filter "a network-like prefix that does not match stays in place" \
  '--network-alias host --netstat yes --net=host' '--network-alias host --netstat yes'
expect_filter "an escaped substitution marker is ordinary word text" \
  '--label literal=\` --network=host -it' '--label literal=\` -it'
expect_ambiguous "a case process substitution and separate network flag are ambiguous" \
  "$case_value --net=host -it" --net
expect_ambiguous "the network-shaped word inside a process substitution is ambiguous" \
  '--env-file <(printf %s --network=inside)' --network
expect_ambiguous "a flag next to the command-substitution closing delimiter is ambiguous" \
  '--label note=$(printf %s --network)' --network
expect_ambiguous "output substitution with a quoted network word is ambiguous" \
  '--label log=>(cat) "--network=host"' --network
expect_ambiguous "backtick substitution with a two-word network flag is ambiguous" \
  '--label note=`printf a` --net host' --net
expect_ambiguous "runtime-generated flag beside a literal network word is ambiguous" \
  "$dynamic_network --network=none" --network

status=0
# shellcheck disable=SC2016  # caller placeholders are literal in the wrapper
"${REPO}/bin/docker_run_options" user 'docker run --user ${UID}:${GROUPS} alpine\' \
  > "${WORK}/guard.out" 2> "${WORK}/guard.err" || status=$?
if [ "$status" -eq 2 ] && [ ! -s "${WORK}/guard.out" ] &&
   grep -Fxq 'ERROR: trailing escape in Docker options' "${WORK}/guard.err"; then
  echo "ok:   the user guard rejects a trailing backslash"
else
  echo "FAIL: the user guard accepts a trailing backslash"
  FAILS=$((FAILS + 1))
fi

# --- The docker profile: every task runs as the caller ---------------------------
# runs_as_caller OPTIONS: OPTIONS, split and expanded by bash as a task's
# .command.run does, give the container the caller's ids. The last -u or
# --user wins, as in `docker run`.
runs_as_caller() {
  local user='' a
  local -a w=()
  eval "w=($1)"
  set -- ${w[@]+"${w[@]}"}
  while [ $# -gt 0 ]; do
    a=$1; shift
    case "$a" in
      -u|--user) user=${1-}; [ $# -eq 0 ] || shift ;;
      -u?*) user=${a#-u} ;;
      --user=*) user=${a#--user=} ;;
    esac
  done
  [ "$user" = "$(id -u):$(id -g)" ]
}
# The docker profile's runOptions, the one docker.runOptions line of nextflow.config.
OPTS=$(sed -n "s/^ *docker\.runOptions *= *'\(.*\)'\$/\1/p" "${REPO}/nextflow.config")
if [ "$(printf '%s\n' "$OPTS" | grep -c .)" -ne 1 ]; then
  echo "FAIL: want one docker.runOptions line in nextflow.config, got: ${OPTS:-none}"
  FAILS=$((FAILS + 1))
elif runs_as_caller "$OPTS"; then
  echo "ok:   the docker profile runs every task as the caller ($(id -u):$(id -g)): ${OPTS}"
else
  echo "FAIL: the docker profile does not run tasks as the caller ($(id -u):$(id -g)): ${OPTS}"
  FAILS=$((FAILS + 1))
fi
# Apply the stub job's override after the profile, as Nextflow's -c does.
STUB_OPTS=$(sed -n "s/^ *docker\.runOptions *= *'\(.*\)'\$/\1/p" "${REPO}/.github/workflows/nextflow.yml")
if runs_as_caller "${STUB_OPTS:-$OPTS}"; then
  echo "ok:   the Docker stub job uses the caller's UID and GID"
else
  echo "FAIL: the Docker stub job overrides the caller's UID and GID: ${STUB_OPTS}"
  FAILS=$((FAILS + 1))
fi

# Controls: a root user and a missing user are refused.
for bad in "--user root:root" "-e HOME=/tmp"; do
  if runs_as_caller "$bad"; then
    echo "FAIL: control: '${bad}' was read as running as the caller"
    FAILS=$((FAILS + 1))
  else
    echo "ok:   control: '${bad}' is refused"
  fi
done
expect "the docker profile's own flags reach the nested wrapper" "$OPTS" "" "$FIXED $OPTS"

# Run the workflow's exact assertion against wrappers with later overrides.
awk '
  /^      - name: Check the stub containers/ {found=1; next}
  found && /^        run: \|/ {body=1; next}
  body && /^[[:space:]]*$/ {exit}
  body {print substr($0,11)}
' "${REPO}/.github/workflows/nextflow.yml" > "${WORK}/stub-check.sh"
test -s "${WORK}/stub-check.sh"
cd "${REPO}"
RUNNER_TEMP="${WORK}/runner"
export RUNNER_TEMP
mkdir -p "${RUNNER_TEMP}/test-work"
# shellcheck disable=SC2016  # the wrapper expands these variables
caller='-u ${UID}:${GROUPS}'
wrapper() {
  printf '### name: "WORKFLOW:%s (test)"\n  docker run %s --network none ubuntu:24.04 /bin/bash -c "true"\n' \
    "$1" "$2" > "${RUNNER_TEMP}/test-work/$1/.command.run"
}
mkdir -p "${RUNNER_TEMP}/test-work/"{MOSDEPTH,MITO_VARIANTS}
wrapper MOSDEPTH "$caller"
wrapper MITO_VARIANTS "$caller --user 0:0"
if bash "${WORK}/stub-check.sh" > "${WORK}/stub.log"; then echo "ok:   caller and root wrappers pass"
else cat "${WORK}/stub.log"; FAILS=$((FAILS + 1)); fi
# shellcheck disable=SC2016  # these wrappers pass literal dollar signs to Docker
for opts in '-iu23:42' '--us"er"=23:42' '--user root' '--user 23:42' '--user=23:42' '-u23:42' '-u=23:42' \
  '--user \${UID}:\${GROUPS}' "--user '\${UID}:\${GROUPS}'"; do
  wrapper MOSDEPTH "$caller $opts"
  if bash "${WORK}/stub-check.sh" > "${WORK}/stub.log"; then
    echo "FAIL: wrapper accepts later user option $opts"
    FAILS=$((FAILS + 1))
  else
    echo "ok:   wrapper refuses later user option $opts"
  fi
done
wrapper MOSDEPTH "$caller"
wrapper MITO_VARIANTS "$caller --user 0:0 --user=23:42"
if bash "${WORK}/stub-check.sh" > "${WORK}/stub.log"; then
  echo "FAIL: wrapper accepts a later override of the root exception"
  FAILS=$((FAILS + 1))
else
  echo "ok:   wrapper refuses an override of the root exception"
fi

echo "${FAILS} failure(s)"
[ "$FAILS" -eq 0 ]
