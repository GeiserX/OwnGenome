#!/usr/bin/env bash
# The outer run's docker flags reach pgsc_calc's own containers.
#
# PRS (modules/local/prs/main.nf) runs pgsc_calc, a Nextflow pipeline of its
# own, with a config it writes, images.config. Its docker.runOptions line
# must start with -u UID:GID and --network none (and the sex folder's mount),
# then carry the outer run's docker.runOptions and the PRS process's
# containerOptions, less their user and network flags.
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
# with the bash steps' run_in; and the block hands it on with no word of
# that user left. The old --user root:root must fail the first check.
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
  (cd "$d" && PATH="${REPO}/bin:$PATH" OUTER_DOCKER=$1 MOUNT=$2 bash -euo pipefail "${WORK}/block.sh" > /dev/null) || { echo "the block failed"; return; }
  grep '^docker\.runOptions' "${d}/images.config" || echo "no docker.runOptions line"
}

FIXED="-u $(id -u):$(id -g) --network none"
# expect DESCRIPTION OUTER MOUNT WANT
expect() {
  local got
  got=$(line "$2" "$3")
  if [ "$got" = "docker.runOptions = '$4'" ]; then
    echo "ok:   $1"
  else
    echo "FAIL: $1"
    echo "      outer: $2"
    echo "      got:   ${got}"
    echo "      want:  docker.runOptions = '$4'"
    FAILS=$((FAILS + 1))
  fi
}

expect "no outer flags: the line of before" "" "" "$FIXED"
expect "a config's --user root:root and --network none are dropped" \
  "--user root:root --network none" "" "$FIXED"
expect "a low-priority runOptions reaches pgsc_calc after -u and --network none" \
  "--user root:root --cpu-shares 256" "" "${FIXED} --cpu-shares 256"
expect "every user and network form is dropped, the rest kept in order" \
  "-u 0:0 --cpu-shares 256 --user=1:1 --net host -u0 --network=bridge --memory-swappiness 0 --network none --label a=b" "" \
  "${FIXED} --cpu-shares 256 --memory-swappiness 0 --label a=b"
expect "the sex folder's mount stays before the outer flags" \
  "--cpu-shares 256" ' -v "/w/sex:/w/sex:ro"' "${FIXED}"' -v "/w/sex:/w/sex:ro" --cpu-shares 256'
expect "a glob in an option value is passed through without expansion" \
  "--label name=* --cpu-shares 256" "" "${FIXED} --label name=* --cpu-shares 256"
expect "grouped and shell-quoted user flags are removed" \
  '-iu0:0 --us"er"=0:0 --label a=b' "" "${FIXED}"' -i --label a=b'
expect "removing a grouped user flag preserves the spelling of the other flags" \
  '-"i"u0:0 "-tiu"0:0 --la"bel" a=b' "" "${FIXED} -\"i\" \"-ti\" --la\"bel\" a=b"
expect "a flag-like label value is kept whole" \
  '--label -update=kept --user 0:0' "" "${FIXED} --label -update=kept"
if "${REPO}/bin/docker_run_options" filter --not-a-docker-option > "${WORK}/unknown.out" 2> "${WORK}/unknown.err" ||
   ! grep -q -- '--not-a-docker-option' "${WORK}/unknown.err"; then
  echo "FAIL: unknown Docker option was not diagnosed"
  FAILS=$((FAILS + 1))
fi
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
# A user flag whose value holds spaces is dropped whole, not word by word.
# shellcheck disable=SC2016  # the options' own text, expanded by the task
expect "a config's -u \$(id -u):\$(id -g), the common form, is dropped whole" \
  '-u $(id -u):$(id -g) -e HOME=/tmp' "" "${FIXED} -e HOME=/tmp"
# shellcheck disable=SC2016
expect "--user=\$(...), a quoted --user value and a backquoted -u value are dropped whole" \
  '--user=$(id -u):$(id -g) --cpu-shares 256 --user "$(id -u):$(id -g)" -u `id -u`:`id -g` --label a=b' "" \
  "${FIXED} --cpu-shares 256 --label a=b"
# shellcheck disable=SC2016
expect "the space-free -u \${UID}:\${GROUPS} passes clean" \
  '-u ${UID}:${GROUPS} -e HOME=/tmp' "" "${FIXED} -e HOME=/tmp"
expect "--userns is not a user flag and is kept" \
  "--userns host --cpu-shares 256" "" "${FIXED} --userns host --cpu-shares 256"
expect "an escaped quote in a user value is consumed with the whole value" \
  '-u "a\"b" --label c' "" "${FIXED} --label c"

expect "a user-like flag in quoted label text is preserved" \
  '--label "note=starts -u 42 ends" --user real' "" "${FIXED} --label \"note=starts -u 42 ends\""
# shellcheck disable=SC2016  # the substitutions are option text
expect "a user-like flag inside nested substitutions is preserved" \
  '--label "note=$(printf "%s -u 42 ends" "$(id -u)")" --user real' "" \
  "${FIXED} --label \"note=\$(printf \"%s -u 42 ends\" \"\$(id -u)\")\""
long_user=$(printf '%04096d' 1)
expect "a 4096-character user value is dropped whole" \
  "--user=${long_user} --label a=b" "" "${FIXED} --label a=b"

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

# Controls: the profile of before, and the user flag dropped, are refused.
for bad in "--user root:root" "-e HOME=/tmp"; do
  if runs_as_caller "$bad"; then
    echo "FAIL: control: '${bad}' was read as running as the caller"
    FAILS=$((FAILS + 1))
  else
    echo "ok:   control: '${bad}' is refused"
  fi
done
# Through the block, pgsc_calc gets the profile's other flags and none of its user.
expect "the docker profile's own runOptions: its user is dropped, the rest kept" "$OPTS" "" "${FIXED} -e HOME=/tmp"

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
