#!/usr/bin/env bash
# run-all.sh typed at a shell prompt must not hang. It starts Nextflow in its
# own process group, in the background of the terminal. With its coloured
# display on, Nextflow changes the terminal's settings with stty, and the
# kernel stops a background process that does so: no task ever started. That
# also happens with the output in a file, under nohup or in a pipe, but never
# without a terminal, as in CI.
#
# Each case types a command at an interactive bash in a terminal of its own.
# The stand-in for Nextflow makes the same stty call when the display is on.
#   control         the stand-in in the background, display on -> it is
#                   stopped, so the cases below can fail
#   prompt          run-all.sh -> exit 0, the terminal's settings as before
#   colour-env      the same with NXF_ANSI_LOG=true -> the same
#   colour-true, colour-false, colour-bare, colour-last   with -ansi-log true,
#                   -ansi-log false, or no value, before another option and as
#                   the last one -> the same, and Nextflow gets the option once
#                   (it refuses it twice) and the other options as given
#   replay          the command colour-true recorded, which og recheck --rerun
#                   replays -> the same
#   to-file, nohup, tee   the output in a file, nohup in the background, and a
#                   pipe into tee -> the same
#   ctrl-c          Ctrl-C while Nextflow runs -> exit 130, Nextflow gone, the
#                   settings as before
#
#   bash tests/test_run_all_terminal.sh [CHECKOUT]
#       No Docker, no Nextflow, no og. script(1) gives the terminal: without
#       it, or without a free terminal, the test fails. CHECKOUT defaults to
#       this one.
set -euo pipefail

FROM=$(cd "${1:-$(dirname "$0")/..}" && pwd)
WORK=$(mktemp -d)  # stays in TMPDIR after the test (under 10 MB)
FAILS=0
CO="${WORK}/checkout" BIN="${WORK}/bin" G="${WORK}/genome"
mkdir -p "${CO}/scripts/lib" "${CO}/bin" "$BIN" "${G}/reference"
cp "${FROM}/scripts/run-all.sh" "${FROM}/scripts/cyrius-constraints.txt" "${CO}/scripts/"
cp "${FROM}"/scripts/lib/* "${CO}/scripts/lib/"
cp "${FROM}/versions.env" "$CO/"
ln -s "${FROM}/assets" "${CO}/assets"
: > "${CO}/bin/write_manifest.sh"
: > "${G}/reference/GRCh38_no_alt_analysis_set.fasta"
# The publisher's stand-in: progress copies the status beside the results.
# shellcheck disable=SC2016  # its own arguments
echo 'if [ "$1" = progress ]; then cat "$4" > "$2/logs/run_status.tsv"; fi' > "${CO}/scripts/publish-run.sh"
for f in 24-html-report generate-report ownhealth-facts; do : > "${CO}/scripts/${f}.sh"; done
printf '#!/bin/sh\nexit 0\n' > "${BIN}/docker"
cp "${FROM}/scripts/ci/fake-docker/java" "$BIN/"
# Nextflow sets up the display, even with its output in a file, unless -ansi-log or else NXF_ANSI_LOG says no.
cat > "${BIN}/nextflow" <<'SH'
#!/usr/bin/env bash
[ "${1:-}" != -version ] || { echo "nextflow version ${NXF_VER:-}"; exit 0; }
case " $* " in *" -ansi-log "*" -ansi-log "*) echo "Can only specify option -ansi-log once."; exit 1 ;; esac
display=${NXF_ANSI_LOG:-true}
case " $* " in *" -ansi-log false "*) display=false ;; *" -ansi-log "*) display=true ;; esac
if [ "$display" = true ]; then sh -c 'stty -icanon min 1 -icrnl -inlcr < /dev/tty'; fi
printf 'process\tsucceeded\tcached\tfailed\tignored\tunfinished\nROH\t1\t0\t0\t0\t0\n' > process_status.tsv
printf '%s\n' "$*" > args
echo $$ > running
exec sleep "${NF_WAIT:-1}"
SH
chmod +x "${BIN}/docker" "${BIN}/nextflow"


# util-linux's script takes a command line, macOS's the words.
if [[ "$(script --version 2>/dev/null)" == *util-linux* ]]; then SCRIPT_ARGS=(-q -c "exec '$BASH' --norc --noprofile -i" /dev/null)
else SCRIPT_ARGS=(-q /dev/null "$BASH" --norc --noprofile -i); fi

# A test started with "&" or under nohup ignores Ctrl-C or a closed terminal, and so would all it starts (GNU env undoes it).
RESET=()
if env --default-signal true 2>/dev/null; then RESET=(--default-signal); fi

check() {  # check CASE WHAT COMMAND...
  local name=$1 what=$2
  shift 2
  if "$@"; then echo "PASS ${name}: ${what}"
  else FAILS=$((FAILS + 1)); echo "FAIL ${name}: ${what}"; tail -n 5 "$OUT" | sed 's/^/  | /'; echo; fi
}
# typed CASE COMMAND [FILE]: type COMMAND at an interactive bash in a terminal of its own, press Ctrl-C once FILE
# exists, and close the terminal at the next prompt or after 20 s. Bash adds a line to ./prompts before each prompt:
# the exit status and a checksum of the settings (without pendin, macOS's mark of unread input).
# shellcheck disable=SC2016  # the shell at the prompt expands it
PROMPT='echo "$? $(stty -a | sed "s/-*pendin//" | cksum | tr " " :)" >> "$PROMPTS"'
prompts() { wc -l 2>/dev/null < "${D}/prompts" || echo 0; }
typed() {
  OUT="${WORK}/$1.out" D="${WORK}/$1"
  local command=$2 press=${3:-} terminal end=$((SECONDS + 20))
  mkdir -p "$D"
  mkfifo "${D}/keys"  # read through a pipe: macOS's script refuses a fifo
  exec 3<> "${D}/keys"
  set -m  # else the terminal and all in it ignore Ctrl-C
  cat "${D}/keys" 3>&- | (cd "$D" && exec env ${RESET[@]+"${RESET[@]}"} -i PATH="${BIN}:${PATH}" HOME="$WORK" TMPDIR="$WORK" TERM=xterm GENOME_DIR="$G" SHELL="$BASH" \
    SKIP_VALIDATION=true INPUT=vcf TOOLS=roh EH_CATALOG="${WORK}/no-catalog" PROMPTS="${D}/prompts" PROMPT_COMMAND="$PROMPT" \
    script "${SCRIPT_ARGS[@]}") 3>&- > "$OUT" 2>&1 &
  terminal=$!
  set +m
  while [ "$SECONDS" -lt "$end" ] && [ "$(prompts)" -lt 2 ]; do
    if [ -n "$command" ] && [ "$(prompts)" -eq 1 ]; then printf '%s\n' "$command" >&3; command=""; fi
    if [ -n "$press" ] && [ -e "$press" ]; then printf '\003' >&3; press=""; fi
    kill -0 "$terminal" 2>/dev/null || break
    sleep 0.1
  done
  # A stopped or running command goes with its terminal.
  kill -KILL "$terminal" 2>/dev/null || true
  exec 3>&-  # ends cat
  wait "$terminal" 2>/dev/null || true
}
# run_all CASE BEFORE AFTER: "BEFORE run-all.sh AFTER" on a sample named CASE
run_all() {
  local name=$1 press=()
  S="${G}/${name}"
  mkdir -p "${S}/vcf"
  printf 'placeholder\n' | tee "${S}/vcf/${name}.vcf.gz" > "${S}/vcf/${name}.vcf.gz.tbi"
  [ "$name" != ctrl-c ] || press=("${S}/nextflow/running")
  typed "$name" "$2 '$BASH' '${CO}/scripts/run-all.sh' ${name} female $3" ${press[@]+"${press[@]}"}
}
ended() { [ "$(awk 'NR == 2 {print $1}' "${D}/prompts" 2>/dev/null)" = "$1" ]; }
same_settings() { [ "$(awk 'NF == 2 {print $2}' "${D}/prompts" 2>/dev/null | uniq -c | awk '{print $1}')" = 2 ]; }
nextflow_gone() { [ -s "${S}/nextflow/running" ] && ! kill -0 "$(cat "${S}/nextflow/running")" 2>/dev/null; }

# shellcheck disable=SC2016  # the shell at the prompt expands it
typed control 'nextflow run & sleep 2; ps -o stat= -p $! > state'
check control "the stand-in is stopped in the background" grep -q '^T' "${D}/state"
while IFS='@' read -r name before after; do
  run_all "$name" "$before" "$after"
  check "$name" "exit 0 within 20 s" ended 0
  check "$name" "the terminal's settings are as before" same_settings
done <<'CASES'
prompt@@
colour-env@NXF_ANSI_LOG=true@
colour-true@@-ansi-log true
colour-false@@-ansi-log false
colour-bare@@-ansi-log --sex_check warn
colour-last@@--sex_check warn -ansi-log
to-file@@> log 2>&1
nohup@nohup@> log 2>&1 & wait $!
tee@set -o pipefail;@2>&1 | tee log
CASES
check colour-true "a line says the display is off" grep -q "live display off" "${WORK}/colour-true.out"
for name in colour-bare colour-last; do
  check "$name" "the other option reached Nextflow" grep -q -- '--sex_check warn' "${G}/${name}/nextflow/args"
done
recorded=$(awk -F'\t' '$2 == "command" {print $3}' "${G}/colour-true/logs/run_status.tsv")
typed replay "$recorded"
check replay "the recorded command holds the option" grep -q -- '-ansi-log true' <<< "$recorded"
check replay "exit 0 within 20 s" ended 0
run_all ctrl-c NF_WAIT=60 ""
check ctrl-c "exit 130" ended 130
check ctrl-c "Nextflow is gone" nextflow_gone
check ctrl-c "the terminal's settings are as before" same_settings

[ "$FAILS" -eq 0 ] || { echo "${FAILS} check(s) failed"; exit 1; }
echo "run-all.sh runs from a shell prompt."
