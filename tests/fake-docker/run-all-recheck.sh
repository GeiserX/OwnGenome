#!/usr/bin/env bash
# og recheck --rerun (through bin/og) replays the last run-all.sh command exactly:
#   1. run-all.sh writes 'meta command' (the switches it reads that are set,
#      then its arguments, shell-quoted) and 'meta switches' into
#      logs/run_status.tsv;
#   2. with nothing newer here, --rerun says so, exits 0 and starts no
#      nextflow (run-all.sh would only repeat the whole run);
#   3. with a newer ClinVar file installed, --rerun, from a shell that sets
#      another TOOLS and THREADS, starts
#      nextflow with the same arguments, the same launch directory and the
#      same NXF_VER as the run did, and records the rerun in recheck/state.json
#      and one more row in recheck/log.tsv (the log only grows);
#   4. control: with one argument dropped from the 'meta command' row the
#      replayed nextflow line differs, so check 3 can fail;
#   5. --rerun refuses (exit 3) while a run is going on (no 'meta finished_utc', and the run lock's owner is alive), and
#      replays one that was killed (the same status, and the owner is gone)
#      and starts no nextflow.
#   6. --rerun does not run the older command when another run started after it looked. It takes no result of that run.
#      When that run was killed, its lock is still there afterwards, so the next --rerun replays it.
# The upstream answers come from an offline file: nothing here asks the network.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"

export GENOME_DIR="${CASE_WORK}/genome" SKIP_VALIDATION=true
G=$GENOME_DIR
S="${G}/sample1"
ST="${S}/logs/run_status.tsv"
seed_reference "$G"
seed_clinvar "$G"
use_output_hook   # the reports at the end read the files their containers write
seed_sample "$G" sample1
# A ClinVar file with its release date, as step 06 reads it.
printf '##fileformat=VCFv4.1\n##fileDate=20260901\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' \
  | gzip -c > "${G}/clinvar/clinvar_pathogenic_chr.vcf.gz"
ANSWERS="${REPO_ROOT}/tests/fixtures/recheck/offline-nothing-newer.json"
RECHECK=("${REPO_ROOT}/bin/og" recheck --sample sample1 --offline "$ANSWERS")
nf_lines() { grep '^nextflow :: .*/main\.nf ' "$FAKE_DOCKER_LOG" || true; }
meta() { awk -F'\t' -v k="$1" '$1 == "meta" && $2 == k {print $3}' "$ST"; }

# 1. The run, with switches and arguments that need quoting
run_expect 0 run env TOOLS=pharmcat,cpic THREADS=3 INTERVALS="chr20 chr22" "${SCRIPTS}/run-all.sh" sample1 male --sex_check warn
first=$(nf_lines | tail -1)
[ -n "$first" ] || fail "run-all.sh started no nextflow"
cmd=$(meta command)
[ -n "$cmd" ] || fail "no 'meta command' row: $(cat "$ST")"
for want in "TOOLS=pharmcat\\,cpic" "THREADS=3" "INTERVALS=chr20\\ chr22" "SKIP_VALIDATION=true" "/run-all.sh sample1 male --sex_check warn"; do
  [[ "$cmd" == *"$want"* ]] || fail "the command row lacks '${want}': ${cmd}"
done
[[ " $(meta switches) " == *" TOOLS "* && " $(meta switches) " == *" NXF_VER "* ]] || fail "'meta switches' does not name the switches: $(meta switches)"
[ -s "${S}/run_manifest.tsv" ] || fail "run-all.sh wrote no run manifest"

# 2. Nothing newer here: no replay
run_expect 0 noop "${RECHECK[@]}" --rerun
output_has noop '^Not rerunning: nothing installed here is newer'
[ "$(nf_lines | wc -l)" -eq 1 ] || fail "--rerun started nextflow with nothing to redo: $(nf_lines)"
if grep -q $'\t'rerun-start$'\t' "${S}/recheck/log.tsv"; then fail "log.tsv has a rerun-start row with nothing to redo"; fi

# 3. The replay of a run on an older ClinVar file, from a shell with other
# switches set
newer_clinvar() {
  printf '##fileformat=VCFv4.1\n##fileDate=%s\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n' "$1" \
    | gzip -c > "${G}/clinvar/clinvar_pathogenic_chr.vcf.gz"
}
newer_clinvar 20261005
run_expect 0 rerun env TOOLS=vep THREADS=9 "${RECHECK[@]}" --rerun
second=$(nf_lines | tail -1)
[ "$(nf_lines | wc -l)" -eq 2 ] || fail "want two nextflow runs, got: $(nf_lines)"
[ "$second" = "$first" ] || fail "the rerun did not replay the run: was ${first}, now ${second}"
output_has rerun '^Rerunning: '
# The rerun record: exit 0, a command, an end time and the comparison; every
# item still "no-newer-release".
jq -e 'def set: . != null and . != false and . != "" and . != 0 and . != [] and . != {};
  (.rerun | .rc == 0 and (.command | set) and (.finished_utc | set) and has("predicted_vs_redone"))
  and all(.items[]; .class == "no-newer-release")' "${S}/recheck/state.json" > /dev/null \
  || fail "recheck/state.json has no rerun record: $(jq -c '{rerun, items}' "${S}/recheck/state.json" 2>&1)"
rows1=$(wc -l < "${S}/recheck/log.tsv")
for e in rerun-start rerun-end; do grep -q $'\t'"$e"$'\t' "${S}/recheck/log.tsv" || fail "log.tsv lacks the ${e} row"; done

# 4. Control: a command row with one argument dropped replays something else
newer_clinvar 20261105
awk -F'\t' -v OFS='\t' '$1 == "meta" && $2 == "command" {sub(/ --sex_check warn$/, "", $3)} {print}' "$ST" > "${ST}.new" && mv "${ST}.new" "$ST"
[[ "$(meta command)" != *"--sex_check"* ]] || fail "the control did not drop the argument"
run_expect 0 dropped "${RECHECK[@]}" --rerun
third=$(nf_lines | tail -1)
[ "$third" != "$first" ] || fail "control: a command row without --sex_check replayed the same line, so check 3 cannot fail"
[ "$(wc -l < "${S}/recheck/log.tsv")" -gt "$rows1" ] || fail "log.tsv did not grow"

# 5. A run going on: no rerun
grep -v $'^meta\tfinished_utc\t' "$ST" > "${ST}.new" && mv "${ST}.new" "$ST"
mkdir "${S}/.run-all.lock"
echo "$$" > "${S}/.run-all.lock/pid"
n=$(nf_lines | wc -l)
run_expect 3 running "${RECHECK[@]}" --rerun
output_has running 'is going on'
[ "$(nf_lines | wc -l)" -eq "$n" ] || fail "--rerun started nextflow while a run was going on"
sleep 0 &
gone=$!
wait "$gone"
echo "$gone" > "${S}/.run-all.lock/pid"
run_expect 0 cut-off "${RECHECK[@]}" --rerun
output_has cut-off 'The last run of sample1 was cut off before it ended'
output_has cut-off "Removing stale lock .*(process ${gone} is gone)"
[ "$(nf_lines | wc -l)" -eq "$((n + 1))" ] || fail "--rerun did not replay the run that was cut off"

# 6. Another run starts between the rerun's look and its own start: its command is the newer one, so the rerun does not
# run the older one after it. A bash in front of the real one is that other run.
newer_clinvar 20261205
REAL_BASH=$(command -v bash) OTHER="${CASE_WORK}/other-run"
mkdir "$OTHER"
cat > "${OTHER}/bash" <<SH
#!${REAL_BASH}
if [[ "\${1:-}" == */scripts/run-all.sh ]] && [ ! -e "${OTHER}/ran" ]; then
  : > "${OTHER}/ran"
  env -u OWNGENOME_RERUN_OF TOOLS=cpic "${REAL_BASH}" "\$1" sample1 male > "${OTHER}/out" 2>&1 || exit 99
fi
exec "${REAL_BASH}" "\$@"
SH
chmod +x "${OTHER}/bash"
n=$(nf_lines | wc -l) rc=0
PATH="${OTHER}:${PATH}" "${RECHECK[@]}" --rerun > "${OTHER}/rerun" 2>&1 || rc=$?
[ -e "${OTHER}/ran" ] || fail "the other run did not start: $(cat "${OTHER}/rerun")"
[ "$rc" -ne 99 ] || fail "the other run failed: $(cat "${OTHER}/out")"
[ "$(nf_lines | wc -l)" -eq "$((n + 1))" ] || fail "--rerun ran the older command after a newer run: $(meta command)"
[[ "$(meta command)" == *"TOOLS=cpic "* ]] || fail "the last command is not that of the newer run: $(meta command)"
[ "$rc" -ne 0 ] || fail "--rerun reported success though it did not run"
grep -q 'did not start the replay' "${OTHER}/rerun" || fail "--rerun does not say that it replayed nothing: $(cat "${OTHER}/rerun")"
[ "$(tail -1 "${S}/recheck/log.tsv" | cut -f 2)" = rerun-not-run ] || fail "log.tsv does not say so: $(tail -2 "${S}/recheck/log.tsv")"
[ ! -e "${S}/.run-all.lock" ] || fail "the refused replay left its lock"
# The same, and the other run was killed: no end in its status, and its lock is there with a process that is gone.
newer_clinvar 20270105
cat > "${OTHER}/bash" <<SH
#!${REAL_BASH}
if [[ "\${1:-}" == */scripts/run-all.sh ]] && [ ! -e "${OTHER}/killed" ]; then
  : > "${OTHER}/killed"
  awk -F'\t' -v OFS='\t' '\$1 == "meta" && \$2 == "finished_utc" { next } \$1 == "meta" && \$2 == "started_epoch" { \$3++ } { print }' "$ST" > "${ST}.new" && mv "${ST}.new" "$ST"
  mkdir "${S}/.run-all.lock" && echo "$gone" > "${S}/.run-all.lock/pid"
fi
exec "${REAL_BASH}" "\$@"
SH
n=$(nf_lines | wc -l) rc=0
PATH="${OTHER}:${PATH}" "${RECHECK[@]}" --rerun > "${OTHER}/rerun" 2>&1 || rc=$?
if [ "$rc" -ne 1 ] || ! grep -q 'started after --rerun had read' "${OTHER}/rerun"; then fail "the replay was not refused (${rc}): $(cat "${OTHER}/rerun")"; fi
[ "$(nf_lines | wc -l)" -eq "$n" ] || fail "the refused replay started nextflow"
if [ "$(cat "${S}/.run-all.lock/pid" 2>/dev/null)" != "$gone" ] || [ -e "${S}/.run-all.lock/step" ] || [ -e "${S}/.run-all.lock.before" ]; then
  fail "the refused replay took the lock of the run that was killed: $(ls -d "${S}/.run-all.lock"* 2>&1)"
fi
run_expect 0 killed-run "${RECHECK[@]}" --rerun
output_has killed-run 'The last run of sample1 was cut off before it ended'
[ "$(nf_lines | wc -l)" -eq "$((n + 1))" ] || fail "--rerun did not replay the run that was killed"
[ -n "$(meta rerun_of)" ] || fail "the replay does not name the run it replays: $(cat "$ST")"
if [ -e "${S}/.run-all.lock" ] || [ -e "${S}/.run-all.lock.before" ]; then fail "the replay left a lock: $(ls -d "${S}/.run-all.lock"*)"; fi
echo "OK: --rerun replays the recorded command, starts nothing when nothing is newer, refuses during a run and replays one that was cut off"
