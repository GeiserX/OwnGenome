#!/usr/bin/env bash
# -w can be a folder with other people's files in it. run-all.sh closes the task folders of an earlier version there to
# other users, because a copied result has its work file's mode, and it changes nothing else: owner, mode and ACL of every
# other file and folder stay, after a run that ends, one that fails and one that is stopped.
# shellcheck source=../../scripts/ci/fake-docker/lib.sh
. "${REPO_ROOT:?}/scripts/ci/fake-docker/lib.sh"
export SKIP_VALIDATION=true GENOME_DIR="${CASE_WORK}/shared"
G=$GENOME_DIR
seed_reference "$G"; seed_clinvar "$G"; use_output_hook
seed_sample "$G" s1
hex=000000000000000000000000000000
task="${G}/ab/${hex}"
lab=("${G}/ab/notes" "${G}/ab/${hex}0" "${G}/ab/${hex%0}" "${G}/ab/x${hex#0}" "${G}/abc/${hex}" "${G}/xy/${hex}" "${G}/lab/ab/${hex}" "${G}/cd/${hex%00}22")
mkdir -p "$task/sub" "${lab[@]}" "${G}/cd"
for d in "$G" "${lab[@]}"; do echo lab > "${d}/lab.txt"; chmod 0664 "${d}/lab.txt"; chmod 0775 "$d"; done
echo lab > "${G}/cd/${hex}"; chmod 0664 "${G}/cd/${hex}"              # a file with the name of a task folder
ln -s "${G}/lab" "${G}/cd/${hex%0}1"                                    # and a link with one
ln "${G}/lab/ab/${hex}/lab.txt" "${task}/input.txt"                     # a lab file a task reads through a hard link
chmod 0775 "${G}/ab" "${G}/cd"
: > "${task}/.command.run"; echo result > "${task}/s1.txt"; echo result > "${task}/sub/s1.txt"
open() { chmod 0755 "$task" "${task}/sub"; chmod 0644 "${task}/s1.txt" "${task}/sub/s1.txt"; }
acl=""
if command -v setfacl >/dev/null && setfacl -m u:12345:rw "${G}/lab.txt" "${G}/ab/notes/lab.txt" 2>/dev/null; then acl="getfacl -pn"
elif chmod +a "everyone allow read" "${G}/lab.txt" "${G}/ab/notes/lab.txt" 2>/dev/null; then acl="ls -led"
else echo "SKIPPED: no ACL here"; fi
# Files of another user, in that user's folder and in shared ones. Only root can give a file away.
other=no
if sudo -n true 2>/dev/null; then
  mkdir -p "${G}/ef/other"
  for d in "$G" "${G}/ab" "${G}/ab/notes" "${G}/ef/other"; do echo other > "${d}/other.txt"; chmod 0664 "${d}/other.txt"; done
  sudo -n chown -R 23456:34567 "${G}/ef" "${G}/other.txt" "${G}/ab/other.txt" "${G}/ab/notes/other.txt"; other=yes
  trap 'sudo -n rm -rf "${G}/ef"' EXIT
else echo "SKIPPED: the files of another user need sudo without a password"; fi
rights() {
  local f
  while IFS= read -r f; do
    # shellcheck disable=SC2012  # one path, for its mode and its owner as numbers
    ls -lnd "$f" | awk '{ print $1, $3, $4 }'; echo "$f"
    if [ -n "$acl" ]; then $acl "$f" | sed 1d; fi   # the first line has the name, on macOS also the time
  done < <(find "$G" -path "${G}/s1" -prune -o -path "$task" -prune -o \( -name '*.txt' -o -name "$hex" -o -type d \) -print | LC_ALL=C sort)
}
before=$(rights)
grep -q "drwxrwxr-x" <<< "$before" || fail "the test did not make its folders"
same() { [ "$(rights)" = "$before" ] || fail "$1: the rights of a file that is not a task's were changed:"$'\n'"$(diff <(echo "$before") <(rights))"; }
closed() { local o; o=$(find "$task" ! -name input.txt \( -perm -040 -o -perm -004 \)); [ -z "$o" ] || fail "$1: a task's file is open to others: $o"; }

open; run_expect 0 ends "${SCRIPTS}/run-all.sh" s1 male --publish_dir_mode copy -w "$G"; same ends; closed ends
open; run_rc fails env FAKE_NEXTFLOW_RC=1 "${SCRIPTS}/run-all.sh" s1 male --publish_dir_mode copy -w "$G"
[ "${RC:?}" -ne 0 ] || fail "the run with a failed Nextflow ended well"
same fails; closed fails
# stopped while Nextflow works
mkdir -p "${CASE_WORK}/slow"
cat > "${CASE_WORK}/slow/nextflow" <<NF
#!/usr/bin/env bash
[ "\${1:-}" != -version ] || exec "$(command -v nextflow)" "\$@"
: > "${CASE_WORK}/working"; exec /bin/sleep 60
NF
chmod +x "${CASE_WORK}/slow/nextflow"
open; PATH="${CASE_WORK}/slow:${PATH}" "${SCRIPTS}/run-all.sh" s1 male --publish_dir_mode copy -w "$G" > "${CASE_WORK}/stopped.out" 2>&1 &
pid=$!
for ((i = 0; i < 400; i++)); do [ ! -e "${CASE_WORK}/working" ] || break; kill -0 "$pid" 2>/dev/null || break; /bin/sleep 0.05; done
[ -e "${CASE_WORK}/working" ] || fail "Nextflow did not start: $(cat "${CASE_WORK}/stopped.out")"
kill -TERM "$pid"; rc=0; wait "$pid" || rc=$?
[ "$rc" -ne 0 ] || fail "the stopped run ended well"
same stopped; closed stopped
echo "Only the task folders were closed (files of another user: ${other}; ACL: ${acl:-no})."
