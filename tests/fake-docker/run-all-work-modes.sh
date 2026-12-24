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

# The copy pass follows the mode Nextflow uses: the last --publish_dir_mode, in both of its forms. The mode of the BAM alone
# does not count: the other results are still copies.
is_open() { [ -n "$(find "${task}/s1.txt" -perm -004)" ] || fail "$1: the task's file was closed, but this mode makes no copy"; }
for args in "copy --outdir ${CASE_WORK}/linked-results" copyNoFollow "link --publish_dir_mode=copy" "copy --publish_bam_mode link"; do
  a="--publish_dir_mode ${args}"; read -ra opts <<< "${a/ =/=}"
  open; run_expect 0 mode "${SCRIPTS}/run-all.sh" s1 male "${opts[@]}" -w "$G"; closed "$args"
done
for args in =link rellink "copy --publish_dir_mode link"; do
  a="--publish_dir_mode ${args}"; read -ra opts <<< "${a/ =/=}"
  open; run_expect 0 mode "${SCRIPTS}/run-all.sh" s1 male "${opts[@]}" -w "$G"; is_open "$args"
done

# Nextflow never takes a word that starts with -- as a value: the first of these sets the mode, the second does not.
open; run_expect 0 mode "${SCRIPTS}/run-all.sh" s1 male --note --publish_dir_mode=link -w "$G"; is_open "--note --publish_dir_mode=link"
open; run_expect 0 mode "${SCRIPTS}/run-all.sh" s1 male --note=--publish_dir_mode=link -w "$G"; closed "--note=--publish_dir_mode=link"

# An earlier run published by link, so the task's file and the result are one file. A copy of it must be private, and the
# file behind the other link keeps its rights. An aligned BAM or CRAM is never changed: it can be the user's own.
# shellcheck disable=SC2012  # one path, for its rights
state() { ls -l "$1" | cut -c1-10; stat -c '%i %Y %s' "$1" 2>/dev/null || stat -f '%i %m %z' "$1"; }   # rights; inode, time, size
result() { mkdir -p "${2%/*}"; echo "$3" > "$1"; chmod 0644 "$1"; touch -t 202001020304.05 "$1"; ln "$1" "$2"; }  # TASK-FILE RESULT TEXT
private() { [ -z "$(find "$1" \( -perm -040 -o -perm -004 \))" ] || fail "a result published by link before would be copied with rights for others: ${1##*/}"; }
warnings() { grep '^WARNING: the rights of' "${CASE_WORK}/$1.out" || true; }
sam="${G}/s1/aligned"; staged="${G}/ab/${hex%0}1"; mkdir -p "${staged}/in"
result "${task}/s1 two.vcf" "${G}/s1/vcf/s1 two.vcf" "a b"
result "${task}/shut.tsv" "${G}/s1/mito/shut.tsv" shut; chmod 0600 "${task}/shut.tsv"   # og writes its results like this
result "${task}/shut.bam" "${sam}/shut.bam" shut; chmod 0600 "${task}/shut.bam"
result "${task}/s1.bam" "${sam}/s1.bam" bam
result "${task}/s1.cram" "${sam}/s1.cram" cram; ln "${task}/s1.cram" "${G}/s1/third.cram"
result "${staged}/in/my own.bam" "${sam}/my own.bam" mine
echo "    mkdir -p in && ln -f /data/my\\ own.bam in/my\\ own.bam" > "${staged}/.command.run"   # as Nextflow stages it with stageInMode 'link'
echo other > "${task}/.private-copy"                                                           # another run's copy, still being written
mkdir -p "${CASE_WORK}/outside/${hex}"; : > "${CASE_WORK}/outside/${hex}/.command.run"; echo far > "${CASE_WORK}/outside/${hex}/far"
chmod 0644 "${CASE_WORK}/outside/${hex}/far"; ln -s "${CASE_WORK}/outside" "${G}/ba"
# No inode for these two, a result and a task's input: they are not the same file.
result "${CASE_WORK}/noinode" "${G}/s1/vcf/noinode.vcf" x
mkdir -p "${CASE_WORK}/nostat"
cat > "${CASE_WORK}/nostat/stat" <<ST
#!/usr/bin/env bash
case "\${*: -1}" in */noinode.vcf|*/input.txt) exit 1 ;; esac
exec "$(command -v stat)" "\$@"
ST
chmod +x "${CASE_WORK}/nostat/stat"
vcf=$(state "${G}/s1/vcf/s1 two.vcf") two=$(state "${sam}/s1.bam") three=$(state "${sam}/s1.cram") own=$(state "${sam}/my own.bam") shut=$(state "${G}/s1/mito/shut.tsv")
unchanged() {
  [ "$(state "${sam}/s1.bam")" = "$two" ] || fail "$1: the aligned BAM with two names was changed"
  [ "$(state "${sam}/s1.cram")" = "$three" ] || fail "$1: the aligned CRAM with three names was changed"
  [ "$(state "${sam}/my own.bam")" = "$own" ] || fail "$1: the aligned BAM that a task got by hard link in a subfolder was changed"
  [ "${task}/s1.bam" -ef "${sam}/s1.bam" ] && [ "${task}/s1.cram" -ef "${sam}/s1.cram" ] || fail "$1: the aligned BAM or CRAM was copied"
}
open; run_expect 0 link-mode "${SCRIPTS}/run-all.sh" s1 male --publish_dir_mode link -w "$G"; unchanged link-mode
[ "${task}/s1 two.vcf" -ef "${G}/s1/vcf/s1 two.vcf" ] || fail "link mode: the task's file is no longer the published one"
[ "${task}/shut.tsv" -ef "${G}/s1/mito/shut.tsv" ] || fail "link mode: a closed result is no longer one file with the task's"
[ -z "$(warnings link-mode)" ] || fail "link mode: there is a warning about an aligned file"
open; PATH="${CASE_WORK}/nostat:${PATH}" run_expect 0 after-link "${SCRIPTS}/run-all.sh" s1 male --publish_dir_mode copy -w "$G"; unchanged after-link
private "${task}/s1 two.vcf"
[ "$(cat "${task}/s1 two.vcf")" = "a b" ] || fail "the private copy has other content"
[ "$(state "${G}/s1/vcf/s1 two.vcf")" = "$vcf" ] || fail "the file behind the other link was changed"
now=$(state "${task}/s1 two.vcf"); [ "$(tail -n 1 <<< "$now" | cut -d' ' -f2-)" = "$(tail -n 1 <<< "$vcf" | cut -d' ' -f2-)" ] || fail "the private copy has another time or size, so -resume would run later steps again: $vcf, $now"
# A result that is closed already is copied too, or a step run by hand that writes over it would change the task's file.
[ ! "${task}/shut.tsv" -ef "${G}/s1/mito/shut.tsv" ] || fail "a closed result published by link before is still one file with the task's"
[ "$(cat "${task}/shut.tsv")" = shut ] && [ "$(state "${G}/s1/mito/shut.tsv")" = "$shut" ] || fail "the closed result or its copy was changed"
now=$(state "${task}/shut.tsv"); [ "$(tail -n 1 <<< "$now" | cut -d' ' -f2-)" = "$(tail -n 1 <<< "$shut" | cut -d' ' -f2-)" ] || fail "the copy of the closed result has another time or size: $shut, $now"
[ "${task}/shut.bam" -ef "${sam}/shut.bam" ] || fail "the closed aligned BAM was copied"
warned=$(warnings after-link)
[ "$(grep -c 'Nothing was changed\. To close it: chmod go-rwx ' <<< "$warned")" -eq 3 ] && [[ "$warned" == *"go-rwx ${sam}/s1.bam"* && "$warned" == *"go-rwx ${sam}/s1.cram"* && "$warned" == *'/my\ own.bam'* ]] \
  || fail "want one warning for each open aligned file, got: ${warned}"
[ "$(cat "${task}/.private-copy" 2>/dev/null)" = other ] || fail "the private copy of another run was removed"
[ -z "$(find "$task" -name '.private-copy.*')" ] || fail "a temporary copy is left"
[ -n "$(find "${CASE_WORK}/outside/${hex}/far" -perm 0644)" ] || fail "a file outside -w was closed, through a two-character link"
[ "${task}/input.txt" -ef "${G}/lab/ab/${hex}/lab.txt" ] || fail "a file with no known inode was taken for a result"
rm -rf "$staged" "${G}/ba" "${task}/s1 two.vcf" "${task}/s1.bam" "${task}/s1.cram" "${task}/shut.tsv" "${task}/shut.bam" "${task}/.private-copy"; same after-link

# The same for the results in another --outdir, here with a sample folder and an aligned folder that are links.
out="${CASE_WORK}/other"; mkdir -p "$out" "${CASE_WORK}/store/s1" "${CASE_WORK}/bams"
ln -s "${CASE_WORK}/store/s1" "${out}/s1"; ln -s "${CASE_WORK}/bams" "${CASE_WORK}/store/s1/aligned"
result "${task}/o.vcf" "${out}/s1/vcf/o.vcf" o; result "${task}/o.bam" "${out}/s1/aligned/o.bam" obam; two=$(state "${CASE_WORK}/bams/o.bam")
open; run_expect 0 outdir "${SCRIPTS}/run-all.sh" s1 male --publish_dir_mode copy --outdir "$out" -w "$G"; same outdir
private "${task}/o.vcf"
[ "$(state "${CASE_WORK}/bams/o.bam")" = "$two" ] || fail "outdir: the aligned BAM was changed"
[[ "$(warnings outdir)" == *"go-rwx ${out}/s1/aligned/o.bam" ]] || fail "no warning for an open aligned BAM in another --outdir, in a linked folder"
rm "${task}/o.vcf" "${task}/o.bam"

# Nextflow's own hook gives a new task's files the umask's rights, x included, in both copy modes.
conf="${REPO_ROOT}/nextflow.config"; hook=$(sed -n "s/^process.afterScript = { .* ? '\(.*\)' : '' }\$/\1/p" "$conf")
[ -n "$hook" ] || fail "no process.afterScript in nextflow.config"
[[ "$(grep "^process.afterScript = " "$conf")" == *"'copyNoFollow'"* ]] || fail "the hook does not run for copyNoFollow, which keeps a file's mode too"
for want in "0000 777 666" "0011 766 666" "0022 755 644" "0033 744 644" "0027 750 640" "0077 700 600" "0007 770 660"; do
  read -r um dir file <<< "$want"; h="${CASE_WORK}/hook${um}"; mkdir -p "${h}/d"; : > "${h}/f"; chmod 0777 "${h}/d"; chmod 0666 "${h}/f"
  (cd "$h"; umask "$um"; bash -c "$hook")
  [ -n "$(find "${h}/d" -perm "0${dir}")" ] && [ -n "$(find "${h}/f" -perm "0${file}")" ] || fail "umask ${um}: want ${dir} and ${file}, got $(ls -ld "${h}/d" "${h}/f")"
done

# A run that fails, and one that is stopped.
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
