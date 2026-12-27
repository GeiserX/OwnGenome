# shellcheck shell=bash
# A step may replace or delete a file only when it can prove that it wrote it:
# the file's sha256 is in .og-written.sha256 beside it, where the step put it.
# A name, a header or a record beside the file proves nothing, because the
# user may have put the file there or edited it. Sourced after common.sh.
: "${PGP_ROOT:?source common.sh first}"

# ours PATH: whether a step wrote this very file. A link never is. A folder is
# when every file in it is.
ours() {
  local f=$1 x n=0
  [ ! -L "$f" ] || return 1
  if [ -d "$f" ]; then
    while IFS= read -r -d '' x; do
      n=$((n + 1))
      [ "${x##*/}" = .og-written.sha256 ] || ours "$x" || return 1
    done < <(find "$f" ! -type d -print0)
    return 0
  fi
  _recorded "$f" "$(dirname "$f")"
}
# _recorded FILE DIR: the records of DIR hold the file FILE, by its name and its bytes.
_recorded() {
  local s
  [ -f "$1" ] && [ ! -L "$1" ] && s=$(_digest sha256 "$1") && [ -n "$s" ] \
    && grep -qxF -- "${s}  $(basename "$1")" "${2}/.og-written.sha256" 2>/dev/null
}

# wrote FILE...: record these files as they are now.
wrote() {
  local f
  for f in "$@"; do
    [ -f "$f" ] && [ ! -L "$f" ] || continue
    _record "$f" "$f" && _forget_older "$f" || return 1
  done
}
# _record NEW FILE: record what FILE will hold once NEW is renamed to it.
_record() {
  local s
  s=$(_digest sha256 "$1") && [ -n "$s" ] && printf '%s  %s\n' "$s" "$(basename "$2")" >> "$(dirname "$2")/.og-written.sha256"
}
# _forget_older FILE: keep only the newest record of FILE.
_forget_older() {
  local l b t rc=0
  l="$(dirname "$1")/.og-written.sha256" b=$(basename "$1")
  t=$(mktemp -d "${l}.XXXXXX") || return 1   # a folder: mktemp would give the file itself mode 600
  { awk -v b="$b" '{ n = substr($0, 67) } n != b { print; next } { last = $0 } END { if (last != "") print last }' "$l" > "${t}/new" \
    && take_name "${t}/new" "$l"; } || rc=1
  rm -rf "$t"
  return "$rc"
}

# put_new NEW FILE [NEW FILE]...: rename each NEW to FILE, in this order, and
# record them. All records come first, so a run killed between two renames
# leaves files that the next run knows. A rename changes no other name (hard
# link) of the file that was there.
put_new() {
  local i a=("$@")
  for ((i = 0; i < $#; i += 2)); do _record "${a[i]}" "${a[i + 1]}" || return 1; done
  for ((i = 0; i < $#; i += 2)); do take_name "${a[i]}" "${a[i + 1]}" || return 1; done
  for ((i = 0; i < $#; i += 2)); do _forget_older "${a[i + 1]}" || return 1; done
}

# put_set STAGE DIR NAME...: put the new files STAGE/NAME into DIR, all or none.
# STAGE is a folder of this run in DIR. Name first the file no reader can do
# without: the older files leave in this order and the new ones come in the
# other way round, so while DIR holds a part of a set, that one is missing and
# never stands beside a file of another set. When it fails, and after a run that
# was killed in it, undo_set puts the older files back. STAGE/set lists the new
# files with their sha256, so undo_set can tell them from those of any other run.
# Two runs never do this in one DIR at once: the caller holds a lock, and under
# it first calls undo_set for every other STAGE in DIR that has an old/.
# The caller has looked that every older file is one a step wrote, but another can
# take its name after that look. So each one is looked at again once it is in
# STAGE/old, where no other program puts files. Only a file is ever moved: a folder
# in STAGE would be deleted with it. A file that no step wrote goes back with the rest.
put_set() {
  local stage=$1 dir=$2 n i s
  shift 2
  local names=("$@")
  : > "${stage}/set" || return 1
  for n in "$@"; do
    s=$(_digest sha256 "${stage}/${n}") && [ -n "$s" ] && printf '%s  %s\n' "$s" "$n" >> "${stage}/set" || return 1
  done
  cat "${stage}/set" >> "${dir}/.og-written.sha256" && mkdir "${stage}/old" || return 1
  for n in "$@"; do
    if [ ! -e "${dir}/${n}" ] && [ ! -L "${dir}/${n}" ]; then continue; fi
    take_name --new "${dir}/${n}" "${stage}/old/${n}" || return 1
    _recorded "${stage}/old/${n}" "$dir" || { echo "ERROR: ${dir}/${n} is not the file that was there a moment ago, and no step wrote it." >&2; return 1; }
  done
  for ((i = $# - 1; i >= 0; i--)); do take_name --new "${stage}/${names[i]}" "${dir}/${names[i]}" || return 1; done
  mv "${stage}/old" "${stage}/replaced" || return 1   # from here on the new set counts
  for n in "$@"; do _forget_older "${dir}/${n}" || return 1; done
}
# undo_set STAGE DIR: DIR as it was before a put_set that did not finish. It
# looks at the whole set first. When one file in DIR is neither the one this
# STAGE put there nor an older one it had not moved yet, somebody else put it
# there since: then nothing at all is moved, DIR keeps the set it has, and the
# older files stay in STAGE/old. A file that changes after that look is seen
# once it is back in STAGE, and returned. The caller deletes STAGE only when
# this ends well.
undo_set() {
  local stage=$1 dir=$2 n s i names=()
  [ -d "${stage}/old" ] || return 0
  while read -r s n; do
    [ -n "$n" ] || return 1
    names+=("$n")
    if [ -e "${stage}/${n}" ] || [ ! -e "${dir}/${n}" ]; then
      # Not in DIR yet, or gone from it: DIR has its older file still, or none.
      [ ! -e "${stage}/old/${n}" ] || { [ ! -e "${dir}/${n}" ] && [ ! -L "${dir}/${n}" ]; } || return 1
    else
      same_bytes "${dir}/${n}" "$s" || return 1
    fi
  done < "${stage}/set"
  for n in "${names[@]}"; do
    if [ -e "${stage}/${n}" ] || [ ! -e "${dir}/${n}" ]; then continue; fi
    take_name --new "${dir}/${n}" "${stage}/${n}" || return 1
    { s=$(_digest sha256 "${stage}/${n}") && grep -qxF -- "${s}  ${n}" "${stage}/set"; } || { take_name --new "${stage}/${n}" "${dir}/${n}"; return 1; }
  done
  for ((i = ${#names[@]} - 1; i >= 0; i--)); do
    n=${names[i]}
    [ ! -e "${stage}/old/${n}" ] || take_name --new "${stage}/old/${n}" "${dir}/${n}" || return 1
  done
  rmdir "${stage}/old"
}

# refuse_unknown HINT FILE...: stop before any work when one of the files is
# there and no step is known to have written it. HINT says how to keep both.
refuse_unknown() {
  local hint=$1 f found=()
  shift
  for f in "$@"; do
    if [ -e "$f" ] || [ -L "$f" ]; then ours "$f" || found+=("$f"); fi
  done
  [ "${#found[@]}" -gt 0 ] || return 0
  echo "ERROR: this step would replace files that it cannot prove it wrote:" >&2
  printf '  %s\n' "${found[@]}" >&2
  echo "  Nothing was changed. ${hint}" >&2
  return 1
}

# results_aside PATH...: move the results in one folder out of the way
# (set_previous_aside, common.sh). own_aside_done then deletes the moved ones
# that a step wrote; call it when the new results are complete. All others stay,
# and so does one that was edited after the move: the records go along with the
# results, and each one is compared again before it is deleted.
OWN_ASIDE=()
results_aside() {
  local f own=()
  for f in "$@"; do if ours "$f"; then own+=("${f##*/}"); fi; done
  PREVIOUS_DIR=""
  set_previous_aside "$@" || return 1
  [ "${#own[@]}" -gt 0 ] || return 0
  cp "$(dirname "$1")/.og-written.sha256" "${PREVIOUS_DIR}/" 2>/dev/null || true   # none: only folders, which hold their own
  for f in "${own[@]}"; do OWN_ASIDE+=("${PREVIOUS_DIR}/${f}"); done
}
own_aside_done() {
  local f d
  for f in ${OWN_ASIDE[@]+"${OWN_ASIDE[@]}"}; do
    if ours "$f"; then rm -rf "$f" || return 1; fi
  done
  for f in ${OWN_ASIDE[@]+"${OWN_ASIDE[@]}"}; do
    d=$(dirname "$f")
    rm -f "${d}/.og-written.sha256"
    rmdir "$d" 2>/dev/null && rmdir "$(dirname "$d")" 2>/dev/null || true
  done
  OWN_ASIDE=()
}
