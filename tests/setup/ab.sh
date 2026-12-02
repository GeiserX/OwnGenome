#!/usr/bin/env bash
# tests/setup/ab.sh: install one setup component twice, with bash (side A)
# and with og (side B), and compare everything the two runs left: the
# install trees file by file (og dev install-manifest), the exit codes, the
# logs with times masked, the missing list, the image references (tags,
# pinned tags and digest references) each side added, moved or removed, the Nextflow plugin folder, bin/.og, and who owns
# what each side wrote (skipped, with [SKIP], where WORK_DIR keeps no file
# owners).
#
# Usage: tests/setup/ab.sh [--bash-vs-bash] COMPONENT [WORK_DIR]
#
# COMPONENT is a setup.sh flag without its dashes (no-clinical-data,
# kir-data, viral-data, etc.), or refresh-clinvar for --refresh clinvar.
#   side A: OG_SETUP=bash scripts/setup.sh --COMPONENT <install folder>
#   side B: OG_SETUP=og og setup install --COMPONENT <install folder>
# Side B calls og directly and never setup.sh, so it cannot fall back to
# bash; when og has no `setup install`, or does not run COMPONENT itself
# (og setup ported), ab.sh stops before side A. --bash-vs-bash runs side A's command on both
# sides: it finds the bytes that change from one run to the next (the
# allowlist's rows), and its result says no og side ran.
#
# Both sides install into the same empty folder, WORK_DIR/install, moved to
# WORK_DIR/a or WORK_DIR/b afterwards, so a path written into a file is the
# same on both. WORK_DIR must not hold install, a, b or og.before; it
# defaults to a new temporary folder and is kept, with each side's log,
# exit code, manifests
# (and their errors, NAME.manifest.err), and the compares.
#
# Environment (anything else exported, such as ARCHAIC_REGIONS, reaches
# both sides):
#   AB_SEED       a folder copied into each side's empty install folder.
#                 Use it for a component that needs a prior install, such
#                 as the reference. Each side gets its own copy and uses
#                 copy-on-write clones when supported. The user running
#                 ab.sh must own the seed and its contents.
#   AB_EXPECT_EXIT  the exit code side A must end with (default 0), for a
#                 component that is meant to stop short
#   AB_ALLOW      the allowlist (default tests/setup/install-manifest-allow.tsv)
#   OG            the og binary (default <repo>/bin/og)
#   OG_DOWNLOADS  the downloads folder both sides share (default
#                 WORK_DIR/downloads), so side B reuses side A's downloads
#                 where setup reads it.
#   CONTAINER_ENGINE  docker (default) or podman
# Each side gets its own empty NXF_HOME (WORK_DIR/a.nxf, b.nxf).
#
# Tree A must hold at least one entry the seed did not, or the run proves
# nothing. Every run ends with a control: one bit of the smallest file the
# component wrote and the compare reads byte for byte is flipped in tree B,
# and the compare must go red and name it.
#
# pull-only runs in image-only mode: --pull-only installs no files, so both
# sides run without an install folder, as a user runs it, and side A must
# pull at least one image instead (run it on an engine that lacks some of
# versions.env's images; a pin alone is not a pull). The control drops one image side B added from
# its image list, and the images compare must go red and name it. Every
# other check runs as for any component.
#
# Exit 0 when every check is green, 1 when one is red, 2 when an argument is
# wrong, side B has no og to run, a manifest cannot be taken, tree A holds
# nothing new (pull-only: side A pulled no image), a reference side A
# changed cannot be put back before side B, or the control did not go
# red.
set -euo pipefail

ROOT=$(cd "$(dirname "$0")/../.." && pwd)

usage() {
  grep -m 1 '^# Usage:' "$0" | sed 's/^# //' >&2
  exit 2
}

bvb=false
if [ "${1:-}" = --bash-vs-bash ]; then
  bvb=true
  shift
fi
[ $# -ge 1 ] && [ $# -le 2 ] || usage
comp=$1
case "$comp" in '' | -* | */* | *' '*) usage ;; esac
if [ "$comp" = refresh-clinvar ]; then words=(--refresh clinvar); else words=("--${comp}"); fi
# --pull-only writes no files: compare it by what it does to the images.
images_only=false
if [ "$comp" = pull-only ]; then images_only=true; fi
expect=${AB_EXPECT_EXIT:-0}
case "$expect" in '' | *[!0-9]*)
  echo "ERROR: AB_EXPECT_EXIT=${expect} is not an exit code." >&2
  exit 2
  ;;
esac
if [ $# -eq 2 ]; then
  work=$2
  mkdir -p "$work"
else
  work=$(mktemp -d "${TMPDIR:-/tmp}/og-ab.XXXXXX")
fi
work=$(cd "$work" && pwd)
for d in install a b og.before; do
  if [ -e "${work}/${d}" ]; then
    echo "ERROR: ${work}/${d} exists; give a WORK_DIR without install, a, b and og.before." >&2
    exit 2
  fi
done

OG=${OG:-${ROOT}/bin/og}
ENGINE=${CONTAINER_ENGINE:-docker}
uid=$(id -u)
allow=${AB_ALLOW:-${ROOT}/tests/setup/install-manifest-allow.tsv}
export OG_DOWNLOADS=${OG_DOWNLOADS:-${work}/downloads}
mkdir -p "$OG_DOWNLOADS"
if [ -n "${AB_SEED:-}" ]; then
  [ -d "$AB_SEED" ] || { echo "ERROR: AB_SEED=${AB_SEED} is not a folder." >&2; exit 2; }
  AB_SEED=$(cd "$AB_SEED" && pwd)
  # Seeded files keep their owner: one that is not ours would read as a
  # file the component wrote as another user.
  if [ -n "$(find "$AB_SEED" ! -user "$uid" | head -n 1)" ]; then
    echo "ERROR: AB_SEED holds entries uid ${uid} does not own; run ab.sh as the seed's owner." >&2
    exit 2
  fi
fi

side_a=(env OG_SETUP=bash "${ROOT}/scripts/setup.sh" "${words[@]}")
if $bvb; then
  side_b=("${side_a[@]}")
else
  side_b=(env OG_SETUP=og OG_SETUP_SCRIPT="${ROOT}/scripts/setup.sh" "$OG" setup install "${words[@]}")
  # og setup prints its usage for any --help; only a real install verb names itself.
  help=$("$OG" setup install --help 2>&1) || help=""
  if [[ "$help" != *"og setup install"* ]]; then
    echo "ERROR: side B runs ${OG} setup install, and that does not run here. ab.sh never runs bash in its place;" >&2
    echo "       build og from this checkout (scripts/setup.sh --og), or pass --bash-vs-bash to compare bash with bash." >&2
    exit 2
  fi
  # A flag og does not run goes back to setup.sh: side B would be bash too.
  if ! "$OG" setup ported "${words[0]}" >/dev/null 2>&1; then
    echo "ERROR: og does not run ${words[0]} (og setup ported ${words[0]}): side B would hand it back to setup.sh, so both sides would be bash." >&2
    echo "       Pass --bash-vs-bash to compare bash with bash." >&2
    exit 2
  fi
fi

manifest() { "$OG" dev install-manifest "$@"; }

# take NAME DIR: the manifest of DIR into WORK/NAME.tsv. Its messages go to
# WORK/NAME.manifest.err, shown when it fails (an unreadable file, say).
take() {
  manifest "$2" >"${work}/$1.tsv" 2>"${work}/$1.manifest.err" || {
    echo "ERROR: og dev install-manifest $2 failed (${work}/$1.manifest.err):" >&2
    sed 's/^/       /' "${work}/$1.manifest.err" >&2
    exit 2
  }
}

# images: every reference on the engine with the full id of its image, one
# per line, sorted: each tag NAME:TAG and each digest reference
# NAME@sha256:HEX; "unavailable" without an engine.
images() {
  "$ENGINE" image ls --digests --no-trunc --format '{{.Repository}}\t{{.Tag}}\t{{.Digest}}\t{{.ID}}' 2>/dev/null \
    | awk -F'\t' '$1 != "" && $1 != "<none>" {
        if ($2 != "" && $2 != "<none>") print $1 ":" $2 "\t" $4
        if ($3 != "" && $3 != "<none>") print $1 "@" $3 "\t" $4
      }' | LC_ALL=C sort -u \
    || echo unavailable
}

# seed DIR: copy the seed into DIR so in-place writes stay on this side.
seed() {
  [ -n "${AB_SEED:-}" ] || return 0
  if cp --version >/dev/null 2>&1; then
    cp -pR --reflink=auto "${AB_SEED}/." "$1/"
  else
    cp -cpR "${AB_SEED}/." "$1/" 2>/dev/null || { rm -rf "$1" && mkdir "$1" && cp -pR "${AB_SEED}/." "$1/"; }
  fi
}

# seed_links DIR: every link in the seed copy DIR must resolve inside DIR.
# A link to elsewhere (an absolute link into the source seed, say) would
# carry an installer's write out of this side: to the seed, and so to
# side B. Links are not rewritten; the run stops and names each one.
seed_links() {
  [ -n "${AB_SEED:-}" ] || return 0
  local root link to bad=0
  root=$(cd "$1" && pwd -P)
  while IFS= read -r -d '' link; do
    # Keep trailing newlines in the name. -n omits the output delimiter.
    to=$(readlink -fn -- "$link" 2>/dev/null && printf x) || to=
    to=${to%x}
    case "$to" in
      "$root" | "$root"/*) ;;
      *)
        echo "ERROR: seed link ${link#"$1"/} -> $(readlink -- "$link") does not resolve inside this side's copy of the seed${to:+ (it resolves to ${to})}; a write through it would change the seed. Make it a relative link inside AB_SEED." >&2
        bad=1
        ;;
    esac
  done < <(find "$1" -type l -print0)
  return "$bad"
}

# named REF: whether side A's log names REF whole: not inside a longer tag,
# and not after a registry or folder name, which a slash would join to it.
named() {
  awk -v t="$1" '
    {
      s = $0; off = 0
      while ((i = index(s, t)) > 0) {
        a = (off + i > 1) ? substr($0, off + i - 1, 1) : ""
        b = substr($0, off + i + length(t), 1)
        if (a !~ "[[:alnum:]_./-]" && b !~ "[[:alnum:]_./-]") { found = 1; exit }
        off += i; s = substr(s, i + 1)
      }
    }
    END { exit !found }' "${work}/a.log"
}

# digest_refs: each digest reference side A's log prints, as NAME@sha256:HEX
# (a NAME:TAG@sha256:HEX loses its tag, as the engine keeps it).
digest_refs() {
  grep -oE '[[:alnum:]][[:alnum:]_./:-]*@sha256:[0-9a-f]{64}' "${work}/a.log" |
    while IFS= read -r ref; do
      name=${ref%@sha256:*} last=${ref%@sha256:*}
      last=${last##*/}
      [[ "$last" == *:* ]] && name=${name%:*}
      printf '%s@sha256:%s\n' "$name" "${ref##*@sha256:}"
    done | LC_ALL=C sort -u || true
}

# own_images: the versions.env variables of the images the component pulls
# (og setup flags --long); the image and base runs include all images in
# versions.env except those marked optional.
own_images() {
  if [ "$comp" = pull-only ] || [ "$comp" = no-clinical-data ]; then
    awk -F= '/^[A-Z0-9_]+_IMAGE=/ && !/# optional/ { print $1 }' "${ROOT}/versions.env" 2>/dev/null || true
  else
    "$OG" setup flags --long 2>/dev/null | awk -F'\t' -v f="${words[0]}" '$1 == f { n = split($4, v, /[, ]+/); for (i = 1; i <= n; i++) if (v[i] != "") print v[i] }' || true
  fi
}

# pinned_tags: the localhost/pgp-pinned/ tag setup's pinned_tag gives each
# digest reference side A's log prints, and each digest versions.env pins
# for one of the component's own images, which setup pins without a word
# when the image is there already.
pinned_tags() {
  local v ref name last
  {
    grep -oE '[[:alnum:]][[:alnum:]_./:-]*@sha256:[0-9a-f]{64}' "${work}/a.log" || true
    if [ -f "${ROOT}/versions.env" ]; then
      for v in $(own_images); do
        grep -E "^${v}=" "${ROOT}/versions.env" | grep -oE '[[:alnum:]][[:alnum:]_./:-]*@sha256:[0-9a-f]{64}' || true
      done
    fi
  } | while IFS= read -r ref; do
    name=${ref%@sha256:*} last=${ref%@sha256:*}
    last=${last##*/}
    [[ "$last" == *:* ]] && name=${name%:*}
    printf 'localhost/pgp-pinned/%s:sha256-%s\n' "${name//:/-}" "${ref##*@sha256:}"
  done | LC_ALL=C sort -u
}

# undo_images: put the engine's references back as they were before side A,
# for those side A changed, so side B starts where side A started and must
# pull and pin the same images again. Each reference side A added, moved to
# another image or removed is compared, from the image lists before and
# after side A. One is side A's when its log names it: a tag by its full
# NAME:TAG (never the image name alone), a digest reference by
# NAME@sha256:HEX, a pinned tag by the digest reference that gives it, as
# setup.sh's pinned_tag does, or by a digest versions.env pins for one of
# the component's own images. A digest reference is side A's too when one
# of side A's tags of the same NAME points at its image (a pull by tag adds
# both). Any other change is another job's and is left alone. A reference
# side A added goes; one it moved or removed is tagged again onto the image
# it had. ab.sh stops when a reference of side A's cannot be put back.
undo_images() {
  local digests pinned ref id old sign n=0 m=0 bad=""
  digests=$(digest_refs)
  pinned=$(pinned_tags)
  LC_ALL=C comm -3 "${work}/a.before.images" "${work}/a.images" \
    | awk -F'\t' '{ if ($1 != "") print "-\t" $1 "\t" $2; else print "+\t" $2 "\t" $3 }' >"${work}/a.changed"
  : >"${work}/a.owned"
  while IFS=$'\t' read -r sign ref id; do
    case "$ref" in
      */pgp-pinned/*:sha256-*) grep -qxF -- "$ref" <<<"$pinned" || continue ;;
      *@sha256:*) grep -qxF -- "$ref" <<<"$digests" || continue ;;
      *) named "$ref" || continue ;;
    esac
    printf '%s\t%s\t%s\n' "$sign" "$ref" "$id" >>"${work}/a.owned"
  done <"${work}/a.changed"
  # A digest reference of an image one of side A's own tags of that name points at.
  awk -F'\t' '
    FILENAME == ARGV[1] { if ($1 == "+" && $2 !~ /@sha256:/) { n = $2; sub(/:[^:\/]*$/, "", n); tag[n "\t" $3] = 1 } next }
    $1 == "+" && $2 ~ /@sha256:/ { n = $2; sub(/@sha256:.*/, "", n); if ((n "\t" $3) in tag) print }
  ' "${work}/a.owned" "${work}/a.changed" >"${work}/a.owned.digests"
  LC_ALL=C sort -u -o "${work}/a.owned" "${work}/a.owned" "${work}/a.owned.digests"
  # Tags first: a digest reference may go with its image's last tag.
  while IFS=$'\t' read -r ref; do
    old=$(awk -F'\t' -v r="$ref" '$1 == r { print $2 }' "${work}/a.before.images")
    if [ -n "$old" ]; then
      "$ENGINE" tag "$old" "$ref" >/dev/null 2>&1 && m=$((m + 1))
    elif "$ENGINE" rmi "$ref" >/dev/null 2>&1; then
      n=$((n + 1))
    fi
  done < <(cut -f2 "${work}/a.owned" | LC_ALL=C sort -u | awk '{ print ($0 ~ /@sha256:/ ? 1 : 0) "\t" $0 }' | LC_ALL=C sort -k1,1n -s | cut -f2)
  echo "   removed ${n} image reference(s) side A added, for side B to add again"
  if [ "$m" -gt 0 ]; then echo "   put back ${m} image reference(s) side A moved or removed"; fi
  # Each of side A's references must be as it was before side A.
  images >"${work}/a.undone.images"
  while IFS= read -r ref; do
    [ "$(awk -F'\t' -v r="$ref" '$1 == r' "${work}/a.before.images")" = "$(awk -F'\t' -v r="$ref" '$1 == r' "${work}/a.undone.images")" ] || bad+=" ${ref}"
  done < <(cut -f2 "${work}/a.owned" | LC_ALL=C sort -u)
  if [ -n "$bad" ]; then
    echo "ERROR: cannot put back the image reference(s) side A changed:${bad}; side B would not start where side A started." >&2
    exit 2
  fi
}

# delta SIDE: what the side changed in the image list, "+" added and "-"
# removed; another job on the machine may change it too, but only while a
# side runs.
delta() {
  LC_ALL=C comm -3 "${work}/$1.before.images" "${work}/$1.images" \
    | awk -F'\t' '{ if ($1 != "") print "-\t" $1 "\t" $2; else print "+\t" $2 "\t" $3 }' >"${work}/$1.images.delta"
}

# owners_probe DIR: nothing when a file in DIR keeps the owner it is given,
# else why the foreign-files check cannot fail there. A probe file gets
# another group (as root, another owner) and is read back: a volume that
# ignores owners, such as a macOS volume mounted "noowners", takes the
# change and still shows every file as ours.
owners_probe() {
  local f g="" x rc=0
  f=$(mktemp "$1/.ab-owners.XXXXXX")
  if [ "$uid" = 0 ]; then
    { chown 65534 "$f" && [ -n "$(find "$f" -user 65534)" ]; } 2>/dev/null || rc=1
  else
    for x in $(id -G); do
      if [ "$x" != "$(id -g)" ]; then g=$x; break; fi
    done
    if [ -z "$g" ]; then
      rm -f "$f"
      echo "cannot tell whether this filesystem keeps file owners: uid ${uid} is in one group only"
      return 0
    fi
    { chgrp "$g" "$f" && [ -n "$(find "$f" -group "$g")" ]; } 2>/dev/null || rc=1
  fi
  rm -f "$f"
  if [ "$rc" -ne 0 ]; then echo "this filesystem does not keep file owners"; fi
}

# One run per checkout: each run snapshots bin/.og before side A and puts it
# back before side B, so a second run would snapshot or delete files the
# first one is using.
lock="${ROOT}/bin/.og.ab-lock"
mkdir -p "${ROOT}/bin"
if ! mkdir "$lock" 2>/dev/null; then
  echo "ERROR: another ab.sh run uses this checkout (${lock} exists, pid $(cat "${lock}/pid" 2>/dev/null || echo unknown)). Wait for it, run from another checkout, or remove the folder if no run is left." >&2
  exit 2
fi
# The trap comes first: a run that took the lock always gives it back.
trap 'rm -rf "$lock"' EXIT
echo $$ >"${lock}/pid"

# setup.sh builds og when it is missing or stale, and only the first of two
# runs would: build it before side A, so neither side does.
if ! "${ROOT}/rust/og.sh" check --required >/dev/null 2>&1; then
  echo "== og is missing or stale: rust/og.sh install first (log in ${work}/og-build.log)"
  "${ROOT}/rust/og.sh" install >"${work}/og-build.log" 2>&1 || {
    echo "ERROR: could not build og; read ${work}/og-build.log." >&2
    exit 2
  }
fi
og_dir="${ROOT}/bin/.og"
seed_tsv="${work}/seed.none.tsv"
if [ -n "${AB_SEED:-}" ]; then
  take seed.before "$AB_SEED"
  seed_tsv="${work}/seed.before.tsv"
else
  : >"$seed_tsv"
fi
# Both sides start from this bin/.og (og itself included), so side B cannot
# inherit a file side A added there.
if [ -d "$og_dir" ]; then cp -pR "$og_dir" "${work}/og.before"; fi
# og_restore: bin/.og as it was before side A.
og_restore() {
  rm -rf "$og_dir"
  if [ -d "${work}/og.before" ]; then cp -pR "${work}/og.before" "$og_dir"; fi
}

# Where WORK_DIR keeps no file owners, every file reads as ours and the
# foreign-files check cannot fail: it is skipped, and says why.
owners_why=$(owners_probe "$work")

for side in a b; do
  if [ "$side" = a ]; then cmd=("${side_a[@]}"); else cmd=("${side_b[@]}"); fi
  if [ "$side" = b ]; then
    undo_images
    og_restore
  fi
  images >"${work}/${side}.before.images"
  mkdir "${work}/install" "${work}/${side}.nxf"
  seed "${work}/install"
  seed_links "${work}/install" || exit 2
  # A user runs --pull-only with no folder.
  dir="${work}/install"
  if $images_only; then dir=""; fi
  echo "== side ${side}: ${cmd[*]}${dir:+ ${dir}}"
  start=$SECONDS
  rc=0
  NXF_HOME="${work}/${side}.nxf" "${cmd[@]}" ${dir:+"$dir"} >"${work}/${side}.log" 2>&1 || rc=$?
  echo "$rc" >"${work}/${side}.exit"
  echo "   exit ${rc} after $((SECONDS - start)) s"
  mv "${work}/install" "${work}/${side}"
  # A file the side left that is not ours (a container run without
  # --user): the next setup run as this user cannot rewrite or delete it.
  find "${work}/${side}" "${work}/${side}.nxf" ! -user "$uid" >"${work}/${side}.foreign" 2>&1 || true
  take "$side" "${work}/${side}"
  take "${side}.nxf" "${work}/${side}.nxf"
  images >"${work}/${side}.images"
  delta "$side"
  if [ -d "$og_dir" ]; then take "${side}.og" "$og_dir"; else echo none >"${work}/${side}.og.tsv"; fi
done

# Tree A must hold something the seed did not: a file or link that is not
# in the seed as it is, or a new folder. Otherwise the run proves nothing.
# In image-only mode, side A must pull an image and add a reference.
if $images_only; then
  added=$(grep -c '^+' "${work}/a.images.delta" || true)
  # Setup reports successful pulls. Another job can add an ID, and a pull
  # can add a reference to an ID already present under another name.
  pulled=$(awk '/^\[OK\] Docker images: [0-9]+ pulled,/ { n = $4 } END { print n + 0 }' "${work}/a.log")
  if [ "$added" -eq 0 ] || [ "$pulled" -eq 0 ]; then
    echo "ERROR: side A pulled no image (side A exit $(cat "${work}/a.exit"), ${added} reference(s) added): the compare would prove nothing; run on an engine that lacks some of versions.env's images, and read ${work}/a.log." >&2
    exit 2
  fi
  echo "   side A: ${added} image reference(s) added, ${pulled} image(s) pulled"
else
  new=$(awk -F'\t' '
    FILENAME == ARGV[1] { if (FNR > 2) { row[$0] = 1; if ($2 == "d") dir[$1] = 1 } next }
    FNR > 2 && !($0 in row) && !($2 == "d" && ($1 in dir)) { n++ }
    END { print n + 0 }' "$seed_tsv" "${work}/a.tsv")
  if [ "$new" -eq 0 ]; then
    echo "ERROR: tree A holds nothing the seed did not (side A exit $(cat "${work}/a.exit")): the compare would prove nothing; read ${work}/a.log." >&2
    exit 2
  fi
  echo "   tree A: ${new} entries the seed did not hold"
fi

red=0
check() { # NAME COMMAND...: run a check, print its verdict, keep its output.
  local name=$1 rc=0
  shift
  "$@" >"${work}/check.${name}.txt" 2>&1 || rc=$?
  if [ "$rc" -eq 0 ]; then
    echo "[OK]   ${name}"
  else
    red=$((red + 1))
    echo "[RED]  ${name} (${work}/check.${name}.txt):"
    awk '!/^#/ && n++ < 20 {print "         " $0}' "${work}/check.${name}.txt"
  fi
}
# shellcheck disable=SC2329  # called through check
same_file() { cmp "$1" "$2" || { diff "$1" "$2" | head -n 20; return 1; }; }
# shellcheck disable=SC2329  # called through check
side_a_exit() {
  local got
  got=$(cat "${work}/a.exit")
  [ "$got" = "$expect" ] || { echo "side A exited ${got}, not ${expect} (AB_EXPECT_EXIT); read ${work}/a.log"; return 1; }
}
# shellcheck disable=SC2329  # called through check
no_foreign() {
  local side rc=0
  for side in a b; do
    if [ -s "${work}/${side}.foreign" ]; then
      echo "side ${side} left entries uid ${uid} does not own:"
      head -n 20 "${work}/${side}.foreign"
      rc=1
    fi
  done
  return "$rc"
}

check side-a-exit side_a_exit
check exit-codes same_file "${work}/a.exit" "${work}/b.exit"
check tree manifest --compare "${work}/a.tsv" "${work}/b.tsv" --allow "$allow"
check nxf-home manifest --compare "${work}/a.nxf.tsv" "${work}/b.nxf.tsv" --allow "$allow"
check logs manifest --compare-logs "${work}/a.log" "${work}/b.log"
check images same_file "${work}/a.images.delta" "${work}/b.images.delta"
check bin-og same_file "${work}/a.og.tsv" "${work}/b.og.tsv"
skipped=""
if [ -n "$owners_why" ]; then
  skipped=foreign-files
  echo "[SKIP] foreign-files: ${owners_why}"
else
  check foreign-files no_foreign
fi
if [ -n "${AB_SEED:-}" ]; then
  take seed.after "$AB_SEED"
  check seed-unchanged manifest --compare "${work}/seed.before.tsv" "${work}/seed.after.tsv"
fi
grep '^ALLOWED' "${work}/check.tree.txt" "${work}/check.nxf-home.txt" 2>/dev/null | sed 's/^/         /' || true

# The control. In image-only mode, side B's image list less one image it
# added must turn the images compare red. Otherwise one flipped bit in a
# file the component wrote in tree B must turn the tree compare red.
if $images_only; then
  line=$(grep -m 1 '^+' "${work}/b.images.delta" || true)
  tag=$(printf '%s\n' "$line" | cut -f 2)
  ctl=0
  if [ -n "$line" ]; then
    grep -vxF -- "$line" "${work}/b.images.delta" >"${work}/b.images.control" || true
    same_file "${work}/a.images.delta" "${work}/b.images.control" >"${work}/check.control.txt" 2>&1 || ctl=$?
  fi
  if [ -z "$line" ] || [ "$ctl" -eq 0 ] || ! grep -qF -- "$tag" "${work}/check.control.txt"; then
    echo "ERROR: side B's image list less one image it added did not turn the images compare red${tag:+ (${tag})}: the compare cannot fail." >&2
    exit 2
  fi
  echo "[OK]   control: side B's image list less ${tag} is red"
else
  control_args=(--control "${work}/b.tsv" --allow "$allow")
  # With no seed there is nothing to leave out.
  if [ -n "${AB_SEED:-}" ]; then control_args+=(--not-in "$seed_tsv"); fi
  path=$(manifest "${control_args[@]}") || {
    echo "ERROR: tree B has no file the component wrote that is compared byte for byte, to plant the control in." >&2
    exit 2
  }
  # The installer may have created a hard link. Give B its own copy before the flip.
  # printf -v keeps a trailing newline in the name, which $( ) would strip.
  printf -v rel '%b' "$path"
  real="${work}/b/${rel}"
  # A short name beside it: a 255-byte name plus a suffix would be too long.
  copy=$(mktemp "${real%/*}/.ab-copy.XXXXXX")
  if ! cp -p "$real" "$copy" || ! mv -f "$copy" "$real"; then
    rm -f "$copy"
    echo "ERROR: could not give tree B its own copy of ${path}; flipping a hard-linked file could change another tree." >&2
    exit 2
  fi
  # A read-only file gets owner write for each flip only, so tree B keeps its
  # mode and the compare sees one difference, the content.
  flip() {
    if [ -w "$real" ]; then
      manifest --flip "${work}/b" "$path" >/dev/null
    else
      chmod u+w "$real"
      manifest --flip "${work}/b" "$path" >/dev/null
      chmod u-w "$real"
    fi
  }
  flip
  take b.control "${work}/b"
  crc=0
  manifest --compare "${work}/a.tsv" "${work}/b.control.tsv" --allow "$allow" >"${work}/check.control.txt" || crc=$?
  flip
  if [ "$crc" -ne 1 ] || ! grep -qF "DIFF	content	${path}	" "${work}/check.control.txt"; then
    echo "ERROR: one flipped bit in ${path} did not turn the compare red (exit ${crc}): the compare cannot fail." >&2
    exit 2
  fi
  echo "[OK]   control: one flipped bit in ${path} is red, and restored"
fi

if $bvb; then label="bash vs bash (no og side ran)"; else label="bash vs og"; fi
if [ "$red" -eq 0 ]; then
  echo "[OK] ${comp}, ${label}: every check is green${skipped:+, ${skipped} skipped}. Files: ${work}"
  exit 0
fi
echo "[FAIL] ${comp}, ${label}: ${red} check(s) red${skipped:+, ${skipped} skipped}. Files: ${work}"
exit 1
