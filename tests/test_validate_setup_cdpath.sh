#!/usr/bin/env bash
# scripts/validate-setup.sh finds its checkout whatever CDPATH says, and in a
# checkout whose name ends in a newline. With CDPATH naming the checkout, a
# relative `cd scripts/..` prints the folder it went to, and `pwd` prints it
# again: the root then held two lines and bin/og read as missing. Command
# substitution also strips every trailing newline, so the root is taken with
# a sentinel after it. Runs with the Bash 3.2 shipped on macOS; no og build.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
scratch=$(mktemp -d "${TMPDIR:-/tmp}/validate-cdpath.XXXXXX")
trap 'rm -rf "$scratch"' EXIT
scratch=$(cd "$scratch" && pwd)
unset OG PGP_ROOT

# checkout NAME: a copy of the wrapper with a fake og that prints PGP_ROOT.
checkout() {
  mkdir -p "$1/scripts" "$1/bin"
  cp "$root/scripts/validate-setup.sh" "$1/scripts/"
  cat > "$1/bin/og" <<'OG'
#!/usr/bin/env bash
if [ "$1" = version ]; then exit 0; fi
printf '%s|' "$PGP_ROOT"
OG
  chmod +x "$1/bin/og"
}

failed=0
# run NAME DIR CDPATH: run the wrapper by its relative path from DIR.
run() {
  local got
  got=$(cd "$2" && CDPATH=$3 "${BASH:-bash}" scripts/validate-setup.sh 2>&1) || true
  if [ "$got" != "$2|" ]; then
    printf 'FAIL: %s: PGP_ROOT was %q, expected %q\n' "$1" "$got" "$2|" >&2
    failed=1
  else
    echo "ok:   $1"
  fi
}

repo="$scratch/a checkout"
checkout "$repo"
run "no CDPATH" "$repo" ""
run "CDPATH names the checkout" "$repo" "$repo"
run "CDPATH names the checkout and ." "$repo" "$repo:."

nl="$scratch/ends in a newline"$'\n'
checkout "$nl"
run "a checkout name that ends in a newline" "$nl" "$nl"
exit "$failed"
