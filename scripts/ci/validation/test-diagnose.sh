#!/usr/bin/env bash
set -euo pipefail
v=scripts/ci/validation
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
id=hla-second-caller-1-bash
report() { bash "$v/diagnose.sh" "$id" 1 "$d/err" "$d/log"; }
: > "$d/log"
printf '%s\n' 'ignored private line' 'fake_id /private/file: No such file or directory' > "$d/err"
[[ $(report) == "command=$id.sh exit=1 stderr=No such file or directory" ]]
printf '%s\n' '::error::example token /private/file also-private' > "$d/err"
[[ $(report) == "command=$id.sh exit=1 stderr=[redacted]" ]]
printf '%s\n' '+ scripts/08-hla-typing.sh fake_id' 'private /tmp/x Connection reset' '+ exit 125' > "$d/log"
[[ $(report) == 'command=08-hla-typing.sh exit=125 stderr=Connection reset' ]]
printf '%s\n' '+ scripts/untracked-private.sh anything' '+ exit 3' > "$d/log"
[[ $(report) == "command=$id.sh exit=1 stderr=[redacted]" ]]
if bash "$v/diagnose.sh" unknown 3 "$d/err" "$d/log"; then exit 1; fi
echo 'Diagnostic redaction passed.'
