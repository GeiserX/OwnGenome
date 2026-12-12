#!/usr/bin/env bash
# Never send arbitrary stderr, paths or arguments to the hosted log.
set -euo pipefail
v=$(dirname "$0")
name=$1 rc=$2 err=$3 log=$4
awk -F'\t' -v name="$name" 'NR>1 && $1==name {ok=1} END {exit !ok}' "$v/resources.tsv" || exit 1
[[ $name =~ ^[a-zA-Z0-9_-]+$ && $rc =~ ^-?[0-9]{1,3}$ ]] || exit 1
cmd=$name.sh
line=''
if [[ -s $err ]]; then line=$(tail -n 1 "$err" | tail -c 4096); fi
# run_step merges child stderr into its transcript. Select a failed command
# only by an exact script name tracked in this checkout.
if [[ -s $log ]]; then
  read -r step code < <(awk '
    /^\+ scripts\/[a-zA-Z0-9_.-]+\.sh( |$)/ {sub(/^scripts\//,"",$2); current=$2}
    /^\+ exit [0-9]+$/ {
      if (current && $3!=0) {step=current; code=$3}
      current=""
    }
    END {print step,code}
  ' "$log")
  if [[ $step =~ ^[[:alnum:]_-]+\.sh$ && -f scripts/$step && $code =~ ^[1-9][0-9]{0,2}$ ]]; then
    cmd=$step; rc=$code
    line=$(awk -v script="scripts/$step" -v code="$code" '
      /^\+ scripts\// {take=($2==script)}
      /^\+ exit / {if (take && $3==code) msg=prev; take=0}
      {prev=$0}
      END {print msg}' "$log" | tail -c 4096)
  fi
fi
case $line in
  *'No such file or directory'*) msg='No such file or directory' ;;
  *'Permission denied'*) msg='Permission denied' ;;
  *'No space left on device'*) msg='No space left on device' ;;
  *'Connection reset'*) msg='Connection reset' ;;
  *'Could not resolve host'*) msg='Could not resolve host' ;;
  *'timed out'*|*'Timeout'*) msg='Timed out' ;;
  *'command not found'*) msg='command not found' ;;
  *'unexpected end of file'*) msg='unexpected end of file' ;;
  *'Too Many Requests'*) msg='Too Many Requests' ;;
  *'Bad Gateway'*) msg='Bad Gateway' ;;
  *'Killed'*) msg='Killed' ;;
  '') msg='[empty]' ;;
  *) msg='[redacted]' ;;
esac
printf 'command=%s exit=%s stderr=%s\n' "$cmd" "$rc" "$msg"
