#!/usr/bin/env bash
# Every module writes a versions.yml that is YAML: the process name, then its
# "tool: version" lines, and nothing else.
#
# Nextflow takes the common indent off a script block after it fills in the
# ${...} values. A value with text at column 0 (a helper file's .text) leaves
# no common indent, so the indented end mark of a "<<-" heredoc no longer ends
# it, and the rest of the script goes into versions.yml. Such a block needs
# printf.
#
# Each script and stub block of each .nf file is rendered here as Nextflow
# renders it, and its versions.yml command runs alone.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

# blocks OUTDIR FILE...: one OUTDIR/<n>.sh for each versions.yml command, and
# "<n> TAB FILE:LINE" of its block on stdout.
blocks() {
  local out=$1
  shift
  awk -v out="$out" '
  function die(m) { print file ": " m > "/dev/stderr"; exit 1 }
  # The value of ${e}: two lines at column 0 for a file read with .text.
  function value(e) {
    if (e == "task.process" || e == "process_name") return "PROC"
    return (e in column0) ? "one\ntwo" : "value"
  }
  # Groovy escapes and ${...} of a triple-quoted GString.
  function fill(s,   o, i, n, c, j, depth) {
    o = ""; n = length(s)
    for (i = 1; i <= n; i++) {
      c = substr(s, i, 1)
      if (c == "\\") {
        i++; c = substr(s, i, 1)
        o = o (c == "n" ? "\n" : c == "t" ? "\t" : c == "\n" ? "" : c)
      } else if (substr(s, i, 2) == "${") {
        depth = 1
        for (j = i + 2; j <= n && depth; j++) {
          c = substr(s, j, 1)
          if (c == "{") depth++
          if (c == "}") depth--
        }
        if (depth) die("a ${ with no end in the block at line " line)
        o = o value(substr(s, i + 2, j - i - 3)); i = j - 1
      } else o = o c
    }
    return o
  }
  function block(s,   k, L, i, w, margin, mark, script) {
    k = split(s, L, "\n"); margin = -1
    for (i = 1; i <= k; i++) {
      if (L[i] !~ /[^ \t]/) continue
      match(L[i], /^[ \t]*/)
      if (margin < 0 || RLENGTH < margin) margin = RLENGTH
    }
    for (i = 1; i <= k; i++) L[i] = substr(L[i], margin + 1)
    for (i = 1; i <= k; i++) {
      if (L[i] !~ />[ ]*versions\.yml/) continue
      script = L[i] "\n"; mark = ""
      if (match(L[i], /<<-?[A-Z_]+/)) {
        mark = substr(L[i], RSTART, RLENGTH); sub(/^<<-?/, "", mark)
        while (i < k) { i++; script = script L[i] "\n"; if (L[i] == mark) break }
      }
      n_out++
      printf "%s", script > (out "/" n_out ".sh"); close(out "/" n_out ".sh")
      print n_out "\t" file ":" line
    }
  }
  function flush_file(   rest, a, b, q, e, body, m, name) {
    split("", column0)
    m = split(text, T, "\n")
    for (a = 1; a <= m; a++)
      if (T[a] ~ /^ *def [A-Za-z_]+ = file\(.*\)\.text$/) {
        name = T[a]; sub(/^ *def /, "", name); sub(/ .*/, "", name); column0[name] = 1
      }
    rest = text; line = 1
    for (;;) {
      a = index(rest, "\"\"\""); b = index(rest, "\047\047\047")
      if (!a && !b) break
      q = (a && (!b || a < b)) ? "\"\"\"" : "\047\047\047"
      if (q != "\"\"\"") a = b
      line += gsub(/\n/, "\n", rest) - lines_from(substr(rest, a))
      rest = substr(rest, a + 3); e = index(rest, q)
      if (!e) die("a block with no end at line " line)
      body = substr(rest, 1, e - 1)
      if (body ~ />[ ]*versions\.yml/) block(q == "\"\"\"" ? fill(body) : body)
      line += lines_from(body); rest = substr(rest, e + 3)
    }
  }
  function lines_from(s) { return gsub(/\n/, "\n", s) }
  FNR == 1 { if (NR > 1) flush_file(); text = ""; file = FILENAME }
  { text = text $0 "\n" }
  END { flush_file() }' "$@"
}

# is_versions FILE: the process name, then one or more "tool: version" lines.
# A version that starts with a quote ends with it.
is_versions() {
  awk '
  NR == 1 { if ($0 != "\"PROC\":") bad = 1; next }
  !/^    [A-Za-z0-9_.-]+: ("[^"\\]*"|\047[^\047]*\047|[^ "\047][^ ]*( [^ :#]+)*)$/ { bad = 1 }
  END { exit (bad || NR < 2) }' "$1"
}

# check DIR FILE...: prints one line per block whose versions.yml is wrong.
check() {
  local dir=$1 n at
  shift
  mkdir "$dir"
  blocks "$dir" "$@" > "${dir}/list"
  while IFS=$'\t' read -r n at; do
    mkdir "${dir}/${n}"
    (cd "${dir}/${n}" && PATH="${WORK}/bin:${PATH}" og_tree=t REPORTED=1 bash "../${n}.sh" > /dev/null 2>&1) || true
    is_versions "${dir}/${n}/versions.yml" 2> /dev/null || echo "$at"
  done < "${dir}/list"
}

# The tools that report their own version.
mkdir "${WORK}/bin"
printf '#!/bin/sh\necho 2.30\n' > "${WORK}/bin/minimap2"
printf '#!/bin/sh\necho "samtools 1.23"\n' > "${WORK}/bin/samtools"
printf '#!/bin/sh\necho "TelomereHunter2 1.0"\n' > "${WORK}/bin/telomerehunter2"
printf '#!/bin/sh\necho "og 1.0"\n' > "${WORK}/bin/og"
chmod +x "${WORK}"/bin/*

# Controls: the check must refuse the fault and accept both sound forms.
control() { # control NAME LINE...: a module whose script block has these lines
  local name=$1
  shift
  {
    printf '    def helper = file("x.awk", checkIfExists: true).text\n    """\n'
    printf '%s\n' "$@"
    printf '    """\n'
  } > "${WORK}/${name}.nf"
}
# shellcheck disable=SC2016  # Groovy's values, not the shell's
HEREDOC=('    cat <<-END_VERSIONS > versions.yml' '    "${task.process}":' '        awk: ${v}' '    END_VERSIONS')
# shellcheck disable=SC2016  # Groovy's values, not the shell's
PRINTF='    printf '\''"%s":\\n    awk: %s\\n'\'' "${task.process}" "${v}" > versions.yml'
# shellcheck disable=SC2016  # Groovy's values, not the shell's
HELPER='${helper}'
control bad "$HELPER" "${HEREDOC[@]}"
control heredoc '    true' "${HEREDOC[@]}"
control printf "$HELPER" "$PRINTF"
control quoted "$HELPER" "${PRINTF/awk: %s/awk: \"%s\"}"
control unclosed "$HELPER" "${PRINTF/awk: %s/awk: \"%s}"
GOT=$(cd "$WORK" && check "${WORK}/c" bad.nf heredoc.nf printf.nf quoted.nf unclosed.nf | paste -sd' ' -)
if [ "$GOT" != "bad.nf:2 unclosed.nf:2" ]; then
  echo "FAIL: control: expected only bad.nf:2 and unclosed.nf:2, got: ${GOT:-nothing}"
  exit 1
fi
echo "PASS: control: a value at column 0 breaks the heredoc form and not the printf form"
echo "PASS: control: a quote with no end is refused, and a closed one is not"

cd "$REPO"
FILES=()
while IFS= read -r f; do FILES+=("$f"); done < <(find main.nf modules workflows subworkflows -name '*.nf' 2> /dev/null | sort)
BAD=$(check "${WORK}/m" "${FILES[@]}")
SEEN=$(wc -l < "${WORK}/m/list" | tr -d ' ')
# No command may escape the reader of blocks.
WRITTEN=$(cat "${FILES[@]}" | grep -c '> *versions\.yml')
if [ "$SEEN" -eq 0 ] || [ "$SEEN" -ne "$WRITTEN" ]; then
  echo "FAIL: ${WRITTEN} commands write a versions.yml, and ${SEEN} were read"
  exit 1
fi
if [ -n "$BAD" ]; then
  echo "FAIL: versions.yml is not YAML from the block at:"
  printf '%s\n' "$BAD" | sed 's/^/  /'
  exit 1
fi
echo "PASS: ${SEEN} script and stub blocks write a sound versions.yml"
