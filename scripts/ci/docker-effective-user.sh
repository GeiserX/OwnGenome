#!/usr/bin/env bash
# Read the effective user from a generated Nextflow CI wrapper without executing it.
set -euo pipefail

# shellcheck disable=SC2016  # awk source, not shell expansions
DOCKER_OPTIONS=${1-} LC_ALL=C awk '
  function fail(message) {
    print "ERROR: " message " in Docker options" > "/dev/stderr"
    exit 2
  }
  function emit(raw, word, dynamic,    name, equal, offset, letter) {
    if (prefix < 2) {
      if (dynamic || word != (prefix == 0 ? "docker" : "run") &&
          !(prefix == 1 && word == "create")) fail("expected docker run or docker create")
      prefix++
      return
    }
    if (pending) {
      if (pending == "user") user = word
      pending = ""
      return
    }
    if (word == "--" || substr(word, 1, 1) != "-" || word == "-") {
      if (dynamic) fail("expected a Docker option, got " raw)
      done = 1
      return
    }
    if (substr(word, 1, 2) == "--") {
      equal = index(word, "=")
      name = equal ? substr(word, 3, equal - 3) : substr(word, 3)
      if ((dynamic && (!equal || dynamic <= equal)) || !(name in arity))
        fail("unknown Docker option " raw)
      if (arity[name]) {
        if (!equal) pending = name
        else if (name == "user") user = substr(word, equal + 1)
      }
      return
    }
    # Each short flag before the first flag with a value stands on its own.
    # A value takes the rest of the group (with an optional leading "=")
    # or the next word. A boolean can also end the group with "=true/false".
    for (offset = 2; offset <= length(word); offset++) {
      letter = substr(word, offset, 1)
      if ((dynamic && dynamic <= offset) || !(letter in short_name))
        fail("unknown Docker option -" letter " in " raw)
      name = short_name[letter]
      equal = substr(word, offset + 1, 1) == "="
      if (arity[name]) {
        if (offset == length(word)) pending = name
        else if (name == "user") user = substr(word, offset + 1 + equal)
        break
      }
      if (equal) break
    }
  }
  function literal(c) {
    # The guard compares the user with Bash variable references. A dollar
    # protected by single quotes or a backslash must not match a reference.
    word = word (c == "$" ? "\\" c : c)
  }
  BEGIN {
    values = "add-host annotation attach blkio-weight blkio-weight-device cap-add cap-drop "
    values = values "cgroup-parent cgroupns cidfile cpu-count cpu-percent cpu-period cpu-quota cpu-rt-period cpu-rt-runtime cpu-shares cpus cpuset-cpus cpuset-mems "
    values = values "detach-keys device device-cgroup-rule device-read-bps device-read-iops device-write-bps device-write-iops dns dns-option dns-opt dns-search domainname "
    values = values "entrypoint env env-file expose gpus group-add health-cmd health-interval health-retries health-start-interval health-start-period health-timeout hostname "
    values = values "io-maxbandwidth io-maxiops ip ip6 ipc isolation kernel-memory label label-file link link-local-ip log-driver log-opt mac-address memory memory-reservation memory-swap memory-swappiness "
    values = values "mount name net net-alias network network-alias oom-score-adj pid pids-limit platform publish pull restart runtime security-opt shm-size stop-signal stop-timeout storage-opt sysctl tmpfs ulimit user userns uts volume volume-driver volumes-from workdir"
    n = split(values, names, " ")
    for (i = 1; i <= n; i++) arity[names[i]] = 1
    n = split("disable-content-trust init interactive no-healthcheck oom-kill-disable privileged publish-all quiet read-only rm sig-proxy tty detach use-api use-api-socket", names, " ")
    for (i = 1; i <= n; i++) arity[names[i]] = 0
    n = split("a:attach c:cpu-shares d:detach e:env h:hostname i:interactive l:label m:memory p:publish P:publish-all q:quiet t:tty u:user v:volume w:workdir", names, " ")
    for (i = 1; i <= n; i++) short_name[substr(names[i], 1, 1)] = substr(names[i], 3)

    text = ENVIRON["DOCKER_OPTIONS"]
    sq = sprintf("%c", 39)
    dq = sprintf("%c", 34)
    bt = sprintf("%c", 96)
    n = length(text)
    start = 1
    for (i = 1; i <= n && !done; i++) {
      c = substr(text, i, 1)
      following = substr(text, i + 1, 1)
      delimiter = close_at[depth]
      # Substitutions are opaque. Track their delimiters to find the end of
      # the word, then copy their source without looking at their contents.
      if (c == "\\" && delimiter != sq) {
        if (i == n) fail("trailing escape")
        if (delimiter != dq || following == dq || following == "\\" ||
            following == "$" || following == bt || following == "\n") {
          if (!opaque && following != "\n") literal(following)
          i++
          continue
        }
      }
      if (c == delimiter || (delimiter == "ansi" && c == sq)) {
        if (depth-- == opaque) {
          word = word substr(text, expansion, i - expansion + 1)
          opaque = 0
        }
        continue
      }
      # ANSI-C quotes interpret backslash escapes but contain no other
      # quote or substitution syntax. The escape and closing quote are
      # handled above, and the original spelling is kept for Bash.
      if (delimiter == sq || delimiter == "ansi") {
        if (!opaque) literal(c)
        continue
      }
      if ((c == "$" && (following == "(" || following == "{" ||
          (delimiter != dq && (following == sq || following == dq)))) || c == bt ||
          (delimiter != dq && (c == "<" || c == ">") && following == "(")) {
        if (!opaque) {
          opaque = depth + 1
          expansion = i
          if (!dynamic) dynamic = length(word) + 1
        }
        if (c == bt) close_at[++depth] = bt
        else if (following == "(") close_at[++depth] = ")"
        else if (following == "{") close_at[++depth] = "}"
        else close_at[++depth] = (following == sq ? "ansi" : dq)
        if (c != bt) i++
        continue
      }
      if (delimiter != dq && (c == sq || c == dq)) {
        close_at[++depth] = c
        continue
      }
      if (delimiter == ")" && c == "(") { close_at[++depth] = ")"; continue }
      if (opaque) continue
      if (!depth && c ~ /[[:space:]]/) {
        if (i > start) emit(substr(text, start, i - start), word, dynamic)
        start = i + 1
        word = ""
        dynamic = 0
      } else {
        if (c == "$" && !dynamic && following ~ /[[:alnum:]_@*#?$!-]/)
          dynamic = length(word) + 1
        word = word c
      }
    }
    if (depth && !done) fail("unclosed quote or substitution")
    if (!done && n >= start) emit(substr(text, start), word, dynamic)
    if (pending) fail("missing value for " pending)
    print user
  }
'
