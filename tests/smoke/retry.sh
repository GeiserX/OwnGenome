# shellcheck shell=sh
# retry CMD...: run CMD until it succeeds, at most RETRY_TRIES times (default
# 5), RETRY_WAIT seconds apart (default 10). For an outside download with no
# retry flag of its own (busybox wget, gh release download, git clone, a read
# over https by htslib): one 503 from GitHub, Zenodo, EBI or Google must not
# fail a smoke row or a fixture download and restart a run. CMD must start
# over cleanly on each try: wget -O, gh --clobber, and a redirect inside
# sh -c do; a redirect of the retry call itself would not.
# POSIX sh: the smoke rows source it in their image as /smoke/retry.sh, and
# scripts/ci/image-smoke.sh and fixture-download.sh source it with bash.
retry() {
  _retry_n=1
  while ! "$@"; do
    if [ "$_retry_n" -ge "${RETRY_TRIES:-5}" ]; then
      echo "retry: $1 failed ${_retry_n} times; giving up" >&2
      return 1
    fi
    echo "retry: $1 failed (try ${_retry_n} of ${RETRY_TRIES:-5}); again in ${RETRY_WAIT:-10} s" >&2
    _retry_n=$((_retry_n + 1))
    sleep "${RETRY_WAIT:-10}"
  done
}
