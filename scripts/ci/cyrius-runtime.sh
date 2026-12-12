#!/usr/bin/env bash
# The pinned Nextflow job runs both suites. Missing tools and empty runs fail.
set -euo pipefail
real_docker=""
command -v nextflow >/dev/null || { echo 'FAIL: nextflow is required' >&2; exit 1; }
if ! command -v samtools >/dev/null; then
    # The launcher puts a fake docker on PATH. Keep the real executable
    # for the fixture generator, which only mounts this run's scratch.
    real_docker=$(command -v docker) || { echo 'FAIL: need samtools or Docker' >&2; exit 1; }
fi
root=$(cd "$(dirname "$0")/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export TMPDIR="$work"
if [[ -n ${real_docker:-} ]]; then
    # shellcheck source=../../versions.env
    . "$root/versions.env"
    export SAMTOOLS_IMAGE real_docker
    cat >"$work/samtools" <<'SH'
#!/usr/bin/env bash
set -eu
exec "$real_docker" run --rm -i --network none --user "$(id -u):$(id -g)" \
    -v "$TMPDIR:$TMPDIR" -w "$PWD" "$SAMTOOLS_IMAGE" samtools "$@"
SH
    chmod +x "$work/samtools"
    export PATH="$work:$PATH"
fi
samtools --version >/dev/null
run_suite() {
    local suite=$1 want=$2 count
    bash "$root/tests/nextflow/$suite.sh" | tee "$work/$suite.log"
    count=$(grep -c '^PASS ' "$work/$suite.log" || true)
    if [[ $count != "$want" ]]; then
        echo "FAIL: $suite passed $count of $want checks" >&2
        exit 1
    fi
    echo "$suite passed $count of $want checks"
}
run_suite pgx_platform 5
run_suite cyrius_launcher 3
