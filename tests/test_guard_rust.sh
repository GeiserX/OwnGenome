#!/usr/bin/env bash
# Exercise Guard's Cargo selections and the Rust workflow's two setup passes
# without compiling the workspace or starting Docker.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
yq -o=json '.jobs' "$repo/.github/workflows/guard.yml" > jobs.json
jq -e --arg rest "matrix.shard == 'rest'" '
  (.["ci-ok"].needs | contains(["rust","rust-regressions","chrome"])) and
  (.rust.env.CONTROLS == .["rust-regressions"].env.CONTROLS) and
  (.rust.env.CONTROLS | contains("pull_request")) and
  (.chrome.strategy["fail-fast"] == false) and
  (.chrome.strategy.matrix.shard == ["demo","rest"]) and
  ([.chrome.steps[] | select(.run? | strings | contains("og-browser-shard.sh")) | .run]
    == ["../scripts/ci/og-browser-shard.sh \"${{ matrix.shard }}\""]) and
  ([.chrome.steps[] | select(.run? | strings | test("og-live-test-targets| -p og-live |planted-page-error")) | .if]
    | length == 3 and all(contains($rest)))
' jobs.json > /dev/null

cat > cargo <<'SH'
#!/usr/bin/env bash
set -eu
if [ "$1" = metadata ]; then
  cat targets.json
  exit "${METADATA_RC:-0}"
fi
[ "$1 $2 $3 $4 $5" = "test --locked --no-fail-fast -p og-browser" ]
shift 5
printf '%s\n' "$*" >> calls
exit "${TEST_RC:-0}"
SH
chmod +x cargo
export PATH="$work:$PATH"
shard="$repo/scripts/ci/og-browser-shard.sh"
jq -n '{packages:[{name:"og-browser", targets:(
  [{name:"og_browser", kind:["lib"], test:true, doctest:true}] +
  (["live_demo","cdp","live_gate","live_map","future"] | map({name:., kind:["test"], test:true}))
)}]}' > targets.json
"$shard" demo
"$shard" rest
diff -u - calls <<'CALLS'
--test live_demo --test live_gate --test live_map
--doc
--test cdp --test future --lib
CALLS
if METADATA_RC=1 "$shard" rest; then echo "failed metadata passed"; exit 1; fi
if TEST_RC=1 "$shard" demo; then echo "failed test passed"; exit 1; fi
cp -f targets.json original.json
for fault in '.kind = ["bin"]' '."required-features" = ["optional"]'; do
  jq ".packages[0].targets[-1] |= ($fault)" original.json > targets.json
  if "$shard" rest 2> error; then echo "unhandled target passed"; exit 1; fi
  grep -q 'update og-browser shard selection' error
done

# Both paths must install twice and check both binaries. A batch tip leaves
# the source timestamp alone, all other runs force a changed-crate rebuild.
yq -er '.jobs.images.steps[] | select(.name == "Build og with scripts/setup.sh --og, cold and cached") | .run' \
  "$repo/.github/workflows/rust.yml" > build.sh
mkdir -p scripts rust/og/src
echo 'OG_BUILDER=fixture' > versions.env
cat > docker <<'SH'
#!/usr/bin/env bash
echo "${0##*/} $*" >> log
SH
cp -f docker scripts/setup.sh
cp -f docker rust/og.sh
chmod +x docker scripts/setup.sh rust/og.sh
for batch in true false; do
  : > log
  rm -f rust/og/src/main.rs
  BATCH=$batch GITHUB_STEP_SUMMARY=summary bash -e build.sh > /dev/null
  diff -u - log <<'CALLS'
docker pull -q fixture
setup.sh --og
setup.sh --og
og.sh check --required
CALLS
  if [ "$batch" = true ]; then test ! -e rust/og/src/main.rs; else test -f rust/og/src/main.rs; fi
done
echo "Guard Rust and Chrome checks passed."
