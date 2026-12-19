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
cat > node <<'SH'
#!/usr/bin/env bash
set -eu
printf 'node %s\n' "$*" >> calls
exit "${NODE_RC:-0}"
SH
cat > npm <<'SH'
#!/usr/bin/env bash
set -eu
printf 'npm %s\n' "$*" >> calls
exit "${NPM_RC:-0}"
SH
chmod +x cargo node npm
export PATH="$work:$PATH"
shard="$repo/scripts/ci/og-browser-shard.sh"
jq -n '{packages:[{name:"og-browser", targets:(
  [{name:"og_browser", kind:["lib"], test:true, doctest:true}] +
  (["live_demo","cdp","live_gate","live_map","future"] | map({name:., kind:["test"], test:true}))
)}]}' > targets.json
"$shard" demo
"$shard" rest
shopt -s nullglob
explorer_tests=("$repo/tests/explorer"/*.test.cjs)
shopt -u nullglob
[ "${#explorer_tests[@]}" -gt 0 ] || { echo "no explorer tests in $repo/tests/explorer"; exit 1; }
diff -u - calls <<CALLS
node --test ${explorer_tests[*]}
npm ci --prefix $repo/tests/explorer --ignore-scripts --no-audit --no-fund --prefer-offline
--test live_demo --test live_gate --test live_map
--doc
--test cdp --test future --lib
CALLS
if METADATA_RC=1 "$shard" rest; then echo "failed metadata passed"; exit 1; fi
if NODE_RC=1 "$shard" demo; then echo "failed node passed"; exit 1; fi
if NPM_RC=1 "$shard" demo; then echo "failed npm passed"; exit 1; fi
if TEST_RC=1 "$shard" demo; then echo "failed test passed"; exit 1; fi
mkdir -p empty-repo/scripts/ci empty-repo/tests/explorer
cp -f "$shard" empty-repo/scripts/ci/og-browser-shard.sh
chmod +x empty-repo/scripts/ci/og-browser-shard.sh
: > calls
if empty-repo/scripts/ci/og-browser-shard.sh demo 2> error; then
  echo "missing explorer tests passed"; exit 1
fi
grep -q 'no explorer tests' error
test ! -s calls
cp -f targets.json original.json
for fault in '.kind = ["bin"]' '."required-features" = ["optional"]'; do
  jq ".packages[0].targets[-1] |= ($fault)" original.json > targets.json
  if "$shard" rest 2> error; then echo "unhandled target passed"; exit 1; fi
  grep -q 'update og-browser shard selection' error
done

# The standalone benchmark always forces the second link. Batch tips reuse
# the checked Guard binaries instead of scheduling that build.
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
: > log
GITHUB_STEP_SUMMARY=summary bash -e build.sh > /dev/null
diff -u - log <<'CALLS'
docker pull -q fixture
setup.sh --og
setup.sh --og
og.sh check --required
CALLS
test -f rust/og/src/main.rs
action=./.github/actions/rust-images
jq -e --arg action "$action" '
  .["og-musl"].steps |
  (map(.uses) | index($action)) as $i |
  ($i != null and (.[$i-1].run | contains("./og.sh check --required")) and
    (.[$i].if | contains("lander/") and contains("review/") and contains("rust_images")))
' jobs.json > /dev/null
# No pull request runs images: batch tips use Guard's binaries, and dependency
# updates land on a train (docs/testing.md). Inside the train-only gate the
# condition is "not a pull request".
yq -o=json '.jobs.images' "$repo/.github/workflows/rust.yml" | jq -e --arg action "$action" --arg tail "&& (github.event_name != 'pull_request') }}" '
  (.steps[-1].uses == $action) and (.if | endswith($tail) and (contains("dependabot/") | not))
' > /dev/null
yq -o=json '.runs.steps' "$repo/$action/action.yml" | jq -e '
  ([.[] | select(.run) | .shell] == ["bash","bash","bash"]) and
  (.[-1].with | .["include-hidden-files"] == true and .["if-no-files-found"] == "error" and
    .path == "bin/.og/og-linux-*")
' > /dev/null

scope() { "$repo/scripts/ci/guard-scope.sh" rust-images 2>/dev/null; }
for path in rust/og/src/main.rs rust/Cargo.lock tests/rust/og-in-images.sh versions.env scripts/setup.sh \
  .github/workflows/guard.yml .github/actions/rust-images/action.yml bin/og '"quoted"' ''; do
  test "$(scope <<< "$path")" = true
done
# Every embedded input contributes to the tree stamp.
sed -n '/^EMBEDDED_ASSETS=(/,/^)/s/^  //p' "$repo/rust/og.sh" > embedded
test -s embedded
while read -r path; do test "$(scope <<< "$path")" = true; done < embedded
test "$(printf '%s\n' docs/index.md modules/local/example/main.nf | scope)" = false
test "$(printf '%s\n' docs/index.md rust/Cargo.lock | scope)" = true
echo "Guard Rust and Chrome checks passed."
