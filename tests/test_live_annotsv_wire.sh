#!/usr/bin/env bash
# The live wire shows each headline cut to its first sentence and 140
# characters (assets/live/live.js sentence). The AnnotSV headline of a mixed
# run (og-live state.rs, test a_mixed_annotsv_zero_heads_with_the_svs_without_a_class)
# must keep, in the wire, that 3 of 5 SVs have no class: a bare "Class 4-5
# SVs: 0" would read as a screen of all 5. Control: the old headline, the
# count and the caveat as two lines joined as two sentences, loses the
# caveat in the wire. No node is a failure, never a skip.
set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
if ! command -v node >/dev/null 2>&1; then
  echo "FAIL: node is not on PATH; this test needs node 20 or newer"
  exit 1
fi
node - "${REPO}/assets/live/live.js" <<'JS'
'use strict';
const fs = require('fs');
const src = fs.readFileSync(process.argv[2], 'utf8');
const limit = /var WIRE_SHOWN = \d+, WIRE_CHARS = \d+;/.exec(src);
const fn = /function sentence\(t\) \{[\s\S]*?\n  \}/.exec(src);
if (!limit || !fn) { console.log('FAIL: live.js has no WIRE_CHARS or sentence()'); process.exit(1); }
const sentence = new Function(limit[0] + '\n' + fn[0] + '\nreturn sentence;')();
const caveat = 'AnnotSV gave no class to 3 of 5 SVs (2 annotated without a class, 1 unannotated): they are not in this count';
let fails = 0;
function check(desc, ok, got) {
  console.log((ok ? 'PASS ' : 'FAIL ') + desc + (ok ? '' : ' -- got: ' + got));
  if (!ok) { fails++; }
}
const mixed = sentence('Class 4-5 SVs: 0; ' + caveat);
check('the mixed-zero headline keeps its caveat in the wire', mixed.includes(caveat), mixed);
const two = sentence('Class 4-5 SVs: 0. ' + caveat);
check('control: a caveat in a second sentence is cut from the wire', !two.includes('no class'), two);
const counted = sentence('Class 4-5 SVs: 2 (single caller: 1; deletions on exon edges: 0; common: 0); ' + caveat);
check('a counted headline keeps how many SVs have no class in the wire', counted.includes('AnnotSV gave no class to 3 of 5 SVs'), counted);
process.exit(fails ? 1 : 0);
JS
