# Derive a disposable runner from the pinned harness. Fail if an insertion
# point moves. Never modify the checkout or change a case assertion.
/^REPO=/ { print "REPO=$GITHUB_WORKSPACE"; next }
/^# --- 1\. Fixture/ { print "if [[ $CONTINUE != true ]]; then"; layout++ }
/^until fixture_complete; do/ {
  # The wrapper fetched this public release and verified its checksums.
  print "fixture_complete || exit 1"
  skip=1; next
}
skip && /^done$/ { skip=0; next }
skip { next }
/^touch .*\.layout-done/ { print "fi"; next }
/^# --- 3\. Images/ {
  print "if [[ -f $E2E_WORK/31-input ]]; then cp \"$E2E_WORK/31-input\" \"$LOG_DIR/31-pharmcat-07.log\"; fi"
  print "touch \"$E2E_WORK/.layout-done\""
  print "source \"$V/hooks.sh\""
  hooks++
}
/^mapfile -t CASES / {
  print "mapfile -t CASES < <(sed 's/$/.sh/' \"$CASE_LIST\")"
  cases++; next
}
/^    timeout -k 30 .*CASE_ENV/ {
  sub(/2>&1 \| tee/, "2> >(tee \"$RUNNER_TEMP/case.stderr\") | tee")
  capture++
}
/^  start=\$\(date / && cases { print "  case_before \"$name\""; before++ }
/^  echo "\$\{name\}: \$\{result\}"/ {
  print "  case_after \"$name\" \"$result\" \"$secs\" \"$rc\" \"$log\""
  after++
}
/^  echo .* > .*\/base-from/ {
  print "  if [[ $PHASE == A1 || $PHASE == Serial ]]; then"
  print "    grep -m1 \"^Input: .*${SAMPLE}\\\\.g\\\\.vcf\\\\.gz\" \"$LOG_DIR/31-pharmcat-07.log\" | grep -o \"^Input: .*${SAMPLE}\\\\.g\\\\.vcf\\\\.gz\" > \"$E2E_WORK/31-input\""
  print "  fi"
  receipt++
}
/^      -o -path .*tools\/cyrius-/ {
  print "      -o -path \"$LOG_DIR\" -o -path \"$E2E_WORK/tmp\" -o -name '*.log' -o -name '*.log.*' \\"
  print "      -o -name nf-work -o -name .nextflow -o -name '.command.*' -o -name .nextflow.log -o -name logs \\"
  logs++
}
{print}
END {
  if (skip || capture!=1 || layout!=1 || hooks!=1 || cases!=1 || before!=1 || after!=1 || receipt!=1 || logs!=1) exit 1
}
