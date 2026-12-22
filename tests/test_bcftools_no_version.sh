#!/usr/bin/env bash
# A step that reads a VCF staged in a private folder (prepare_variant_inputs
# or prepare_region_vcf) must not write bcftools command lines into a VCF
# header. bcftools records its argv there, so the random folder name would
# leak into the output and change it from run to run. In those scripts and
# the scripts/lib files they use, every bcftools call that writes VCF or BCF
# needs --no-version. Run with a file list to check other files; it exits 1
# when one of them has such a call.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
cd "$ROOT"

# Text that is not a call, and calls kept as they are on main until a
# release may change their output headers. FILE<TAB>START OF THE CALL
# TEXT<TAB>REASON. An entry covers only a call that starts with its text, and
# must match one.
ALLOW='scripts/06-clinvar-screen.sh	bcftools norm REF_MISMATCH above	notice text
scripts/38-family.sh	bcftools view -Oz -o	as on main: reads family.bcf in the output folder, not a staged input
scripts/lib/gvcf-panel-sites.sh	bcftools convert --gvcf2vcf	as on main: header text kept until the next release
scripts/lib/gvcf-panel-sites.sh	bcftools view -f PASS,. -T	as on main: header text kept until the next release
scripts/lib/gvcf-panel-sites.sh	bcftools view --trim-alt-alleles	as on main: header text kept until the next release
scripts/11-roh-analysis.sh	bcftools view -h	reads the input itself, not a staged copy, and writes no VCF
scripts/11-roh-analysis.sh	bcftools view -s <sample>	error message text
scripts/26b-ancestry-fine.sh	bcftools view -s <sample>	error message text
scripts/41-bloodtype.sh	bcftools norm)	progress message text
scripts/42-traits.sh	bcftools view -s <sample>	error message text
scripts/44-ancient.sh	bcftools view -s <sample>	error message text'

# lint FILE...: print FILE:LINE: TEXT for each call without --no-version.
# Continued lines are joined first. A call ends at the next |, ;, && or
# bcftools. view -H writes no header. Exempt by design: bcftools sort, which
# in 1.25 records no command line and has no --no-version option (passing it
# fails), and query and index, which write no VCF header.
lint() {
  ALLOW=$ALLOW awk '
    BEGIN {
      n = split(ENVIRON["ALLOW"], rows, "\n")
      for (i = 1; i <= n; i++) { split(rows[i], f, "\t"); afile[i] = f[1]; atext[i] = f[2] }
      writers = " view norm concat annotate isec merge filter convert call csq mpileup "
    }
    FNR == 1 { buf = "" }
    {
      if (buf == "") start = FNR
      line = $0
      if (line ~ /\\$/) { buf = buf substr(line, 1, length(line) - 1) " "; next }
      text = buf line
      buf = ""
      if (text ~ /^[ \t]*#/) next
      rest = text
      while (match(rest, /bcftools[ \t]+[+a-z][a-z0-9_-]*/)) {
        call = substr(rest, RSTART, RLENGTH)
        sub(/^bcftools[ \t]+/, "", call)
        rest = substr(rest, RSTART + RLENGTH)
        seg = rest
        if (match(seg, /[|;]|&&|bcftools[ \t]/)) seg = substr(seg, 1, RSTART - 1)
        if (index(writers, " " call " ") == 0 && call !~ /^\+/) continue
        if (call == "view" && seg ~ /(^|[ \t])(-H|--no-header)([ \t]|$)/) continue
        if (seg ~ /(^|[ \t])--no-version([ \t]|$)/) continue
        allowed = 0
        for (i = 1; i <= n; i++)
          if (FILENAME == afile[i] && index("bcftools " call seg, atext[i]) == 1) { allowed = 1; used[i] = 1 }
        if (!allowed) printf "%s:%d: bcftools %s%s\n", FILENAME, start, call, substr(seg, 1, 100)
      }
    }
    END { for (i = 1; i <= n; i++) if (!(i in used) && checkall) printf "%s: unused allowlist entry: %s\n", afile[i], atext[i] }
  ' checkall="${CHECK_ALLOW:-0}" "$@"
}

if [ "$#" -gt 0 ]; then
  found=$(lint "$@")
  if [ -n "$found" ]; then printf '%s\n' "$found"; exit 1; fi
  exit 0
fi

# Controls: each planted call must be found, and only those.
ctl=$(mktemp -d)
trap 'rm -rf "$ctl"' EXIT
cat > "$ctl/planted.sh" <<'PLANT'
bcftools view -f PASS "$in" \
  | bcftools norm --no-version -f ref.fa -Oz -o out.vcf.gz -
run_in "$IMG" bash -c 'bcftools concat -a -Oz -o "$1" "$2" "$3" && bcftools index -t "$1"'
bcftools view --no-version -r chr1 "$in" -Oz -o ok.vcf.gz
bcftools view -H "$in" | wc -l
# bcftools view in a comment is not a call
bcftools query -f '%POS\n' "$in"
bcftools +fill-tags "$in" -Oz -o tagged.vcf.gz
bcftools concat --no-version -Ou a.bcf b.bcf | bcftools sort -Oz -o sorted.vcf.gz
PLANT
got=$(lint "$ctl/planted.sh" | sed "s|^$ctl/||" | awk '{print $1, $3}')
want='planted.sh:1: view
planted.sh:3: concat
planted.sh:8: +fill-tags'
if [ "$got" != "$want" ]; then
  printf 'FAIL control: the planted calls were not found as expected:\n%s\n' "$got" >&2
  exit 1
fi
echo "PASS control: planted calls found (multi-line pipe, bash -c, plugin); clean calls, view -H, query and sort passed"

# The scripts that read a staged input, and the scripts/lib files they use.
consumers=$(grep -rlE --include='*.sh' 'prepare_variant_inputs|prepare_region_vcf' scripts | LC_ALL=C sort)
if ! grep -qx 'scripts/06-clinvar-screen.sh' <<< "$consumers"; then
  echo "FAIL: found no staged-input consumers (expected scripts/06-clinvar-screen.sh)" >&2
  exit 1
fi
# shellcheck disable=SC2086  # one path per word
libs=$(grep -ohE 'lib/[A-Za-z0-9_.-]+\.sh' $consumers | sed 's|^|scripts/|' | LC_ALL=C sort -u)
files=$(printf '%s\n%s\n' "$consumers" "$libs" | sed '/^$/d' | LC_ALL=C sort -u)
for f in $files; do [ -f "$f" ] || { echo "FAIL: $f is referenced but missing" >&2; exit 1; }; done
echo "Checking $(wc -l <<< "$files" | tr -d ' ') files: $(tr '\n' ' ' <<< "$files")"
# shellcheck disable=SC2086  # one path per word
found=$(CHECK_ALLOW=1 lint $files)
if [ -n "$found" ]; then
  echo "FAIL: bcftools calls without --no-version (put it right after the subcommand):" >&2
  printf '%s\n' "$found" >&2
  exit 1
fi
echo "PASS every bcftools call that writes a VCF in these files has --no-version"
