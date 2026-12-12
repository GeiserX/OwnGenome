#!/usr/bin/env bash
# Test all current case placements against the resource map, independent
# direct-install evidence and the actual list selected by each runner.
set -euo pipefail
unset LOCAL_REBUILD
export GITHUB_WORKSPACE=$PWD E2E_WORK=$PWD GITHUB_REPOSITORY=example/validation
v=scripts/ci/validation
place=$v/OwnGenome-48905092164-placement.tsv
resources=$v/resources.tsv
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export RUNNER_TEMP="$tmp"
runner=${RESOURCE_RUNNER:-scripts/ci/e2e-run.sh}
awk -F'\t' '$2=="core" {print $1}' scripts/ci/e2e-tiers.tsv | LC_ALL=C sort > "$tmp/core"
[[ $(wc -l < "$tmp/core") -eq 84 ]]
diff "$tmp/core" <(tail -n +2 "$resources" | cut -f1 | LC_ALL=C sort -u)
diff "$tmp/core" <(tail -n +2 "$place" | cut -f2 | LC_ALL=C sort -u)
[[ $(wc -l < "$resources") -eq 85 && $(wc -l < "$place") -eq 85 ]]
while IFS=$'\t' read -r id cache _; do
  file="${CASE_ROOT:-tests/e2e}/$id.sh"
  [[ -s $file ]]
  if grep -Eq 'install_data_file (hla_dat|gencode_genes)' "$file" && [[ $cache != hla ]]; then
    echo "Missing resource for $id" >&2; exit 1
  fi
done < <(tail -n +2 "$resources")
# Each bound cache must have its restore step and a concrete destination.
for key in $(tail -n +2 "$resources" | cut -f2 | grep -vx - | sort -u); do
  grep -Fq "if: steps.cases-list.outputs.data_$key == 'true'" .github/workflows/repeat-test.yml
  grep -Fq "env.E2E_DATA_CACHE }}/$key" .github/workflows/repeat-test.yml
done
for attempt in 1 2; do
  export GITHUB_RUN_ATTEMPT=$attempt
  for job in Base {A..F} Serial Ref{1..6}; do
    JOB=$job bash "$v/stage.sh" inputs > "$tmp/inputs"
    bash "$runner" --data-entries "$tmp/inputs" > "$tmp/restore"
    awk -F'\t' -v job="$job" -v attempt="$attempt" '
      FILENAME==ARGV[1] {if(FNR>1){cache[$1]=$2; deps[$1]=$3};next}
      FILENAME==ARGV[2] {restore[$1]=1;next}
      FILENAME==ARGV[3] {run[$1]++;next}
      FNR==1 {next}
      {
        phase=$1; id=$2; orig=$3
        if (job=="Serial" || job ~ /^Ref/) {
          owns=(job=="Serial" ? orig=="base" : "Ref" orig==job)
          incoming=(job!="Serial" && orig=="base")
        } else {
          owns=(job=="Base" ? phase=="Base" : length(phase)==2 && substr(phase,1,1)==job)
          incoming=(job!="Base" && phase=="Base") || (job~/^[B-F]$/ && phase=="A1") || (job=="B" && phase=="A2")
        }
        if(!owns && !incoming)next
        if(owns || attempt==2){
          if(run[id]!=1){print job, "missing or duplicate execution", id;bad=1}
          if(cache[id]!="-" && !restore[cache[id]]){print job,phase,id,"needs",cache[id];bad=1}
        }
        if(owns && deps[id]!="-") {
          n=split(deps[id],d,",")
          for(i=1;i<=n;i++)if(!available[d[i]] || (phase~/^[B-F]1$/ && available[d[i]]~/^A/) || (phase=="B2" && available[d[i]]=="A2")){print job,phase,id,"missing",d[i];bad=1}
        }
        available[id]=phase
      }
      END{exit bad}
    ' "$resources" "$tmp/restore" "$tmp/inputs" "$place"
  done
done
echo '84 cases covered in both layouts and local reconstruction.'
