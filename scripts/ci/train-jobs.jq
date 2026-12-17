# Input from yq, one {file, wf} per workflow. Use parsed YAML so comments,
# block scalars, aliases and short trigger forms cannot hide a missing gate.
def pr:
  .on | if type == "string" then . == "pull_request"
        elif type == "array" then index("pull_request") != null
        else has("pull_request") end;

# Accept a guard by itself or a conjunction with one parenthesized
# expression. A trailing "|| true" outside that expression must fail.
def group:
  gsub("\u0027[^\u0027]*\u0027"; "")
  | (contains("\u0027") | not) and startswith("(") and endswith(")")
    and (.[1:-1] | explode | reduce .[] as $c ({depth: 0, ok: true};
      if $c == 40 then .depth += 1
      elif $c == 41 then .depth -= 1 | .ok = (.ok and .depth >= 0)
      else . end) | .ok and .depth == 0);
def gated:
  (.if // "" | tostring | sub("^\\$\\{\\{ "; "") | sub(" \\}\\}$"; "")) as $cond
  | $cond == $gate or $cond == ("always() && " + $gate)
    or $cond == ("!cancelled() && " + $gate)
    or ($cond | startswith($gate + " && ") and (ltrimstr($gate + " && ") | group));

# A downstream job may rely on Actions' implicit success() only if all
# its dependencies are directly gated. Status functions override that default.
def inherits($jobs):
  (.needs | if type == "array" then . else [.] end) as $deps
  | ($deps | length > 0 and all(.[]; . != null and ($jobs[.] | gated)))
    and (.if // "" | tostring | test("(always|cancelled|failure|success)\\s*\\("; "i") | not);

def train:
  .on == {"pull_request":{"branches":["main"]}} and (.jobs | keys == ["train-ok"])
  and (.jobs["train-ok"] |
    (has("if") or has("needs") or has("strategy") or has("continue-on-error") | not)
    and ."runs-on" == "ubuntu-latest" and (.name // "train-ok") == "train-ok"
    and (.steps[0] | (has("if") or has("continue-on-error") | not)
         and .env.TIP == ("${{ " + $tip + " }}") and .run == $verdict)
    and (.steps[1].uses | startswith("actions/checkout@"))
    and .steps[2].uses == "./.github/actions/verify-pr-merge"
    and .steps[2].if == "github.event_name == \u0027pull_request\u0027"
    and (.steps | length) == 4
    and (.steps[3] | (has("if") or has("continue-on-error") | not)
         and .run == "bash scripts/ci/train-required.sh"));

# Reserve the check name even on non-PR workflows. A dynamic name without
# a distinct literal prefix could also report train-ok on a dispatch.
def collision:
  (.value.name // .key | ascii_downcase) as $name
  | $name == "train-ok" or (($name | contains("${{")) and
    ("train-ok" | startswith($name | split("${{")[0])));

[.[] | select(.file | endswith("/train.yml"))] as $trains
| if ($trains | length) != 1 or ($trains[0].wf | train | not)
  then error("train.yml must define one unconditional train-ok on PRs to main with the tip verdict")
  else . end
| .[] | select(.file | endswith("/train.yml") | not)
| .file as $file | .wf as $wf | $wf.jobs | to_entries[]
| if collision then error("\($file): duplicate or ambiguous train-ok check name")
  elif ($wf | pr) and (.value | gated or inherits($wf.jobs) | not)
  then error("\($file): job \(.key) lacks the train gate")
  else empty end
