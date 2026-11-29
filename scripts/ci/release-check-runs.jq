# Join check suites to Actions workflow IDs before comparing job names.
def natural: type == "number" and . >= 0 and floor == .;
def positive: natural and . > 0;
def text: type == "string" and length > 0 and (test("[\t\r\n]") | not);
def entries($key):
  if type != "array" or length == 0 then error("missing API pages") else . end
  | .[0].total_count as $total
  | if ($total | natural) and all(.[]; .total_count == $total
        and (.[$key] | type == "array" and length <= 100))
      and all(.[:-1][]; (.[$key] | length == 100))
    then [.[].[$key][]] else error("invalid API page") end
  | if length == $total and all(.[]; .id | positive)
      and (unique_by(.id) | length) == $total
    then . else error("incomplete or repeated API entries") end;
def require($condition; $message): if $condition then . else error($message) end;

require(length == 2; "expected check-run and workflow-run pages")
| (.[0] | entries("check_runs")) as $checks
| (.[1] | entries("workflow_runs") | map(select(.head_sha == $sha))) as $runs
| require(all($runs[];
    (.check_suite_id | positive) and (.workflow_id | positive) and (.path | text))
    and ($runs | unique_by(.check_suite_id) | length) == ($runs | length);
    "invalid workflow-to-check-suite mapping")
| ($runs | map(select(.id == $current)) | first) as $publisher
| require(($publisher.path | strings | split("@")[0]) == ".github/workflows/publish-release.yml";
    "current run is not the release publisher on the tagged commit")
| ($runs | INDEX(.check_suite_id | tostring)) as $suites
| [ $checks[] | select(.head_sha == $sha)
    | require((.name | text) and (.status | text) and
        (.conclusion | . == null or text) and (.app.id | positive)
        and (.app.slug | text); "invalid check run")
    | if .app.slug == "github-actions" then
        $suites[(.check_suite.id | tostring)] as $run
        | require($run != null; "Actions check has no workflow on the tagged commit: " + .name)
        # This attempt owns the publication DAG. Its jobs need not exist yet.
        | select($run.workflow_id != $publisher.workflow_id or $run.id > $publisher.id)
        | . + {key:["workflow", $run.workflow_id, .name], order:[$run.id, .id], workflow:$run}
      else
        . + {key:["app", .app.id, .name], order:[.id]}
      end
  ]
| group_by(.key) | map(max_by(.order))
| require(any(.[]; .name == "ci-ok" and .status == "completed" and .conclusion == "success"
    and (.workflow.path | strings | split("@")[0]) == ".github/workflows/guard.yml"
    and .workflow.event == "push" and .workflow.head_branch == "main");
    "Guard's ci-ok did not succeed on main at the tagged commit")
| .[] | [.name, .status, (.conclusion // "")] | @tsv
