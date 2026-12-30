#!/usr/bin/env bash
# Succeed if a green pull request run of test.yml already ran the unit tests and safety sweeps
# on the given git tree. Any lookup problem fails, so CI then runs the tests.
set -euo pipefail

tree=${1:?Usage: bash scripts/ci_tree_tested.sh TREE_SHA}
repo=${GITHUB_REPOSITORY:?}

runs=$(gh api "repos/$repo/actions/workflows/test.yml/runs?event=pull_request&status=success&per_page=50" \
    --jq ".workflow_runs[] | select(.head_commit.tree_id == \"$tree\") | .id")
for run in $runs; do
    # A path-filtered run is green with its tests skipped; that proves nothing.
    tested=$(gh api "repos/$repo/actions/runs/$run/jobs?per_page=100" \
        --jq '[.jobs[] | select(.name | startswith("Safety Sweeps")) | .conclusion]
              | length > 0 and all(. == "success")')
    if [ "$tested" = true ]; then
        echo "Tree $tree already passed in run $run"
        exit 0
    fi
done
echo "Tree $tree has no complete pull request run"
exit 1
