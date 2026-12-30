"""scripts/ci_tree_tested.sh lets CI skip the test matrices only on positive proof."""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "ci_tree_tested.sh"


@pytest.mark.parametrize(
    ("runs", "tested", "gh_status", "expected"),
    [
        ("11", "true", 0, 0),  # a complete green run of this tree
        ("11", "false", 0, 1),  # green, but its matrices were filtered out
        ("", "true", 0, 1),  # no run of this tree
        ("11", "true", 1, 1),  # GitHub API failure
    ],
)
def test_skips_only_a_completely_tested_tree(
    tmp_path: Path, runs: str, tested: str, gh_status: int, expected: int
) -> None:
    gh = tmp_path / "gh"
    gh.write_text(
        "#!/usr/bin/env bash\n"
        f'case "$2" in */jobs*) echo "{tested}" ;; *) echo "{runs}" ;; esac\n'
        f"exit {gh_status}\n"
    )
    gh.chmod(0o755)
    env = {
        **os.environ,
        "PATH": f"{tmp_path}{os.pathsep}{os.environ['PATH']}",
        "GITHUB_REPOSITORY": "owner/repo",
    }
    result = subprocess.run(["bash", str(SCRIPT), "abc"], env=env, capture_output=True)
    assert result.returncode == expected
