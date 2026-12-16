"""Tests for .github/scripts/append-to-branch.sh against a local SHA-256 repository."""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / ".github" / "scripts" / "append-to-branch.sh"
BRANCH = "results"


def _git(*args: str, cwd: Path | None = None) -> str:
    out = subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True, text=True)
    return out.stdout.strip()


def _sha256_supported() -> bool:
    if shutil.which("git") is None or shutil.which("bash") is None:
        return False
    with tempfile.TemporaryDirectory() as tmp:
        cmd = ["git", "init", "-q", "--bare", "--object-format=sha256", tmp]
        probe = subprocess.run(cmd, capture_output=True, check=False)
    return probe.returncode == 0


pytestmark = pytest.mark.skipif(not _sha256_supported(), reason="git with SHA-256 support is not available")


@pytest.fixture
def remote(tmp_path: Path) -> Path:
    path = tmp_path / "remote.git"
    _git("init", "-q", "--bare", "--object-format=sha256", str(path))
    return path


def _save(remote: Path, src: Path, dest: str, msg: str = "add") -> subprocess.CompletedProcess[str]:
    env = {**os.environ, "REMOTE_URL": remote.as_uri(), "ATTEMPTS": "20", "DELAY_S": "0"}
    return subprocess.run(
        ["bash", str(SCRIPT), BRANCH, str(src), dest, msg],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )


def _write(path: Path, text: str) -> Path:
    path.write_text(text)
    return path


def _files(remote: Path) -> list[str]:
    return _git("--git-dir", str(remote), "ls-tree", "-r", "--name-only", BRANCH).splitlines()


def _parents(remote: Path) -> list[int]:
    cmd = ["git", "--git-dir", str(remote), "log", "--format=parents %P", BRANCH]
    out = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
    return [len(line.split()) - 1 for line in out.splitlines()]


def test_makes_the_branch_then_appends(remote: Path, tmp_path: Path) -> None:
    a = _write(tmp_path / "a.json", '{"a": 1}')
    b = _write(tmp_path / "b.json", '{"b": 2}')
    first = _save(remote, a, "timing/2026-12-16/010000Z_run-1.json")
    assert first.returncode == 0, first.stderr
    second = _save(remote, b, "timing/2026-12-17/020000Z_run-2.json")
    assert second.returncode == 0, second.stderr
    assert _files(remote) == ["timing/2026-12-16/010000Z_run-1.json", "timing/2026-12-17/020000Z_run-2.json"]
    assert _parents(remote) == [1, 0]
    shown = _git("--git-dir", str(remote), "show", f"{BRANCH}:timing/2026-12-16/010000Z_run-1.json")
    assert shown == '{"a": 1}'


def test_does_not_replace_a_file(remote: Path, tmp_path: Path) -> None:
    a = _write(tmp_path / "a.json", "one")
    dest = "timing/2026-12-16/x.json"
    assert _save(remote, a, dest).returncode == 0
    same = _save(remote, a, dest)
    assert same.returncode == 0
    assert "same content" in same.stdout
    other = _save(remote, _write(tmp_path / "b.json", "two"), dest)
    assert other.returncode == 1
    assert "does not replace" in other.stderr
    assert len(_parents(remote)) == 1


@pytest.mark.parametrize("dest", ["", "/abs.json", "../up.json", "a/../../up.json", "a/.."])
def test_rejects_paths_outside_the_branch(remote: Path, tmp_path: Path, dest: str) -> None:
    a = _write(tmp_path / "a.json", "x")
    assert _save(remote, a, dest).returncode == 2


def test_missing_source_fails(remote: Path, tmp_path: Path) -> None:
    assert _save(remote, tmp_path / "none.json", "a.json").returncode == 1


def test_parallel_runs_keep_all_files(remote: Path, tmp_path: Path) -> None:
    n = 6
    srcs = [_write(tmp_path / f"{i}.json", str(i)) for i in range(n)]
    with ThreadPoolExecutor(n) as pool:
        results = list(pool.map(lambda i: _save(remote, srcs[i], f"t/2026-12-16/run-{i}.json"), range(n)))
    assert all(r.returncode == 0 for r in results), [r.stderr for r in results]
    assert sorted(_files(remote)) == [f"t/2026-12-16/run-{i}.json" for i in range(n)]
    parents = _parents(remote)
    assert len(parents) == n
    assert parents[-1] == 0
    assert all(p == 1 for p in parents[:-1])
