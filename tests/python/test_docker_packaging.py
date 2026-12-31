"""Packaging guard for the standalone Docker image.

The published image (``.devcontainer/build/Dockerfile``) carries its own copy of
the pipeline code in ``/workspace`` for users who ``docker run`` it with only
their data mounted (README "Docker usage", docker compose, ``l3rseq-docker``).
Devcontainers and CI bind-mount the repository over ``/workspace``, which hides
anything missing from that copy. v1.2.0-v1.2.1 shipped without ``src/``, so
step 09 (``python -m l3rseq.tail_correct``), ``L3Rseq count`` and
``--config-file`` failed with "No module named 'l3rseq'" for those users.

These tests need no Docker. They check that every top-level path the dispatcher
reads through ``$SCRIPT_DIR/<path>`` is (1) copied by the Dockerfile's
pipeline-code layer and (2) allowed into the build context by ``.dockerignore``,
which is an allowlist.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
DOCKERFILE = REPO_ROOT / ".devcontainer" / "build" / "Dockerfile"
DOCKERIGNORE = REPO_ROOT / ".dockerignore"
DISPATCHER = REPO_ROOT / "L3Rseq"

_SCRIPT_DIR_REF = re.compile(r"\$SCRIPT_DIR/([A-Za-z0-9_.-]+)")


def _runtime_paths() -> set[str]:
    """Top-level repo paths used as ``$SCRIPT_DIR/<path>`` in the dispatcher.

    Comment lines are skipped (a comment mentioning ``config.yaml`` is not a
    runtime dependency).
    """
    paths: set[str] = set()
    for line in DISPATCHER.read_text().splitlines():
        if line.lstrip().startswith("#"):
            continue
        paths.update(m.group(1) for m in _SCRIPT_DIR_REF.finditer(line))
    return paths


def _copied_paths(start: str = "WORKDIR /workspace") -> set[str]:
    """Sources of the COPY instructions after the line that begins with ``start``.

    The pipeline-code layer starts at ``WORKDIR /workspace``; earlier COPYs (e.g. the
    longread_umi scripts installed into a conda env) are not part of it. What comes from
    another stage of the build (``--from``) is not in the repository.
    """
    copied: set[str] = set()
    in_layer = False
    for raw in DOCKERFILE.read_text().splitlines():
        line = raw.strip()
        if line.startswith(start):
            in_layer = True
            continue
        if in_layer and line.startswith("COPY ") and "--from=" not in line:
            args = [a for a in line.split()[1:] if not a.startswith("--")]
            copied.update(src.rstrip("/") for src in args[:-1])
    return copied


def _pattern_regex(pattern: str) -> re.Pattern[str]:
    """Translate a .dockerignore pattern (``*``, ``?``, ``**``) to a regex."""
    out = []
    i = 0
    while i < len(pattern):
        if pattern.startswith("**", i):
            out.append(".*")
            i += 2
        elif pattern[i] == "*":
            out.append("[^/]*")
            i += 1
        elif pattern[i] == "?":
            out.append("[^/]")
            i += 1
        else:
            out.append(re.escape(pattern[i]))
            i += 1
    return re.compile("".join(out))


def _dockerignore_allows(path: str) -> bool:
    """Whether ``path`` reaches the build context under ``.dockerignore``.

    Docker semantics: rules are applied in order and the last matching rule
    wins; a rule matches a path or any of its parent directories.
    """
    parts = path.split("/")
    candidates = ["/".join(parts[: i + 1]) for i in range(len(parts))]
    included = True
    for raw in DOCKERIGNORE.read_text().splitlines():
        rule = raw.strip()
        if not rule or rule.startswith("#"):
            continue
        negate = rule.startswith("!")
        regex = _pattern_regex(rule.lstrip("!").strip("/"))
        if any(regex.fullmatch(c) for c in candidates):
            included = negate
    return included


def _sample_file(path: str) -> str:
    """``path`` itself for a file, else one real file inside the directory."""
    target = REPO_ROOT / path
    if target.is_file():
        return path
    for f in sorted(target.rglob("*")):
        if f.is_file() and "__pycache__" not in f.parts and "node_modules" not in f.parts:
            return f.relative_to(REPO_ROOT).as_posix()
    pytest.fail(f"{path}/ has no files to sample")


def test_parsers_see_the_pipeline_layer() -> None:
    # Guard the guard: if the Dockerfile layout changes, fail loudly instead of
    # silently checking nothing.
    assert {"L3Rseq", "config.sh", "scripts", "resources"} <= _copied_paths()
    assert {"scripts", "src"} <= _runtime_paths()


def test_dispatcher_runtime_paths_are_copied_into_image() -> None:
    missing = sorted(_runtime_paths() - _copied_paths())
    assert not missing, (
        f"{DOCKERFILE.relative_to(REPO_ROOT)} does not COPY {missing}, which the "
        "dispatcher uses; standalone `docker run` users would hit missing files"
    )


@pytest.mark.parametrize("path", sorted(_copied_paths("FROM ")))
def test_copied_paths_pass_dockerignore(path: str) -> None:
    sample = _sample_file(path)
    assert _dockerignore_allows(sample), (
        f".dockerignore excludes {sample!r}, so `COPY {path}` would fail or copy nothing"
    )


def test_python_step09_module_is_packaged() -> None:
    # Explicit regression for v1.2.0-v1.2.1 (image without src/).
    assert "src" in _copied_paths()
    assert _dockerignore_allows("src/l3rseq/tail_correct.py")
    assert _dockerignore_allows("src/l3rseq/config.py")


def test_dockerignore_drops_python_bytecode() -> None:
    assert not _dockerignore_allows("src/l3rseq/__pycache__/tail_correct.cpython-312.pyc")
