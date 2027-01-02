"""The launcher, the citation file and the newest release in the changelog name the same version."""

from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _first(pattern: str, name: str) -> str:
    found = re.search(pattern, (ROOT / name).read_text(), re.M)
    assert found, f"no version in {name}"
    return found[1]


def test_one_version_everywhere() -> None:
    version = _first(r'^VERSION="(.+)"$', "L3Rseq")
    assert version == _first(r'^version: "(.+)"$', "CITATION.cff")
    assert version == _first(r"^## \[(\d.*?)\]", "CHANGELOG.md")
