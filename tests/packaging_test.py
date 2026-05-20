#!/usr/bin/env python3

import subprocess

from tests.helpers import PROJECT_ROOT


def _tracked_files() -> list[str]:
    result = subprocess.run(
        ["git", "ls-files"],
        cwd=PROJECT_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    return [line for line in result.stdout.splitlines() if line]


def test_source_tree_does_not_track_runtime_cache_artifacts():
    forbidden_suffixes = (".pyc", ".pyo")
    forbidden_dirs = {"__pycache__", ".pytest_cache"}
    offenders: list[str] = []
    for tracked in _tracked_files():
        parts = tracked.split("/")
        if any(part in forbidden_dirs for part in parts) or tracked.endswith(forbidden_suffixes):
            offenders.append(tracked)
    assert offenders == [], f"Tracked runtime cache artifacts found: {offenders}"


def test_legacy_build_outputs_are_not_part_of_source_policy():
    forbidden_roots = ("TEPID.egg-info/", "build/")
    offenders = [tracked for tracked in _tracked_files() if tracked.startswith(forbidden_roots)]
    assert offenders == [], f"Tracked legacy build outputs found: {offenders}"


def test_dist_directory_is_not_used_as_packaging_truth_source():
    offenders = [tracked for tracked in _tracked_files() if tracked.startswith("dist/")]
    assert offenders == [], (
        "dist/ contains tracked stale artifacts; build artifacts must be generated "
        "during CI/release instead of kept as source truth. "
        f"Offenders: {offenders}"
    )
