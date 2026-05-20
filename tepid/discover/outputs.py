#!/usr/bin/env python3

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class DiscoverOutputPaths:
    insertions_bed: Path
    deletions_bed: Path
    insertion_reads: Path
    deletion_reads: Path
    log: Path


def discover_output_paths(
    sample_name: str, output_dir: str | Path = "."
) -> DiscoverOutputPaths:
    output_dir = Path(output_dir)
    return DiscoverOutputPaths(
        insertions_bed=output_dir / f"insertions_{sample_name}.bed",
        deletions_bed=output_dir / f"deletions_{sample_name}.bed",
        insertion_reads=output_dir / f"insertion_reads_{sample_name}.txt",
        deletion_reads=output_dir / f"deletion_reads_{sample_name}.txt",
        log=output_dir / f"tepid_discover_log_{sample_name}.txt",
    )
