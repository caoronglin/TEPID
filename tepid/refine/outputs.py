#!/usr/bin/env python3

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class RefineOutputPaths:
    second_pass_insertion: Path
    second_pass_deletion: Path
    second_pass_reads_insertion: Path
    second_pass_reads_deletion: Path
    ambiguous_insertion: Path
    ambiguous_deletion: Path


def refine_output_paths(sample_name: str, output_dir: str | Path = ".") -> RefineOutputPaths:
    output_dir = Path(output_dir)
    return RefineOutputPaths(
        second_pass_insertion=output_dir / f"second_pass_insertion_{sample_name}.bed",
        second_pass_deletion=output_dir / f"second_pass_deletion_{sample_name}.bed",
        second_pass_reads_insertion=output_dir / f"second_pass_reads_insertion_{sample_name}.txt",
        second_pass_reads_deletion=output_dir / f"second_pass_reads_deletion_{sample_name}.txt",
        ambiguous_insertion=output_dir / f"ambiguous_insertion_{sample_name}.bed",
        ambiguous_deletion=output_dir / f"ambiguous_deletion_{sample_name}.bed",
    )
