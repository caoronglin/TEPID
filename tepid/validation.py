from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path
from typing import Callable, Sequence


class ValidationError(RuntimeError):
    """Raised when an input file or tool check fails."""


Runner = Callable[..., subprocess.CompletedProcess[str]]


def check_nonempty_file(path: str | Path, label: str) -> Path:
    candidate = Path(path)
    if not candidate.exists():
        raise ValidationError(f"missing {label} does not exist: {candidate}")
    if not candidate.is_file():
        raise ValidationError(f"{label} is not a file: {candidate}")
    if candidate.stat().st_size == 0:
        raise ValidationError(f"{label} is empty: {candidate}")
    return candidate


def check_executable(command: str | Path) -> str:
    command_text = str(command)
    command_path = Path(command_text)

    if command_path.parent != Path("."):
        if command_path.exists() and command_path.is_file() and os.access(command_path, os.X_OK):
            return str(command_path)
        raise ValidationError(f"required tool is not executable: {command_text}")

    resolved = shutil.which(command_text)
    if resolved is None:
        raise ValidationError(f"required tool not found: {command_text}")
    return resolved


def check_te_annotation_columns(path: str | Path, expected_columns: int = 7) -> Path:
    bed = check_nonempty_file(path, "TE annotation")
    with bed.open("r", encoding="utf-8") as infile:
        for line_number, line in enumerate(infile, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != expected_columns:
                raise ValidationError(
                    f"TE annotation {bed} line {line_number}: "
                    f"expected {expected_columns} tab-separated columns, got {len(fields)}"
                )
    return bed


def check_bam_quickcheck(
    path: str | Path,
    runner: Runner = subprocess.run,
) -> Path:
    bam = check_nonempty_file(path, "BAM")
    cmd = ["samtools", "quickcheck", str(bam)]
    try:
        runner(cmd, check=True, capture_output=True, text=True)
    except FileNotFoundError as exc:
        raise ValidationError(f"required tool not found: {cmd[0]}") from exc
    except subprocess.CalledProcessError as exc:
        stderr = exc.stderr or ""
        raise ValidationError(f"samtools quickcheck failed for {bam}: {stderr}".rstrip()) from exc
    return bam


def check_all_executables(commands: Sequence[str | Path]) -> list[str]:
    return [check_executable(command) for command in commands]
