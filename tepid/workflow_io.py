#!/usr/bin/env python3

from __future__ import annotations

import re
from pathlib import Path


def final_ltr_matrix_name(bin_size: int) -> str:
    if bin_size <= 0:
        raise ValueError(f"bin_size must be positive, got {bin_size}")
    return f"final_LTR_{bin_size}bp_matrix.tsv"


def _natural_token_key(value: str) -> tuple[tuple[int, int | str], ...]:
    tokens: list[tuple[int, int | str]] = []
    for part in re.findall(r"\d+|\D+", value):
        if part.isdigit():
            tokens.append((0, int(part)))
        else:
            tokens.append((1, part.lower()))
    return tuple(tokens)


def _parse_int(value: str, default: int = 0) -> int:
    try:
        return int(value)
    except ValueError:
        return default


def natural_bed_sort_key(line: str) -> tuple[tuple[tuple[int, int | str], ...], int, int, str]:
    fields = line.rstrip("\r\n").split("\t")
    chrom = fields[0] if fields and fields[0] else ""
    start = _parse_int(fields[1]) if len(fields) > 1 else 0
    end = _parse_int(fields[2]) if len(fields) > 2 else 0
    return _natural_token_key(chrom), start, end, line


def read_bin_count_file(path: str | Path) -> dict[str, int]:
    counts: dict[str, int] = {}
    path = Path(path)
    with path.open("r") as infile:
        for raw_line in infile:
            if not raw_line.strip():
                continue
            fields = raw_line.rstrip("\r\n").split("\t")
            if len(fields) < 4:
                raise ValueError(f"{path}: expected at least 4 columns, got {len(fields)}")
            chrom = fields[0]
            start = int(fields[1])
            end = int(fields[2])
            try:
                count = int(fields[3])
            except ValueError as exc:
                raise ValueError(
                    f"{path}: count column is not an integer: {fields[3]}"
                ) from exc
            counts[f"{chrom}:{start}-{end}"] = count
    return counts


def _bin_sort_key(bin_id: str) -> tuple[tuple[tuple[int, int | str], ...], int, int, str]:
    chrom, coordinates = bin_id.split(":", 1)
    start_text, end_text = coordinates.split("-", 1)
    return _natural_token_key(chrom), int(start_text), int(end_text), bin_id


def write_ltr_matrix(sample_counts: dict[str, str | Path], output_path: str | Path) -> None:
    sample_order = list(sample_counts)
    sample_bin_counts = {
        sample: read_bin_count_file(path)
        for sample, path in sample_counts.items()
    }
    all_bins = sorted(
        {bin_id for counts in sample_bin_counts.values() for bin_id in counts},
        key=_bin_sort_key,
    )

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w") as out:
        out.write("Bin_ID")
        for sample in sample_order:
            out.write(f"\t{sample}")
        out.write("\n")

        for bin_id in all_bins:
            out.write(bin_id)
            for sample in sample_order:
                out.write(f"\t{sample_bin_counts[sample].get(bin_id, 0)}")
            out.write("\n")
