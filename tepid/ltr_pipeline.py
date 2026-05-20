#!/usr/bin/env python3

from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path
from typing import Iterable, TextIO

import pysam

from tepid.validation import ValidationError, check_nonempty_file, check_te_annotation_columns
from tepid.workflow_io import natural_bed_sort_key


LTR_FLAGS = frozenset({69, 101, 117, 133, 165, 181})


def read_samples(path: str | Path) -> list[str]:
    with open(path, "r") as infile:
        return [line.strip() for line in infile if line.strip()]


def _open_text_output(path: str | Path) -> TextIO:
    return open(path, "w")


def _check_existing_file(path: str | Path, label: str) -> Path:
    candidate = Path(path)
    if not candidate.exists():
        raise ValidationError(f"{label} does not exist: {candidate}")
    if not candidate.is_file():
        raise ValidationError(f"{label} is not a file: {candidate}")
    return candidate


def write_flagged_fastq_from_bam(
    bam_path: str | Path,
    fastq_path: str | Path,
    flags: Iterable[int] = LTR_FLAGS,
) -> int:
    keep_flags = set(flags)
    kept = 0
    with (
        pysam.AlignmentFile(str(bam_path), "rb") as bam,
        _open_text_output(fastq_path) as out,
    ):
        for read in bam.fetch(until_eof=True):
            if read.flag not in keep_flags:
                continue
            sequence = read.query_sequence or ""
            qualities = read.qual
            if qualities is None and read.query_qualities is not None:
                qualities = pysam.array_to_qualitystring(read.query_qualities)
            if qualities is None:
                qualities = "I" * len(sequence)
            out.write(f"@{read.query_name}\n{sequence}\n+\n{qualities}\n")
            kept += 1
    return kept


def _is_primary_mapped(read: pysam.AlignedSegment) -> bool:
    return (
        not read.is_unmapped
        and not read.is_secondary
        and not read.is_supplementary
        and read.mapping_quality > 0
        and read.reference_name is not None
        and read.reference_start is not None
        and read.reference_end is not None
    )


def write_unique_insertions_from_sam(
    sam_path: str | Path,
    bed_path: str | Path,
    summary_path: str | Path,
) -> int:
    alignments: dict[str, list[pysam.AlignedSegment]] = defaultdict(list)
    with pysam.AlignmentFile(str(sam_path), "r") as sam:
        for read in sam.fetch(until_eof=True):
            if _is_primary_mapped(read):
                alignments[read.query_name].append(read)

    unique = [reads[0] for reads in alignments.values() if len(reads) == 1]
    unique.sort(
        key=lambda read: (
            read.reference_name,
            read.reference_start,
            read.reference_end,
            read.query_name,
        )
    )

    with _open_text_output(bed_path) as bed:
        for read in unique:
            bed.write(
                f"{read.reference_name}\t{read.reference_start}\t"
                f"{read.reference_end}\t{read.query_name}\n"
            )

    with _open_text_output(summary_path) as summary:
        summary.write(f"unique_insertions\t{len(unique)}\n")

    return len(unique)


def filter_coverage_counts(
    coverage_path: str | Path,
    output_path: str | Path,
    min_count: int = 2,
    count_column: int = 4,
) -> int:
    count_index = count_column - 1
    kept = 0
    with open(coverage_path, "r") as infile, _open_text_output(output_path) as out:
        for line in infile:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= count_index:
                raise ValueError(
                    f"{coverage_path}: expected count column {count_column}, got {len(fields)} columns"
                )
            try:
                count = int(fields[count_index])
            except ValueError:
                raise ValueError(
                    f"{coverage_path}: count column {count_column} is not an integer: {fields[count_index]}"
                )
            if count >= min_count:
                out.write(line if line.endswith("\n") else line + "\n")
                kept += 1
    return kept


def _bed_sort_key(
    line: str,
) -> tuple[tuple[tuple[int, int | str], ...], int, int, str]:
    return natural_bed_sort_key(line)


def write_paste_sorted(input_path: str | Path, output_path: str | Path) -> int:
    with open(input_path, "r") as infile:
        rows = [
            line if line.endswith("\n") else line + "\n"
            for line in infile
            if line.strip()
        ]
    rows.sort(key=_bed_sort_key)
    with _open_text_output(output_path) as out:
        out.writelines(rows)
    return len(rows)


def write_library_summary(
    flagstat_path: str | Path, output_path: str | Path
) -> dict[str, int]:
    totals = {"total_reads": 0, "mapped_reads": 0}
    with open(flagstat_path, "r") as infile:
        for line in infile:
            fields = line.split()
            if not fields:
                continue
            try:
                value = int(fields[0])
            except ValueError:
                continue
            if "in total" in line:
                totals["total_reads"] = value
            elif " mapped " in f" {line} ":
                totals["mapped_reads"] = value
    with _open_text_output(output_path) as out:
        out.write(f"total_reads\t{totals['total_reads']}\n")
        out.write(f"mapped_reads\t{totals['mapped_reads']}\n")
    return totals


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="TEPID LTR helper pipeline commands")
    subcommands = parser.add_subparsers(dest="command", required=True)

    extract = subcommands.add_parser("extract-flagged-fastq")
    extract.add_argument("--bam", required=True)
    extract.add_argument("--out", required=True)

    unique = subcommands.add_parser("unique-insertions")
    unique.add_argument("--sam", required=True)
    unique.add_argument("--bed-out", required=True)
    unique.add_argument("--summary-out", required=True)

    coverage = subcommands.add_parser("filter-coverage")
    coverage.add_argument("--input", required=True)
    coverage.add_argument("--output", required=True)
    coverage.add_argument("--min-count", type=int, default=2)
    coverage.add_argument("--count-column", type=int, default=4)

    paste = subcommands.add_parser("sort-for-paste")
    paste.add_argument("--input", required=True)
    paste.add_argument("--output", required=True)

    library = subcommands.add_parser("library-summary")
    library.add_argument("--flagstat", required=True)
    library.add_argument("--output", required=True)

    preflight = subcommands.add_parser("preflight")
    preflight.add_argument("--fastq", action="append")
    preflight.add_argument("--samples")
    preflight.add_argument("--bins-bed", required=True)
    preflight.add_argument("--te-bed", required=True)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    try:
        if args.command == "extract-flagged-fastq":
            check_nonempty_file(args.bam, "BAM")
            write_flagged_fastq_from_bam(args.bam, args.out)
        elif args.command == "unique-insertions":
            check_nonempty_file(args.sam, "SAM")
            write_unique_insertions_from_sam(args.sam, args.bed_out, args.summary_out)
        elif args.command == "filter-coverage":
            check_nonempty_file(args.input, "coverage file")
            filter_coverage_counts(
                args.input, args.output, args.min_count, args.count_column
            )
        elif args.command == "sort-for-paste":
            _check_existing_file(args.input, "BED input")
            write_paste_sorted(args.input, args.output)
        elif args.command == "library-summary":
            check_nonempty_file(args.flagstat, "flagstat file")
            write_library_summary(args.flagstat, args.output)
        elif args.command == "preflight":
            if not args.samples and not args.fastq:
                parser.error("either --samples or --fastq is required")
            if args.samples:
                check_nonempty_file(args.samples, "samples file")
                samples = read_samples(args.samples)
                if not samples:
                    parser.error("samples file contains no samples")
            if args.fastq:
                for fastq in args.fastq:
                    check_nonempty_file(fastq, "FASTQ")
            if args.bins_bed:
                check_nonempty_file(args.bins_bed, "bin BED")
            if args.te_bed:
                check_te_annotation_columns(args.te_bed)
            print("preflight ok")
        else:
            parser.error(f"unknown command: {args.command}")
    except (ValidationError, ValueError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
