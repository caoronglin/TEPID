#!/usr/bin/env python3
"""TEPID 映射流程编排。

提供 paired-end / single-end 两条映射管线，以及对应 CLI 入口。
"""

from __future__ import annotations

import argparse
import gzip
import shutil
import subprocess
import sys
from contextlib import ExitStack
from pathlib import Path
from typing import Iterable


def _run(cmd: list[str], cwd: str | Path | None = None) -> None:
    subprocess.run(cmd, cwd=cwd, check=True)


def _run_pipeline(commands: list[list[str]], cwd: str | Path | None = None) -> None:
    if not commands:
        return

    processes: list[subprocess.Popen[bytes]] = []
    with ExitStack() as stack:
        previous_stdout = None
        for index, cmd in enumerate(commands):
            proc = subprocess.Popen(
                cmd,
                cwd=cwd,
                stdin=previous_stdout,
                stdout=subprocess.PIPE if index < len(commands) - 1 else None,
            )
            processes.append(proc)
            if previous_stdout is not None:
                previous_stdout.close()
            previous_stdout = proc.stdout
            if proc.stdout is not None:
                stack.callback(proc.stdout.close)

        return_codes = [proc.wait() for proc in processes]

    for cmd, return_code in zip(commands, return_codes, strict=True):
        if return_code != 0:
            raise subprocess.CalledProcessError(return_code, cmd)


def _gzip_fastqs(directory: Path) -> None:
    for fastq in directory.glob("*.fastq"):
        gz_path = fastq.with_name(fastq.name + ".gz")
        with fastq.open("rb") as src, gzip.open(gz_path, "wb") as dst:
            shutil.copyfileobj(src, dst)
        fastq.unlink()


def _cleanup(path: Path) -> None:
    path.unlink(missing_ok=True)


def _resolve_input_path(path: str | Path) -> str:
    return str(Path(path).resolve())


def _filter_clipped_sam_rows(sam_output: bytes) -> bytes:
    rows: list[bytes] = []
    for line in sam_output.splitlines():
        if not line or line.startswith(b"@"):
            continue
        fields = line.decode("utf-8").split("\t")
        if len(fields) >= 6 and ("H" in fields[5] or "S" in fields[5]):
            rows.append(line)
    if not rows:
        return b""
    return b"\n".join(rows) + b"\n"


def _samtools_bam2fq(data: bytes, cwd: Path) -> bytes:
    if not data:
        return b""
    result = subprocess.run(
        ["samtools", "bam2fq", "-n", "-"],
        cwd=cwd,
        input=data,
        stdout=subprocess.PIPE,
        check=True,
    )
    return result.stdout


def map_paired_end_sample(
    bt2_index: str,
    yaha_index: str,
    threads: int,
    ins_size: int,
    name: str,
    fastq1: str | Path,
    fastq2: str | Path,
    gzip_fastq: bool = False,
    cwd: str | Path | None = None,
) -> None:
    workdir = Path(cwd).resolve() if cwd is not None else Path.cwd()
    unsorted_bam = workdir / f"{name}_unsort.bam"
    umap_fastq = workdir / f"{name}.umap.fastq"
    split_sam = workdir / f"{name}.split.sam"
    split_bam = workdir / f"{name}.split.bam"
    sorted_bam = workdir / f"{name}.bam"

    _run_pipeline(
        [
            [
                "bowtie2",
                "--local",
                "--dovetail",
                "-p",
                str(threads),
                "--fr",
                "-q",
                "-R5",
                "-N1",
                "-x",
                bt2_index,
                "-X",
                str(ins_size),
                "-1",
                _resolve_input_path(fastq1),
                "-2",
                _resolve_input_path(fastq2),
            ],
            ["samblaster", "-e", "-u", str(umap_fastq)],
            ["samtools", "view", "-b", "-", "-o", str(unsorted_bam)],
        ],
        cwd=workdir,
    )

    _run_pipeline(
        [
            [
                "yaha",
                "-t",
                str(threads),
                "-x",
                yaha_index,
                "-q",
                str(umap_fastq),
                "-L",
                "11",
                "-H",
                "2000",
                "-M",
                "15",
                "-osh",
                "stdout",
            ],
            ["samblaster", "-s", str(split_sam)],
        ],
        cwd=workdir,
    )

    _run(
        [
            "samtools",
            "view",
            "-Sb",
            "-@",
            str(threads),
            str(split_sam),
            "-o",
            str(split_bam),
        ],
        cwd=workdir,
    )
    _cleanup(split_sam)

    _run(
        ["samtools", "sort", "-@", str(threads), "-o", str(sorted_bam), str(unsorted_bam)],
        cwd=workdir,
    )
    _cleanup(unsorted_bam)
    _run(["samtools", "index", str(sorted_bam)], cwd=workdir)

    if gzip_fastq:
        _gzip_fastqs(workdir)


def map_single_end_sample(
    bt2_index: str,
    yaha_index: str,
    threads: int,
    name: str,
    fastq: str | Path,
    gzip_fastq: bool = False,
    cwd: str | Path | None = None,
) -> None:
    workdir = Path(cwd).resolve() if cwd is not None else Path.cwd()
    unsorted_bam = workdir / f"{name}_unsort.bam"
    umap_fastq = workdir / f"{name}.umap.fastq"
    split_sam = workdir / f"{name}.split.sam"
    split_bam = workdir / f"{name}.split.bam"
    sorted_bam = workdir / f"{name}.bam"

    _run_pipeline(
        [
            [
                "bowtie2",
                "--local",
                "--dovetail",
                "-p",
                str(threads),
                "--fr",
                "-q",
                "-R5",
                "-N1",
                "-x",
                bt2_index,
                "-U",
                _resolve_input_path(fastq),
            ],
            ["samtools", "view", "-b", "-", "-o", str(unsorted_bam)],
        ],
        cwd=workdir,
    )

    umap_fastq.write_bytes(b"")
    header = subprocess.run(
        ["samtools", "view", "-H", str(unsorted_bam)],
        cwd=workdir,
        stdout=subprocess.PIPE,
        check=True,
    ).stdout
    all_alignments = subprocess.run(
        ["samtools", "view", str(unsorted_bam)],
        cwd=workdir,
        stdout=subprocess.PIPE,
        check=True,
    ).stdout
    clipped_rows = _filter_clipped_sam_rows(all_alignments)
    unmapped = subprocess.run(
        ["samtools", "view", "-b", "-f", "4", str(unsorted_bam)],
        cwd=workdir,
        stdout=subprocess.PIPE,
        check=True,
    ).stdout

    clipped_fastq = _samtools_bam2fq(header + clipped_rows, workdir)
    unmapped_fastq = _samtools_bam2fq(unmapped, workdir)
    umap_fastq.write_bytes(clipped_fastq + unmapped_fastq)

    _run_pipeline(
        [
            [
                "yaha",
                "-t",
                str(threads),
                "-x",
                yaha_index,
                "-q",
                str(umap_fastq),
                "-L",
                "11",
                "-H",
                "2000",
                "-M",
                "15",
                "-osh",
                "stdout",
            ],
            ["samblaster", "-s", str(split_sam)],
        ],
        cwd=workdir,
    )

    _run(
        [
            "samtools",
            "view",
            "-Sb",
            "-@",
            str(threads),
            str(split_sam),
            "-o",
            str(split_bam),
        ],
        cwd=workdir,
    )
    _cleanup(split_sam)

    _run(
        ["samtools", "sort", "-@", str(threads), "-o", str(sorted_bam), str(unsorted_bam)],
        cwd=workdir,
    )
    _cleanup(unsorted_bam)
    _run(["samtools", "index", str(sorted_bam)], cwd=workdir)

    if gzip_fastq:
        _gzip_fastqs(workdir)


def _paired_fastqs(directory: Path) -> Iterable[tuple[str, Path, Path]]:
    for fastq1 in sorted(directory.glob("*_1.fastq*")):
        name = fastq1.name.rsplit("_1.fastq", 1)[0]
        suffix = fastq1.name[len(name) + len("_1.fastq"):]
        fastq2 = directory / f"{name}_2.fastq{suffix}"
        if fastq2.exists():
            yield name, fastq1, fastq2


def paired_end_main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="tepid-map — paired-end bowtie2 + yaha mapping")
    parser.add_argument("-x", required=True, help="bowtie2 index prefix")
    parser.add_argument("-y", required=True, help="yaha index prefix")
    parser.add_argument("-p", type=int, default=1, help="threads")
    parser.add_argument("-s", type=int, default=500, help="mean insert size")
    parser.add_argument("-n", help="sample name")
    parser.add_argument("-1", dest="fastq1", help="R1 FASTQ")
    parser.add_argument("-2", dest="fastq2", help="R2 FASTQ")
    parser.add_argument("-r", "--recursive", action="store_true", help="map each child directory")
    parser.add_argument("-z", action="store_true", help="gzip generated FASTQ files")
    args = parser.parse_args(argv)

    if args.recursive:
        root = Path.cwd()
        for directory in sorted(path for path in root.rglob("*") if path.is_dir()):
            for name, fastq1, fastq2 in _paired_fastqs(directory):
                map_paired_end_sample(
                    args.x,
                    args.y,
                    args.p,
                    args.s,
                    name,
                    fastq1,
                    fastq2,
                    gzip_fastq=args.z,
                    cwd=directory,
                )
    else:
        if not args.n or not args.fastq1 or not args.fastq2:
            parser.error("non-recursive mode requires -n, -1, and -2")
        map_paired_end_sample(
            args.x,
            args.y,
            args.p,
            args.s,
            args.n,
            args.fastq1,
            args.fastq2,
            gzip_fastq=args.z,
            cwd=Path.cwd(),
        )
    return 0


def single_end_main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="tepid-map-se — single-end bowtie2 + yaha mapping")
    parser.add_argument("-x", required=True, help="bowtie2 index prefix")
    parser.add_argument("-y", required=True, help="yaha index prefix")
    parser.add_argument("-p", type=int, default=1, help="threads")
    parser.add_argument("-n", help="sample name")
    parser.add_argument("-q", help="FASTQ")
    parser.add_argument("-r", "--recursive", action="store_true", help="map each child directory")
    parser.add_argument("-z", action="store_true", help="gzip generated FASTQ files")
    args = parser.parse_args(argv)

    if args.recursive:
        root = Path.cwd()
        for directory in sorted(path for path in root.rglob("*") if path.is_dir()):
            for fastq in sorted(directory.glob("*.fastq*")):
                name = fastq.name.rsplit(".fastq", 1)[0]
                map_single_end_sample(
                    args.x,
                    args.y,
                    args.p,
                    name,
                    fastq,
                    gzip_fastq=args.z,
                    cwd=directory,
                )
    else:
        if not args.n or not args.q:
            parser.error("non-recursive mode requires -n and -q")
        map_single_end_sample(
            args.x,
            args.y,
            args.p,
            args.n,
            args.q,
            gzip_fastq=args.z,
            cwd=Path.cwd(),
        )
    return 0
