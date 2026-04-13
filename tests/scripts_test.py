#!/usr/bin/env python3

import subprocess
import sys

from tests.helpers import PROJECT_ROOT


MERGE_INSERTIONS = PROJECT_ROOT / "Scripts" / "merge_insertions.py"
MERGE_DELETIONS = PROJECT_ROOT / "Scripts" / "merge_deletions.py"
FLIP_DELETIONS = PROJECT_ROOT / "Scripts" / "flip_deletions.py"
GENOTYPE = PROJECT_ROOT / "Scripts" / "genotype.py"


def test_merge_insertions_merges_accessions(tmp_path):
    for sample in ("sampleA", "sampleB"):
        sample_dir = tmp_path / sample
        sample_dir.mkdir()
        (sample_dir / f"insertions_{sample}.bed").write_text(
            "chr5\t7608484\t7608542\tchr4\t12269420\t12269612\tAT4TE57000\t0\n"
        )

    subprocess.run(
        [sys.executable, str(MERGE_INSERTIONS), "-f", "insertions"],
        cwd=tmp_path,
        check=True,
    )

    merged_fields = (tmp_path / "insertions.bed").read_text().strip().split("\t")
    assert merged_fields[:7] == [
        "chr5",
        "7608484",
        "7608542",
        "chr4",
        "12269420",
        "12269612",
        "AT4TE57000",
    ]
    assert set(merged_fields[7].split(",")) == {"sampleA", "sampleB"}
    assert (tmp_path / "insertions_poly_te.bed").exists()


def test_merge_deletions_merges_accessions(tmp_path):
    for sample in ("sampleA", "sampleB"):
        sample_dir = tmp_path / sample
        sample_dir.mkdir()
        (sample_dir / f"deletions_{sample}.bed").write_text(
            "chr3\t9808122\t9809189\t+\tAT3TE40820\t0\n"
        )

    subprocess.run(
        [sys.executable, str(MERGE_DELETIONS), "-f", "deletions"],
        cwd=tmp_path,
        check=True,
    )

    merged_fields = (tmp_path / "deletions.bed").read_text().strip().split("\t")
    assert merged_fields[:5] == ["chr3", "9808122", "9809189", "+", "AT3TE40820"]
    assert set(merged_fields[5].split(",")) == {"sampleA", "sampleB"}


def test_flip_deletions_inverts_accessions(tmp_path):
    samples = tmp_path / "samples.txt"
    deletions = tmp_path / "deletions.bed"
    output = tmp_path / "flipped.bed"
    samples.write_text("sampleA\nsampleB\n")
    deletions.write_text("chr3\t9808122\t9809189\t+\tAT3TE40820\tsampleA\n")

    subprocess.run(
        [
            sys.executable,
            str(FLIP_DELETIONS),
            "-s",
            str(samples),
            "-d",
            str(deletions),
            "-r",
            "ref",
            "-o",
            str(output),
        ],
        check=True,
    )

    fields = output.read_text().strip().split("\t")
    assert fields[:4] == ["chr3", "9808122", "9809189", "AT3TE40820"]
    assert fields[4].split(",") == ["ref", "sampleB"]


def test_genotype_filters_ambiguous_accessions(tmp_path):
    samples = tmp_path / "samples.txt"
    merged = tmp_path / "merged_insertions.bed"
    ambiguous = tmp_path / "ambiguous_insertions.bed"
    samples.write_text("sampleA\nsampleB\n")
    merged.write_text(
        "chr5\t7608484\t7608542\tchr4\t12269420\t12269612\tAT4TE57000\tsampleA\n"
    )
    ambiguous.write_text(
        "chr5\t7608484\t7608542\tchr4\t12269420\t12269612\tAT4TE57000\tsampleB\n"
    )

    result = subprocess.run(
        [
            sys.executable,
            str(GENOTYPE),
            "-i",
            "-a",
            str(ambiguous),
            "-m",
            str(merged),
            "-s",
            str(samples),
            "-r",
            "ref",
        ],
        capture_output=True,
        text=True,
        check=True,
    )

    assert (
        result.stdout.strip()
        == "chr5\t7608484\t7608542\tchr4\t12269420\t12269612\tAT4TE57000\tsampleA\tref"
    )
