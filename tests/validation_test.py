import stat
import subprocess

import pytest

from tepid.validation import (
    ValidationError,
    check_all_executables,
    check_bam_quickcheck,
    check_executable,
    check_nonempty_file,
    check_te_annotation_columns,
)


def test_check_nonempty_file_rejects_missing_file(tmp_path):
    missing = tmp_path / "missing.fastq"

    with pytest.raises(ValidationError, match="missing FASTQ does not exist"):
        check_nonempty_file(missing, "FASTQ")


def test_check_nonempty_file_rejects_empty_file(tmp_path):
    empty = tmp_path / "empty.bed"
    empty.write_text("")

    with pytest.raises(ValidationError, match="BED is empty"):
        check_nonempty_file(empty, "BED")


def test_check_nonempty_file_accepts_nonempty_file(tmp_path):
    path = tmp_path / "reads.fastq"
    path.write_text("@r1\nACGT\n+\n!!!!\n")

    assert check_nonempty_file(path, "FASTQ") == path


def test_check_executable_finds_tool_on_path(tmp_path, monkeypatch):
    tool = tmp_path / "samtools"
    tool.write_text("#!/bin/sh\nexit 0\n")
    tool.chmod(tool.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", str(tmp_path))

    assert check_executable("samtools") == str(tool)


def test_check_executable_rejects_missing_tool(monkeypatch):
    monkeypatch.setenv("PATH", "")

    with pytest.raises(ValidationError, match="required tool not found: bowtie2"):
        check_executable("bowtie2")


def test_check_te_annotation_columns_accepts_seven_column_tepid_bed(tmp_path):
    bed = tmp_path / "te.bed"
    bed.write_text("chr1\t10\t20\t+\tTE1\tGypsy\tLTR\n")

    assert check_te_annotation_columns(bed) == bed


def test_check_te_annotation_columns_rejects_wrong_column_count(tmp_path):
    bed = tmp_path / "bad_te.bed"
    bed.write_text("chr1\t10\t20\tTE1\n")

    with pytest.raises(ValidationError, match="expected 7 tab-separated columns"):
        check_te_annotation_columns(bed)


def test_check_bam_quickcheck_runs_samtools(tmp_path):
    bam = tmp_path / "sample.bam"
    bam.write_text("not a real bam, stub handles it")
    calls = []

    def fake_run(cmd, check, capture_output, text):
        calls.append(cmd)
        return subprocess.CompletedProcess(cmd, 0, "", "")

    assert check_bam_quickcheck(bam, runner=fake_run) == bam
    assert calls == [["samtools", "quickcheck", str(bam)]]


def test_check_bam_quickcheck_reports_failure(tmp_path):
    bam = tmp_path / "bad.bam"
    bam.write_text("bad")

    def fake_run(cmd, check, capture_output, text):
        raise subprocess.CalledProcessError(1, cmd, stderr="bad bam")

    with pytest.raises(ValidationError, match="samtools quickcheck failed"):
        check_bam_quickcheck(bam, runner=fake_run)


def test_check_bam_quickcheck_reports_missing_samtools(tmp_path):
    bam = tmp_path / "missing_samtools.bam"
    bam.write_text("bad")

    def fake_run(cmd, check, capture_output, text):
        raise FileNotFoundError("samtools")

    with pytest.raises(ValidationError, match="required tool not found: samtools"):
        check_bam_quickcheck(bam, runner=fake_run)


def test_check_all_executables_returns_resolved_paths(tmp_path, monkeypatch):
    tool = tmp_path / "bowtie2"
    tool.write_text("#!/bin/sh\nexit 0\n")
    tool.chmod(tool.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", str(tmp_path))

    assert check_all_executables(["bowtie2"]) == [str(tool)]
