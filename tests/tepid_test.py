#!/usr/bin/env python3

from pathlib import Path

from tepid import tepid

from tests.helpers import (
    TESTS_DIR,
    assert_discover_outputs,
    copy_test_inputs,
    discover_args,
)


def test_discover_pe(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)

    discover = discover_args(tmp_path, "run", "conc.bam", "split.bam")
    tepid.discover_pe(discover)

    assert_discover_outputs(tmp_path, "run")
    test_ins = (tmp_path / "insertions_run.bed").read_text().splitlines(keepends=True)
    true_ins = (TESTS_DIR / "insertions_test.bed").read_text().splitlines(keepends=True)
    test_del = (tmp_path / "deletions_run.bed").read_text().splitlines(keepends=True)
    true_del = (TESTS_DIR / "deletions_test.bed").read_text().splitlines(keepends=True)
    test_ins_reads = (
        (tmp_path / "insertion_reads_run.txt").read_text().splitlines(keepends=True)
    )
    true_ins_reads = (
        (TESTS_DIR / "insertion_reads_test.txt").read_text().splitlines(keepends=True)
    )
    test_del_reads = (
        (tmp_path / "deletion_reads_run.txt").read_text().splitlines(keepends=True)
    )
    true_del_reads = (
        (TESTS_DIR / "deletion_reads_test.txt").read_text().splitlines(keepends=True)
    )
    log_text = (tmp_path / "tepid_discover_log_run.txt").read_text()

    assert test_ins == true_ins
    assert test_del == true_del
    assert test_ins_reads == true_ins_reads
    assert test_del_reads == true_del_reads
    assert "Sample run" in log_text
    assert "Using TE annotation" in log_text
    assert "tepid-discover finished normally" in log_text


def test_discover_pe_empty_output(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)

    empty = discover_args(tmp_path, "run", "conc_empty.bam", "split_empty.bam")
    assert tepid.discover_pe(empty) == 1, "Empty output test failed"


def test_discover_pe_reuses_output_names_without_cross_run_pollution(
    tmp_path, monkeypatch
):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)

    discover = discover_args(tmp_path, "run", "conc.bam", "split.bam")
    tepid.discover_pe(discover)

    empty = discover_args(tmp_path, "run", "conc_empty.bam", "split_empty.bam")
    assert tepid.discover_pe(empty) == 1, "Sequential empty output test failed"


def test_discover_pe_insertions_only_skips_deletion_outputs(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)

    discover = discover_args(tmp_path, "run", "conc.bam", "split.bam")
    discover.insertions = True
    tepid.discover_pe(discover)

    assert (tmp_path / "insertions_run.bed").exists()
    assert (tmp_path / "insertion_reads_run.txt").exists()
    assert not (tmp_path / "deletions_run.bed").exists()
    assert not (tmp_path / "deletion_reads_run.txt").exists()


def test_discover_pe_deletions_only_skips_insertion_outputs(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)

    discover = discover_args(tmp_path, "run", "conc.bam", "split.bam")
    discover.deletions = True
    tepid.discover_pe(discover)

    assert (tmp_path / "deletions_run.bed").exists()
    assert (tmp_path / "deletion_reads_run.txt").exists()
    assert not (tmp_path / "insertions_run.bed").exists()
    assert not (tmp_path / "insertion_reads_run.txt").exists()


def test_discover_pe_keep_false_cleans_temp_files(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)

    discover = discover_args(tmp_path, "run", "conc.bam", "split.bam")
    discover.keep = False
    discover.prefix = "KEEPOFF_"
    tepid.discover_pe(discover)

    assert not list(Path(tmp_path).glob("KEEPOFF_*.temp"))
    assert not (tmp_path / "KEEPOFF_disc_sorted.bam").exists()
