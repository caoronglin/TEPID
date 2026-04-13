#!/usr/bin/env python3

from pathlib import Path

from tepid import tepid

from tests.helpers import copy_test_inputs, discover_args


def test_discover_se_smoke(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)

    discover = discover_args(tmp_path, "run", "conc.bam", "split.bam")
    result = tepid.discover_se(discover)

    assert result is None
    log_text = (tmp_path / "tepid_discover_log_run.txt").read_text()
    assert "Sample run" in log_text
    assert "read length = 96 bp" in log_text
    assert "tepid-discover finished normally" in log_text
    assert (tmp_path / "insertions_run.bed").exists()


def test_discover_se_empty_output(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)

    discover = discover_args(tmp_path, "run", "conc_empty.bam", "split_empty.bam")
    result = tepid.discover_se(discover)

    assert result == 1
    assert (tmp_path / "tepid_discover_log_run.txt").exists()


def test_discover_se_insertions_only_skips_deletion_outputs(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)

    discover = discover_args(tmp_path, "run", "conc.bam", "split.bam")
    discover.insertions = True
    tepid.discover_se(discover)

    assert (tmp_path / "insertions_run.bed").exists()
    assert (tmp_path / "insertion_reads_run.txt").exists()
    assert not (tmp_path / "deletions_run.bed").exists()
    assert not (tmp_path / "deletion_reads_run.txt").exists()


def test_discover_se_deletions_only_skips_insertion_outputs(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)

    discover = discover_args(tmp_path, "run", "conc.bam", "split.bam")
    discover.deletions = True
    tepid.discover_se(discover)

    assert (tmp_path / "deletions_run.bed").exists()
    assert (tmp_path / "deletion_reads_run.txt").exists()
    assert not (tmp_path / "insertions_run.bed").exists()
    assert not (tmp_path / "insertion_reads_run.txt").exists()


def test_discover_se_keep_false_cleans_temp_files(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)

    discover = discover_args(tmp_path, "run", "conc.bam", "split.bam")
    discover.keep = False
    discover.prefix = "SEKEEP_"
    tepid.discover_se(discover)

    assert not list(Path(tmp_path).glob("SEKEEP_*.temp"))
    assert not (tmp_path / "SEKEEP_disc_sorted.bam").exists()


def test_calc_read_length_falls_back_when_no_non_scaffold_contig(monkeypatch):
    class FakeRead:
        def __init__(self, reference_length):
            self.reference_length = reference_length

    class FakeBam:
        def __init__(self):
            self.header = {"SQ": [{"SN": "scaffold_1"}]}

        def fetch(self, *args, **kwargs):
            if kwargs.get("until_eof"):
                return iter([FakeRead(100), FakeRead(102)])
            return iter(())

        def close(self):
            return None

    monkeypatch.setattr(tepid.pysam, "AlignmentFile", lambda *args, **kwargs: FakeBam())

    assert tepid.calc_read_length("fake.bam") == 101
