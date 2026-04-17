#!/usr/bin/env python3

from pathlib import Path

from tepid import tepid

from tests.helpers import (
    TESTS_DIR,
    assert_discover_outputs,
    copy_test_inputs,
    discover_args,
)


class _FakeBedTool:
    sources = []
    filter_calls = []

    def __init__(self, source):
        self.source = str(source)
        _FakeBedTool.sources.append(self.source)

    def bam_to_bed(self, *args, **kwargs):
        return self

    def saveas(self, *args, **kwargs):
        return self

    def filter(self, func):
        probes = {
            "chr5": ["chr5", "0", "1", "read", "10"],
            "chr3": ["chr3", "0", "1", "read", "10"],
            "q9": ["chr1", "0", "1", "read", "9"],
            "q10": ["chr1", "0", "1", "read", "10"],
        }
        results = {}
        for label, probe in probes.items():
            try:
                results[label] = func(probe)
            except Exception:
                continue
        _FakeBedTool.filter_calls.append(results)
        return self

    def each(self, *args, **kwargs):
        return self

    def sort(self, *args, **kwargs):
        return self

    def cat(self, *args, **kwargs):
        return self

    def pair_to_bed(self, *args, **kwargs):
        return self

    def intersect(self, *args, **kwargs):
        return self

    def merge(self, *args, **kwargs):
        return self

    def moveto(self, *args, **kwargs):
        return self


def _run_stubbed_discover_pe(
    tmp_path, monkeypatch, *, strict=False, mask="", discordant=None
):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)
    _FakeBedTool.sources = []
    _FakeBedTool.filter_calls = []

    calls = {"check_bam": [], "filter_discordant": 0, "annotate_deletions": None}

    def fake_check_bam(path, proc, prefix, make_new_index=False):
        calls["check_bam"].append((path, make_new_index))
        return {"chr1": 1000, "chr3": 1000, "chr5": 1000}

    def fake_filter_discordant(*args, **kwargs):
        calls["filter_discordant"] += 1

    def fake_annotate_deletions(inp, acc, num_reads, bam, mn, p, te_file, prefix):
        calls["annotate_deletions"] = num_reads

    monkeypatch.setattr(tepid, "calc_mean", lambda *args: (100, 25, 100))
    monkeypatch.setattr(tepid, "calc_cov", lambda *args: 60)
    monkeypatch.setattr(tepid, "check_name_sorted", lambda *args: None)
    monkeypatch.setattr(tepid, "check_bam", fake_check_bam)
    monkeypatch.setattr(tepid, "filter_discordant", fake_filter_discordant)
    monkeypatch.setattr(tepid, "convert_split_pairbed", lambda *args: None)
    monkeypatch.setattr(tepid, "create_deletion_coords", lambda *args: None)
    monkeypatch.setattr(tepid, "annotate_deletions", fake_annotate_deletions)
    monkeypatch.setattr(tepid, "remove_temp", lambda *args: None)
    monkeypatch.setattr(tepid.pybedtools, "BedTool", _FakeBedTool)

    discover = discover_args(tmp_path, "run", "conc.bam", "split.bam")
    discover.deletions = True
    discover.strict = strict
    discover.mask = mask
    discover.discordant = discordant if discordant is not None else False
    tepid.discover_pe(discover)

    calls["sources"] = list(_FakeBedTool.sources)
    calls["filter_calls"] = list(_FakeBedTool.filter_calls)
    return calls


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


def test_discover_pe_mask_filters_masked_chromosome_from_outputs(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)

    discover = discover_args(tmp_path, "run", "conc.bam", "split.bam")
    discover.mask = "chr5"
    tepid.discover_pe(discover)

    assert (tmp_path / "insertions_run.bed").read_text() == ""
    assert (tmp_path / "insertion_reads_run.txt").read_text() == ""
    assert (tmp_path / "deletions_run.bed").read_text() == (
        TESTS_DIR / "deletions_test.bed"
    ).read_text()


def test_discover_pe_strict_uses_high_confidence_thresholds(tmp_path, monkeypatch):
    calls = _run_stubbed_discover_pe(
        tmp_path,
        monkeypatch,
        strict=True,
        mask="chr5",
        discordant=str(tmp_path / "external_disc.bam"),
    )

    assert calls["annotate_deletions"] == 12
    assert calls["filter_calls"][1]["q9"] is False
    assert calls["filter_calls"][1]["q10"] is True
    assert calls["filter_calls"][2]["q9"] is False
    assert calls["filter_calls"][2]["q10"] is True


def test_discover_pe_uses_external_discordant_bam_when_supplied(tmp_path, monkeypatch):
    external = tmp_path / "external_disc.bam"
    calls = _run_stubbed_discover_pe(
        tmp_path,
        monkeypatch,
        discordant=str(external),
    )

    assert calls["filter_discordant"] == 0
    assert calls["check_bam"][-1] == (str(external), False)
    assert str(external) in calls["sources"]
    assert not any(source.endswith("disc_sorted.bam") for source in calls["sources"])
