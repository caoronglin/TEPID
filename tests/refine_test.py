#!/usr/bin/env python3

from tepid import tepid

from tests.helpers import ANNOTATION, Args, copy_test_inputs


def _write_all_samples(tmp_path):
    path = tmp_path / "all_samples.txt"
    path.write_text("run\nother\n")
    return path


def _write_insertions(tmp_path):
    path = tmp_path / "merged_insertions.bed"
    path.write_text("chr5\t7608484\t7608542\tAT4TE57000\tother\n")
    return path


def _write_deletions(tmp_path):
    path = tmp_path / "merged_deletions.bed"
    path.write_text("chr3\t9808122\t9809189\t+\tAT3TE40820\tother\n")
    return path


def _refine_args(tmp_path):
    args = Args()
    args.keep = True
    args.proc = 1
    args.te = str(ANNOTATION)
    args.name = "run"
    args.conc = str(tmp_path / "conc.bam")
    args.split = str(tmp_path / "split.bam")
    args.all_samples = str(_write_all_samples(tmp_path))
    args.prefix = "REFINE_"
    return args


def test_refine_insertions_smoke(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)
    options = _refine_args(tmp_path)
    options.insertions = str(_write_insertions(tmp_path))
    options.deletions = False

    tepid.refine(options)

    assert (tmp_path / "second_pass_insertion_run.bed").exists()
    assert (tmp_path / "second_pass_reads_insertion_run.txt").exists()
    assert (tmp_path / "ambiguous_insertion_run.bed").exists()


def test_refine_deletions_smoke(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)
    options = _refine_args(tmp_path)
    options.insertions = False
    options.deletions = str(_write_deletions(tmp_path))

    tepid.refine(options)

    assert (tmp_path / "second_pass_deletion_run.bed").exists()
    assert (tmp_path / "second_pass_reads_deletion_run.txt").exists()
    assert (tmp_path / "ambiguous_deletion_run.bed").exists()


def test_refine_combined_paths(tmp_path, monkeypatch):
    copy_test_inputs(tmp_path)
    monkeypatch.chdir(tmp_path)
    options = _refine_args(tmp_path)
    options.insertions = str(_write_insertions(tmp_path))
    options.deletions = str(_write_deletions(tmp_path))

    tepid.refine(options)

    assert (tmp_path / "ambiguous_insertion_run.bed").exists()
    assert (tmp_path / "ambiguous_deletion_run.bed").exists()
