#!/usr/bin/env python3

from pathlib import Path

from tepid.discover.outputs import discover_output_paths
from tepid.refine.outputs import refine_output_paths


def test_discover_output_paths_preserve_legacy_names(tmp_path):
    paths = discover_output_paths("sampleA", tmp_path)
    assert paths.insertions_bed == tmp_path / "insertions_sampleA.bed"
    assert paths.deletions_bed == tmp_path / "deletions_sampleA.bed"
    assert paths.insertion_reads == tmp_path / "insertion_reads_sampleA.txt"
    assert paths.deletion_reads == tmp_path / "deletion_reads_sampleA.txt"
    assert paths.log == tmp_path / "tepid_discover_log_sampleA.txt"


def test_refine_output_paths_preserve_legacy_names(tmp_path):
    paths = refine_output_paths("sampleA", tmp_path)
    assert paths.second_pass_insertion == tmp_path / "second_pass_insertion_sampleA.bed"
    assert paths.second_pass_deletion == tmp_path / "second_pass_deletion_sampleA.bed"
    assert paths.second_pass_reads_insertion == tmp_path / "second_pass_reads_insertion_sampleA.txt"
    assert paths.second_pass_reads_deletion == tmp_path / "second_pass_reads_deletion_sampleA.txt"
    assert paths.ambiguous_insertion == tmp_path / "ambiguous_insertion_sampleA.bed"
    assert paths.ambiguous_deletion == tmp_path / "ambiguous_deletion_sampleA.bed"
