#!/usr/bin/env python3

from pathlib import Path

import pysam

from tepid import tepid


def _write_unsorted_bam(path: Path):
    header = {"HD": {"VN": "1.0", "SO": "unsorted"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for name, start in (("read_b", 200), ("read_a", 50)):
            read = pysam.AlignedSegment()
            read.query_name = name
            read.query_sequence = "A" * 50
            read.flag = 0
            read.reference_id = 0
            read.reference_start = start
            read.mapping_quality = 60
            read.cigartuples = ((0, 50),)
            read.next_reference_id = 0
            read.next_reference_start = start + 100
            read.template_length = 150
            read.query_qualities = pysam.qualitystring_to_array("I" * 50)
            bam.write(read)


def test_check_bam_contract_sorts_and_indexes_in_place(tmp_path):
    source = tmp_path / "input.bam"
    _write_unsorted_bam(source)

    returned_sizes = tepid.check_bam(str(source), 1, str(tmp_path / "TMP_"))

    assert returned_sizes == {"chr1": 1000}
    assert source.exists()
    assert (tmp_path / "input.bam.bai").exists()

    with pysam.AlignmentFile(str(source), "rb") as bam:
        assert bam.header["HD"]["SO"] == "coordinate"


def test_check_name_sorted_contract_rewrites_same_path(tmp_path):
    source = tmp_path / "split_input.bam"
    _write_unsorted_bam(source)

    tepid.check_name_sorted(str(source), 1, str(tmp_path / "TMP_"))

    assert source.exists()
    with pysam.AlignmentFile(str(source), "rb") as bam:
        assert bam.header["HD"]["SO"] == "queryname"


def test_bam_module_exposes_legacy_preparation_functions():
    from tepid import bam

    assert hasattr(bam, "check_bam")
    assert hasattr(bam, "check_name_sorted")
    assert hasattr(bam, "calc_mean")
    assert hasattr(bam, "calc_cov")
    assert hasattr(bam, "calc_read_length")
