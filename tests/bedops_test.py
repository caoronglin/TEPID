#!/usr/bin/env python3

from tepid import bedops


def test_bedops_exposes_legacy_interval_helpers():
    assert hasattr(bedops, "overlap")
    assert hasattr(bedops, "convert_split_pairbed")
    assert hasattr(bedops, "create_deletion_coords")
    assert hasattr(bedops, "merge_bed")


def test_overlap_matches_legacy_overlap_behavior():
    assert bedops.overlap(10, 20, 15, 25) is True
    assert bedops.overlap(10, 20, 21, 30) is False
