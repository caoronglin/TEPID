#!/usr/bin/env python3

from tepid.provenance import file_sha256, write_key_value_tsv


def test_file_sha256_returns_stable_digest(tmp_path):
    path = tmp_path / "input.txt"
    path.write_text("abc\n")

    assert file_sha256(path) == "edeaaff3f1774ad2888673770c6d64097e391bc362d7d6fb34982ddf0efd18cb"


def test_write_key_value_tsv_writes_header_and_rows(tmp_path):
    output = tmp_path / "versions.tsv"
    write_key_value_tsv(output, [("python", "3.14"), ("tepid", "0.8.0")])

    assert output.read_text() == "key\tvalue\npython\t3.14\ntepid\t0.8.0\n"
