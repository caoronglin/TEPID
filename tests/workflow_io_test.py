import pytest

from tepid.workflow_io import (
    final_ltr_matrix_name,
    natural_bed_sort_key,
    read_bin_count_file,
    write_ltr_matrix,
)


def test_final_ltr_matrix_name_uses_bin_size():
    assert final_ltr_matrix_name(100) == "final_LTR_100bp_matrix.tsv"
    assert final_ltr_matrix_name(1000) == "final_LTR_1000bp_matrix.tsv"


@pytest.mark.parametrize("bin_size", [0, -1])
def test_final_ltr_matrix_name_rejects_non_positive_bin_size(bin_size):
    with pytest.raises(ValueError):
        final_ltr_matrix_name(bin_size)


def test_natural_bed_sort_key_sorts_chromosomes_numerically():
    rows = [
        "chr10\t1\t2\t1\n",
        "chr2\t1\t2\t1\n",
        "chr1\t10\t20\t1\n",
        "chr1\t2\t3\t1\n",
    ]
    assert sorted(rows, key=natural_bed_sort_key) == [
        "chr1\t2\t3\t1\n",
        "chr1\t10\t20\t1\n",
        "chr2\t1\t2\t1\n",
        "chr10\t1\t2\t1\n",
    ]


def test_write_ltr_matrix_joins_sample_counts(tmp_path):
    a = tmp_path / "sampleA_bin_counts.txt"
    b = tmp_path / "sampleB_bin_counts.txt"
    a.write_text("chr1\t0\t100\t2\nchr1\t100\t200\t0\n")
    b.write_text("chr1\t0\t100\t5\nchr2\t0\t100\t1\n")
    out = tmp_path / "matrix.tsv"
    write_ltr_matrix({"sampleA": a, "sampleB": b}, out)
    assert out.read_text() == (
        "Bin_ID\tsampleA\tsampleB\n"
        "chr1:0-100\t2\t5\n"
        "chr1:100-200\t0\t0\n"
        "chr2:0-100\t0\t1\n"
    )


def test_read_bin_count_file_rejects_short_rows(tmp_path):
    path = tmp_path / "sample_bin_counts.txt"
    path.write_text("chr1\t0\t100\n")

    with pytest.raises(ValueError, match="expected at least 4 columns"):
        read_bin_count_file(path)


def test_read_bin_count_file_rejects_non_integer_count(tmp_path):
    path = tmp_path / "sample_bin_counts.txt"
    path.write_text("chr1\t0\t100\tNA\n")

    with pytest.raises(ValueError, match="count column is not an integer"):
        read_bin_count_file(path)
