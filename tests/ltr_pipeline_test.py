#!/usr/bin/env python3

from pathlib import Path

import pysam
import pytest

from tepid import ltr_pipeline


def _aligned_read(name, flag, start=0, mapq=60, sequence="ACGT"):
    read = pysam.AlignedSegment()
    read.query_name = name
    read.query_sequence = sequence
    read.flag = flag
    read.reference_id = 0
    read.reference_start = start
    read.mapping_quality = mapq
    read.cigartuples = ((0, len(sequence)),)
    read.query_qualities = pysam.qualitystring_to_array("I" * len(sequence))
    return read


def test_read_samples_ignores_blank_lines_and_trims_names(tmp_path):
    samples = tmp_path / "sv3.txt"
    samples.write_text("sampleA\n\n sampleB \n")

    assert ltr_pipeline.read_samples(samples) == ["sampleA", "sampleB"]


def test_write_flagged_fastq_from_bam_keeps_ltr_flags(tmp_path):
    bam_path = tmp_path / "ltr.bam"
    fastq_path = tmp_path / "ltr.fq"
    header = {"HD": {"VN": "1.0"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    with pysam.AlignmentFile(bam_path, "wb", header=header) as bam:
        bam.write(_aligned_read("keep69", 69, 10))
        bam.write(_aligned_read("drop0", 0, 20))
        bam.write(_aligned_read("keep181", 181, 30))

    kept = ltr_pipeline.write_flagged_fastq_from_bam(bam_path, fastq_path)

    assert kept == 2
    assert fastq_path.read_text() == (
        "@keep69\nACGT\n+\nIIII\n@keep181\nACGT\n+\nIIII\n"
    )


def test_write_unique_insertions_from_sam_keeps_single_primary_alignment(tmp_path):
    sam_path = tmp_path / "sample.sam"
    bed_path = tmp_path / "sample-vs-LTRinsertion_unique.bed"
    summary_path = tmp_path / "sample_unique-sum.txt"
    header = {"HD": {"VN": "1.0"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    with pysam.AlignmentFile(sam_path, "w", header=header) as sam:
        sam.write(_aligned_read("unique", 0, 10))
        sam.write(_aligned_read("multi", 0, 20))
        sam.write(_aligned_read("multi", 0, 40))
        sam.write(_aligned_read("secondary", 256, 50))
        sam.write(_aligned_read("lowmapq", 0, 60, mapq=0))

    count = ltr_pipeline.write_unique_insertions_from_sam(
        sam_path, bed_path, summary_path
    )

    assert count == 1
    assert bed_path.read_text() == "chr1\t10\t14\tunique\n"
    assert summary_path.read_text() == "unique_insertions\t1\n"


def test_filter_coverage_counts_keeps_bins_with_minimum_count(tmp_path):
    coverage = tmp_path / "coverage.bed"
    filtered = tmp_path / "per10kb.bed"
    coverage.write_text("chr1\t0\t1000\t1\nchr1\t1000\t2000\t2\nchr1\t2000\t3000\t4\n")

    kept = ltr_pipeline.filter_coverage_counts(coverage, filtered, min_count=2)

    assert kept == 2
    assert filtered.read_text() == ("chr1\t1000\t2000\t2\nchr1\t2000\t3000\t4\n")


def test_filter_coverage_counts_rejects_missing_count_column(tmp_path):
    coverage = tmp_path / "coverage.bed"
    coverage.write_text("chr1\t0\t100\n")
    out = tmp_path / "out.bed"
    with pytest.raises(ValueError, match="expected count column 4"):
        ltr_pipeline.filter_coverage_counts(coverage, out, min_count=2, count_column=4)


def test_filter_coverage_counts_rejects_non_integer_count(tmp_path):
    coverage = tmp_path / "coverage.bed"
    coverage.write_text("chr1\t0\t100\tNA\n")
    out = tmp_path / "out.bed"
    with pytest.raises(ValueError, match="count column 4 is not an integer"):
        ltr_pipeline.filter_coverage_counts(coverage, out, min_count=2, count_column=4)


def test_filter_coverage_cli_reports_bad_count_column(tmp_path, capsys):
    coverage = tmp_path / "coverage.bed"
    coverage.write_text("chr1\t0\t100\tbad\n")
    out = tmp_path / "out.bed"

    with pytest.raises(SystemExit) as excinfo:
        ltr_pipeline.main(
            [
                "filter-coverage",
                "--input",
                str(coverage),
                "--output",
                str(out),
                "--count-column",
                "4",
            ]
        )

    assert excinfo.value.code == 2
    assert "count column 4 is not an integer" in capsys.readouterr().err


def test_preflight_validates_core_inputs(tmp_path, capsys):
    fastq = tmp_path / "reads.fq"
    bins = tmp_path / "bins.bed"
    te = tmp_path / "te.bed"
    fastq.write_text("@read1\nACGT\n+\nIIII\n")
    bins.write_text("chr1\t0\t1000\n")
    te.write_text("chr1\t10\t20\tLTR\t0\t+\tfamily\n")

    result = ltr_pipeline.main(
        [
            "preflight",
            "--fastq",
            str(fastq),
            "--bins-bed",
            str(bins),
            "--te-bed",
            str(te),
        ]
    )

    assert result == 0
    assert "preflight ok" in capsys.readouterr().out


def test_preflight_rejects_bad_te_annotation(tmp_path, capsys):
    fastq = tmp_path / "reads.fq"
    bins = tmp_path / "bins.bed"
    te = tmp_path / "te.bed"
    fastq.write_text("@read1\nACGT\n+\nIIII\n")
    bins.write_text("chr1\t0\t1000\n")
    te.write_text("chr1\t10\t20\tLTR\n")

    with pytest.raises(SystemExit) as excinfo:
        ltr_pipeline.main(
            [
                "preflight",
                "--fastq",
                str(fastq),
                "--bins-bed",
                str(bins),
                "--te-bed",
                str(te),
            ]
        )

    assert excinfo.value.code == 2
    assert "expected 7 tab-separated columns" in capsys.readouterr().err


def test_preflight_rejects_empty_samples_file(tmp_path, capsys):
    samples = tmp_path / "samples.txt"
    bins = tmp_path / "bins.bed"
    te = tmp_path / "te.bed"
    samples.write_text("\n")
    bins.write_text("chr1\t0\t1000\n")
    te.write_text("chr1\t1\t10\tTE1\t.\t+\tfam\n")

    with pytest.raises(SystemExit) as excinfo:
        ltr_pipeline.main(
            [
                "preflight",
                "--samples",
                str(samples),
                "--bins-bed",
                str(bins),
                "--te-bed",
                str(te),
            ]
        )

    assert excinfo.value.code == 2
    assert "samples file contains no samples" in capsys.readouterr().err


def test_preflight_rejects_missing_samples_file(tmp_path, capsys):
    samples = tmp_path / "missing-samples.txt"
    bins = tmp_path / "bins.bed"
    te = tmp_path / "te.bed"
    bins.write_text("chr1\t0\t1000\n")
    te.write_text("chr1\t1\t10\tTE1\t.\t+\tfam\n")

    with pytest.raises(SystemExit) as excinfo:
        ltr_pipeline.main(
            [
                "preflight",
                "--samples",
                str(samples),
                "--bins-bed",
                str(bins),
                "--te-bed",
                str(te),
            ]
        )

    assert excinfo.value.code == 2
    assert "samples file" in capsys.readouterr().err


def test_preflight_requires_samples_or_fastq_when_core_files_present(tmp_path, capsys):
    bins = tmp_path / "bins.bed"
    te = tmp_path / "te.bed"
    bins.write_text("chr1\t0\t1000\n")
    te.write_text("chr1\t1\t10\tTE1\t.\t+\tfam\n")

    with pytest.raises(SystemExit) as excinfo:
        ltr_pipeline.main(
            [
                "preflight",
                "--bins-bed",
                str(bins),
                "--te-bed",
                str(te),
            ]
        )

    assert excinfo.value.code == 2
    assert "either --samples or --fastq is required" in capsys.readouterr().err


def test_preflight_validates_fastq_even_with_samples(tmp_path, capsys):
    samples = tmp_path / "samples.txt"
    missing_fastq = tmp_path / "missing.fq"
    bins = tmp_path / "bins.bed"
    te = tmp_path / "te.bed"
    samples.write_text("sampleA\n")
    bins.write_text("chr1\t0\t1000\n")
    te.write_text("chr1\t1\t10\tTE1\t.\t+\tfam\n")

    with pytest.raises(SystemExit) as excinfo:
        ltr_pipeline.main(
            [
                "preflight",
                "--samples",
                str(samples),
                "--fastq",
                str(missing_fastq),
                "--bins-bed",
                str(bins),
                "--te-bed",
                str(te),
            ]
        )

    assert excinfo.value.code == 2
    assert "FASTQ" in capsys.readouterr().err


def test_preflight_requires_core_inputs(capsys):
    with pytest.raises(SystemExit) as excinfo:
        ltr_pipeline.main(["preflight"])

    assert excinfo.value.code == 2
    assert "--fastq" in capsys.readouterr().err


def test_write_paste_sorted_orders_by_genomic_coordinates(tmp_path):
    unsorted = tmp_path / "per10kb.bed"
    sorted_out = tmp_path / "per10kb-for_paste.txt"
    unsorted.write_text("chr2\t1000\t2000\t3\nchr1\t1000\t2000\t2\nchr1\t0\t1000\t5\n")

    count = ltr_pipeline.write_paste_sorted(unsorted, sorted_out)

    assert count == 3
    assert sorted_out.read_text() == (
        "chr1\t0\t1000\t5\nchr1\t1000\t2000\t2\nchr2\t1000\t2000\t3\n"
    )


def test_sort_for_paste_cli_rejects_missing_input(tmp_path, capsys):
    missing = tmp_path / "missing.bed"
    out = tmp_path / "out.bed"

    with pytest.raises(SystemExit) as excinfo:
        ltr_pipeline.main(["sort-for-paste", "--input", str(missing), "--output", str(out)])

    assert excinfo.value.code == 2
    assert "does not exist" in capsys.readouterr().err


def test_sort_for_paste_cli_allows_empty_input(tmp_path):
    empty = tmp_path / "empty.bed"
    empty.write_text("")
    out = tmp_path / "out.bed"

    result = ltr_pipeline.main(
        ["sort-for-paste", "--input", str(empty), "--output", str(out)]
    )

    assert result == 0
    assert out.exists()
    assert out.read_text() == ""


def test_write_library_summary_extracts_flagstat_totals(tmp_path):
    flagstat = tmp_path / "sample-library.txt"
    summary = tmp_path / "sample-library_change.txt"
    flagstat.write_text(
        "123 + 0 in total (QC-passed reads + QC-failed reads)\n"
        "77 + 0 mapped (62.60% : N/A)\n"
    )

    result = ltr_pipeline.write_library_summary(flagstat, summary)

    assert result == {"total_reads": 123, "mapped_reads": 77}
    assert summary.read_text() == "total_reads\t123\nmapped_reads\t77\n"
