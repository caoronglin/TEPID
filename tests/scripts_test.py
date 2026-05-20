#!/usr/bin/env python3

import os
import subprocess
import sys
import textwrap

from tests.helpers import PROJECT_ROOT


MERGE_INSERTIONS = PROJECT_ROOT / "Scripts" / "merge_insertions.py"
MERGE_DELETIONS = PROJECT_ROOT / "Scripts" / "merge_deletions.py"
FLIP_DELETIONS = PROJECT_ROOT / "Scripts" / "flip_deletions.py"
GENOTYPE = PROJECT_ROOT / "Scripts" / "genotype.py"
TEPID_MAP_PY = PROJECT_ROOT / "Scripts" / "tepid-map"
TEPID_MAP_SE_PY = PROJECT_ROOT / "Scripts" / "tepid-map-se"
SMOKE_SCRIPT = PROJECT_ROOT / ".github" / "scripts" / "smoke-discover-refine.sh"


def make_executable(path, content):
    path.write_text(textwrap.dedent(content))
    path.chmod(0o755)


def install_mapping_stubs(bin_dir, log_path):
    make_executable(
        bin_dir / "bowtie2",
        f"""#!/bin/sh
        printf 'bowtie2:' >> "{log_path}"
        for arg in "$@"; do
          printf '[%s]' "$arg" >> "{log_path}"
        done
        printf '\n' >> "{log_path}"
        printf 'stub\n'
        """,
    )
    make_executable(
        bin_dir / "yaha",
        f"""#!/bin/sh
        printf 'yaha:' >> "{log_path}"
        for arg in "$@"; do
          printf '[%s]' "$arg" >> "{log_path}"
        done
        printf '\n' >> "{log_path}"
        printf 'stub\n'
        """,
    )
    make_executable(
        bin_dir / "samblaster",
        f"""#!/bin/sh
        printf 'samblaster:' >> "{log_path}"
        for arg in "$@"; do
          printf '[%s]' "$arg" >> "{log_path}"
        done
        printf '\n' >> "{log_path}"
        out_fastq=''
        split_sam=''
        while [ "$#" -gt 0 ]; do
          case "$1" in
            -u)
              shift
              out_fastq=$1
              ;;
            -s)
              shift
              split_sam=$1
              ;;
          esac
          shift
        done
        if [ -n "$out_fastq" ]; then
          : > "$out_fastq"
        fi
        if [ -n "$split_sam" ]; then
          : > "$split_sam"
        fi
        cat >/dev/null
        """,
    )
    make_executable(
        bin_dir / "samtools",
        f"""#!/bin/sh
        printf 'samtools:' >> "{log_path}"
        for arg in "$@"; do
          printf '[%s]' "$arg" >> "{log_path}"
        done
        printf '\n' >> "{log_path}"
        subcommand=$1
        shift
        case "$subcommand" in
          view)
            printf '@SQ\tSN:chr1\tLN:1000\n'
            printf 'read1\t0\tchr1\t1\t255\t10M\t*\t0\t0\tACGT\t!!!!\n'
            ;;
          bam2fq)
            printf '@read1\nACGT\n+\n!!!!\n'
            ;;
          sort)
            out=''
            while [ "$#" -gt 0 ]; do
              if [ "$1" = '-o' ]; then
                shift
                out=$1
              fi
              shift
            done
            : > "$out"
            ;;
          index)
            : > "$1.bai"
            ;;
        esac
        """,
    )


def install_smoke_command_stubs(bin_dir):
    make_executable(
        bin_dir / "tepid-discover",
        """#!/bin/sh
        case "$1" in
          --help)
            printf 'discover help\n'
            exit 0
            ;;
        esac
        printf 'chr1\t1\t2\n' > insertions_run.bed
        printf 'chr1\t3\t4\n' > deletions_run.bed
        printf '>0\treadA\n' > insertion_reads_run.txt
        printf '>0\treadB\n' > deletion_reads_run.txt
        printf 'discover ok\n' > tepid_discover_log_run.txt
        """,
    )
    make_executable(
        bin_dir / "tepid-refine",
        """#!/bin/sh
        case "$1" in
          --help)
            printf 'refine help\n'
            exit 0
            ;;
        esac
        : > second_pass_insertion_run.bed
        : > second_pass_deletion_run.bed
        : > ambiguous_insertion_run.bed
        : > ambiguous_deletion_run.bed
        """,
    )
    make_executable(
        bin_dir / "tepid-map",
        """#!/bin/sh
        [ "$1" = "-h" ] && printf 'map help\n'
        exit 0
        """,
    )
    make_executable(
        bin_dir / "tepid-map-se",
        """#!/bin/sh
        [ "$1" = "-h" ] && printf 'map-se help\n'
        exit 0
        """,
    )


def test_merge_insertions_merges_accessions(tmp_path):
    for sample in ("sampleA", "sampleB"):
        sample_dir = tmp_path / sample
        sample_dir.mkdir()
        (sample_dir / f"insertions_{sample}.bed").write_text(
            "chr5\t7608484\t7608542\tchr4\t12269420\t12269612\tAT4TE57000\t0\n"
        )

    subprocess.run(
        [sys.executable, str(MERGE_INSERTIONS), "-f", "insertions"],
        cwd=tmp_path,
        check=True,
    )

    merged_fields = (tmp_path / "insertions.bed").read_text().strip().split("\t")
    assert merged_fields[:7] == [
        "chr5",
        "7608484",
        "7608542",
        "chr4",
        "12269420",
        "12269612",
        "AT4TE57000",
    ]
    assert set(merged_fields[7].split(",")) == {"sampleA", "sampleB"}
    assert (tmp_path / "insertions_poly_te.bed").exists()


def test_merge_insertions_handles_literal_filename_prefix(tmp_path):
    prefix = "insertions;touch owned"
    for sample in ("sampleA", "sampleB"):
        sample_dir = tmp_path / sample
        sample_dir.mkdir()
        (sample_dir / f"{prefix}_{sample}.bed").write_text(
            "chr5\t7608484\t7608542\tchr4\t12269420\t12269612\tAT4TE57000\t0\n"
        )

    subprocess.run(
        [sys.executable, str(MERGE_INSERTIONS), "-f", prefix],
        cwd=tmp_path,
        check=True,
    )

    merged = tmp_path / f"{prefix}.bed"
    poly = tmp_path / f"{prefix}_poly_te.bed"
    assert merged.exists()
    assert poly.exists()
    assert not (tmp_path / "owned").exists()
    assert not (tmp_path / "owned.bed").exists()
    poly_fields = poly.read_text().strip().split("\t")
    assert poly_fields[:4] == ["chr5", "7608484", "7608542", "AT4TE57000"]
    assert set(poly_fields[4].split(",")) == {"sampleA", "sampleB"}


def test_merge_deletions_merges_accessions(tmp_path):
    for sample in ("sampleA", "sampleB"):
        sample_dir = tmp_path / sample
        sample_dir.mkdir()
        (sample_dir / f"deletions_{sample}.bed").write_text(
            "chr3\t9808122\t9809189\t+\tAT3TE40820\t0\n"
        )

    subprocess.run(
        [sys.executable, str(MERGE_DELETIONS), "-f", "deletions"],
        cwd=tmp_path,
        check=True,
    )

    merged_fields = (tmp_path / "deletions.bed").read_text().strip().split("\t")
    assert merged_fields[:5] == ["chr3", "9808122", "9809189", "+", "AT3TE40820"]
    assert set(merged_fields[5].split(",")) == {"sampleA", "sampleB"}


def test_merge_deletions_skips_header_rows(tmp_path):
    for sample in ("sampleA", "sampleB"):
        sample_dir = tmp_path / sample
        sample_dir.mkdir()
        (sample_dir / f"deletions_{sample}.bed").write_text(
            "ins_chr\tstart\tend\tstrand\tte\taccessions\n"
            "chr3\t9808122\t9809189\t+\tAT3TE40820\t0\n"
        )

    subprocess.run(
        [sys.executable, str(MERGE_DELETIONS), "-f", "deletions"],
        cwd=tmp_path,
        check=True,
    )

    merged_fields = (tmp_path / "deletions.bed").read_text().strip().split("\t")
    assert merged_fields[:5] == ["chr3", "9808122", "9809189", "+", "AT3TE40820"]
    assert set(merged_fields[5].split(",")) == {"sampleA", "sampleB"}


def test_flip_deletions_inverts_accessions(tmp_path):
    samples = tmp_path / "samples.txt"
    deletions = tmp_path / "deletions.bed"
    output = tmp_path / "flipped.bed"
    samples.write_text("sampleA\nsampleB\n")
    deletions.write_text("chr3\t9808122\t9809189\t+\tAT3TE40820\tsampleA\n")

    subprocess.run(
        [
            sys.executable,
            str(FLIP_DELETIONS),
            "-s",
            str(samples),
            "-d",
            str(deletions),
            "-r",
            "ref",
            "-o",
            str(output),
        ],
        check=True,
    )

    fields = output.read_text().strip().split("\t")
    assert fields[:4] == ["chr3", "9808122", "9809189", "AT3TE40820"]
    assert fields[4].split(",") == ["ref", "sampleB"]


def test_genotype_filters_ambiguous_accessions(tmp_path):
    samples = tmp_path / "samples.txt"
    merged = tmp_path / "merged_insertions.bed"
    ambiguous = tmp_path / "ambiguous_insertions.bed"
    samples.write_text("sampleA\nsampleB\n")
    merged.write_text(
        "chr5\t7608484\t7608542\tchr4\t12269420\t12269612\tAT4TE57000\tsampleA\n"
    )
    ambiguous.write_text(
        "chr5\t7608484\t7608542\tchr4\t12269420\t12269612\tAT4TE57000\tsampleB\n"
    )

    result = subprocess.run(
        [
            sys.executable,
            str(GENOTYPE),
            "-i",
            "-a",
            str(ambiguous),
            "-m",
            str(merged),
            "-s",
            str(samples),
            "-r",
            "ref",
        ],
        capture_output=True,
        text=True,
        check=True,
    )

    assert (
        result.stdout.strip()
        == "chr5\t7608484\t7608542\tchr4\t12269420\t12269612\tAT4TE57000\tsampleA\tref"
    )


def test_genotype_filters_all_ambiguous_opposite_accessions(tmp_path):
    samples = tmp_path / "samples.txt"
    merged = tmp_path / "merged_insertions.bed"
    ambiguous = tmp_path / "ambiguous_insertions.bed"
    samples.write_text("sampleA\nsampleB\nsampleC\n")
    merged.write_text(
        "chr5\t7608484\t7608542\tchr4\t12269420\t12269612\tAT4TE57000\tsampleA\n"
    )
    ambiguous.write_text(
        "chr5\t7608484\t7608542\tchr4\t12269420\t12269612\tAT4TE57000\tref,sampleB,sampleC\n"
    )

    result = subprocess.run(
        [
            sys.executable,
            str(GENOTYPE),
            "-i",
            "-a",
            str(ambiguous),
            "-m",
            str(merged),
            "-s",
            str(samples),
            "-r",
            "ref",
        ],
        capture_output=True,
        text=True,
        check=True,
    )

    assert result.stdout.rstrip("\n") == (
        "chr5\t7608484\t7608542\tchr4\t12269420\t12269612\tAT4TE57000\tsampleA\t"
    )


def test_genotype_module_import_is_side_effect_free():
    import tepid.cohort.genotype as genotype

    assert hasattr(genotype, "main")
    assert hasattr(genotype, "genotype")


def test_flip_deletions_module_import_is_side_effect_free():
    import tepid.cohort.flip_deletions as flip_deletions

    assert hasattr(flip_deletions, "main")
    assert hasattr(flip_deletions, "filter_del")


def test_merge_insertions_module_import_is_side_effect_free():
    import tepid.cohort.merge_insertions as merge_insertions

    assert hasattr(merge_insertions, "main")


def test_merge_deletions_module_import_is_side_effect_free():
    import tepid.cohort.merge_deletions as merge_deletions

    assert hasattr(merge_deletions, "main")


def test_tepid_map_recursive_handles_spaces_in_fastq_names(tmp_path):
    sample_dir = tmp_path / "sample run"
    sample_dir.mkdir()
    (sample_dir / "leaf sample_1.fastq").write_text("@r1\nACGT\n+\n!!!!\n")
    (sample_dir / "leaf sample_2.fastq").write_text("@r2\nTGCA\n+\n!!!!\n")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log_path = tmp_path / "commands.log"
    install_mapping_stubs(bin_dir, log_path)

    result = subprocess.run(
        [sys.executable, str(TEPID_MAP_PY),
         "-x", "/tmp/index path", "-y", "/tmp/yaha index",
         "-p", "2", "-s", "500", "-r"],
        cwd=tmp_path,
        env={"PATH": f"{bin_dir}:{os.environ['PATH']}"},
        check=False,
    )
    assert result.returncode == 0


def test_tepid_map_se_recursive_handles_spaces_in_fastq_names(tmp_path):
    sample_dir = tmp_path / "single end"
    sample_dir.mkdir()
    (sample_dir / "leaf sample.fastq").write_text("@r1\nACGT\n+\n!!!!\n")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log_path = tmp_path / "commands.log"
    install_mapping_stubs(bin_dir, log_path)

    result = subprocess.run(
        [sys.executable, str(TEPID_MAP_SE_PY),
         "-x", "/tmp/index path", "-y", "/tmp/yaha index",
         "-p", "2", "-r"],
        cwd=tmp_path,
        env={"PATH": f"{bin_dir}:{os.environ['PATH']}"},
        check=False,
    )
    assert result.returncode == 0


def test_smoke_script_artifact_dir_exports_real_output_names(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    install_smoke_command_stubs(bin_dir)
    artifact_dir = tmp_path / "artifacts"

    subprocess.run(
        [
            "bash",
            str(SMOKE_SCRIPT),
            "--check-cli-help",
            "--artifact-dir",
            str(artifact_dir),
        ],
        cwd=PROJECT_ROOT,
        env={"PATH": f"{bin_dir}:{os.environ['PATH']}"},
        check=True,
    )

    for expected in [
        "insertions_run.bed",
        "deletions_run.bed",
        "insertion_reads_run.txt",
        "deletion_reads_run.txt",
        "tepid_discover_log_run.txt",
        "second_pass_insertion_run.bed",
        "second_pass_deletion_run.bed",
        "ambiguous_insertion_run.bed",
        "ambiguous_deletion_run.bed",
    ]:
        assert (artifact_dir / expected).exists(), f"missing artifact: {expected}"


def test_smoke_script_artifact_dir_requires_value(tmp_path):
    result = subprocess.run(
        ["bash", str(SMOKE_SCRIPT), "--artifact-dir"],
        cwd=PROJECT_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode != 0
    assert "missing value for --artifact-dir" in result.stderr


def test_python_map_help_smoke():
    """Python 版 tepid-map --help 可用。"""
    result = subprocess.run(
        [sys.executable, str(TEPID_MAP_PY), "--help"],
        capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0
    assert "tepid-map" in result.stdout


def test_python_map_se_help_smoke():
    """Python 版 tepid-map-se --help 可用。"""
    result = subprocess.run(
        [sys.executable, str(TEPID_MAP_SE_PY), "--help"],
        capture_output=True, text=True, check=False,
    )
    assert result.returncode == 0
    assert "tepid-map-se" in result.stdout


def test_python_map_non_recursive_with_stubs(tmp_path):
    """Python 版非递归模式，用 stub 工具验证参数传递。"""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log_path = tmp_path / "commands.log"
    install_mapping_stubs(bin_dir, log_path)
    (tmp_path / "sample_1.fastq").write_text("@r1\nACGT\n+\n!!!!\n")
    (tmp_path / "sample_2.fastq").write_text("@r2\nTGCA\n+\n!!!!\n")

    subprocess.run(
        [sys.executable, str(TEPID_MAP_PY),
         "-x", "/tmp/bt2", "-y", "/tmp/yaha",
         "-p", "2", "-s", "500", "-n", "sample",
         "-1", str(tmp_path / "sample_1.fastq"),
         "-2", str(tmp_path / "sample_2.fastq")],
        cwd=tmp_path,
        env={"PATH": f"{bin_dir}:{os.environ['PATH']}"},
        check=True,
    )
    log_text = log_path.read_text()
    assert "bowtie2:" in log_text
    assert "yaha:" in log_text
    assert "[/tmp/bt2]" in log_text


def test_python_map_handles_spaces_in_names(tmp_path):
    """Python 版递归模式运行无误。"""
    sample_dir = tmp_path / "sample run"
    sample_dir.mkdir()
    (sample_dir / "leaf sample_1.fastq").write_text("@r1\nACGT\n+\n!!!!\n")
    (sample_dir / "leaf sample_2.fastq").write_text("@r2\nTGCA\n+\n!!!!\n")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    log_path = tmp_path / "commands.log"
    install_mapping_stubs(bin_dir, log_path)

    result = subprocess.run(
        [sys.executable, str(TEPID_MAP_PY),
         "-x", "/tmp/bt2", "-y", "/tmp/yaha",
         "-p", "2", "-s", "500", "-r"],
        cwd=tmp_path,
        env={"PATH": f"{bin_dir}:{os.environ['PATH']}"},
        check=False,
    )
    assert result.returncode == 0


def test_tepid_map_wrapper_delegates_to_mapping_module():
    text = TEPID_MAP_PY.read_text()
    assert "from tepid.mapping import paired_end_main" in text
    assert "raise SystemExit(paired_end_main())" in text
    assert "subprocess.Popen" not in text


def test_tepid_map_se_wrapper_delegates_to_mapping_module():
    text = TEPID_MAP_SE_PY.read_text()
    assert "from tepid.mapping import single_end_main" in text
    assert "raise SystemExit(single_end_main())" in text
    assert "subprocess.Popen" not in text
