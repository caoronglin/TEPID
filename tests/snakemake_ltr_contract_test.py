#!/usr/bin/env python3

import pytest

from tests.helpers import PROJECT_ROOT


SNAKEFILE = PROJECT_ROOT / "Snakefile"
CONFIG = PROJECT_ROOT / "config.snakemake.example.yaml"
ENVIRONMENT = PROJECT_ROOT / "environment.yml"


def test_ltr_workflow_uses_dynamic_bins_and_coverage():
    snakefile = SNAKEFILE.read_text()
    config = CONFIG.read_text()

    assert "bins_size" in snakefile
    assert "BINS_SIZE" in snakefile
    assert "bins_size:" in config
    assert "coverage" in snakefile


def test_ltr_workflow_uses_legacy_like_default_mapping_parameters():
    snakefile = SNAKEFILE.read_text()
    assert "--time --end-to-end -k 1 --very-fast" in snakefile
    assert "--min-count" in snakefile
    assert "--count-column 4" in snakefile


def test_snakefile_defaults_are_portable_without_lab_specific_absolute_paths():
    snakefile = SNAKEFILE.read_text()
    assert "/mnt/data" not in snakefile
    assert "/DATA2/" not in snakefile


def test_snakemake_config_exposes_optional_mamba_wrapper_toggle():
    config = CONFIG.read_text()
    assert "use_mamba_run: false" in config


def test_snakefile_supports_kingfisher_and_tepid_commands():
    snakefile = SNAKEFILE.read_text()
    assert 'wrap_command("kingfisher")' in snakefile
    assert 'wrap_command("tepid-discover")' in snakefile
    assert 'wrap_command("tepid-refine")' in snakefile


def test_snakemake_config_defaults_are_portable():
    config = CONFIG.read_text()
    assert "/mnt/data" not in config
    assert "/DATA2/" not in config


def test_environment_includes_kingfisher_for_sra_fetch_rule():
    environment = ENVIRONMENT.read_text()
    assert "- kingfisher" in environment


def test_snakefile_has_checkpoint_rules_for_resumption():
    snakefile = SNAKEFILE.read_text()
    assert "checkpoint_download" in snakefile
    assert "checkpoint_mapping" in snakefile
    assert "checkpoint_remap" in snakefile


def test_snakefile_has_thread_config_for_core_allocation():
    snakefile = SNAKEFILE.read_text()
    assert "THREADS_ALIGN" in snakefile
    assert "THREADS_DOWNLOAD" in snakefile
    assert "THREADS_COMPRESS" in snakefile


def test_snakefile_mentions_provenance_report_outputs():
    snakefile = SNAKEFILE.read_text()

    assert "output/report" in snakefile
    assert "versions.tsv" in snakefile
    assert "output_manifest.tsv" in snakefile


def test_snakefile_has_make_bins_rule():
    snakefile = SNAKEFILE.read_text()
    assert "rule make_bins" in snakefile
    assert "makewindows" in snakefile


def test_snakefile_declares_preflight_rule():
    snakefile = SNAKEFILE.read_text()

    assert "rule preflight" in snakefile
    assert ".preflight.ok" in snakefile
    assert "tepid-ltr-pipeline" in snakefile
    assert "preflight" in snakefile
    assert "--samples" in snakefile
    assert "--bins-bed" in snakefile
    assert "--te-bed" in snakefile


def test_snakefile_uses_scripts_tepid_map_entrypoint():
    text = (PROJECT_ROOT / "Snakefile").read_text()
    assert 'os.path.join(SCRIPTS_DIR, "tepid-map")' in text
    assert 'wrap_command(f\'python "{TEPID_MAP_PY}"\')' in text or 'wrap_command(f"python \"{TEPID_MAP_PY}\"")' in text
    assert 'scripts", "tepid_map.py"' not in text


def test_snakefile_defines_threads_extract_or_removes_reference():
    text = (PROJECT_ROOT / "Snakefile").read_text()
    assert "THREADS_EXTRACT" not in text


def test_snakefile_final_matrix_name_is_bin_size_aware():
    text = (PROJECT_ROOT / "Snakefile").read_text()
    assert "FINAL_LTR_MATRIX" in text
    assert 'final_LTR_{BINS_SIZE}bp_matrix.tsv' in text
    assert "final_LTR_10bins_matrix.tsv" not in text


def test_snakefile_merge_matrix_depends_on_ltr_bin_counts():
    text = (PROJECT_ROOT / "Snakefile").read_text()
    assert "rule ltr_bin_counts" in text
    assert "{sample}_bin_counts.txt" in text
    assert "write_ltr_matrix" in text
    assert "for sample in SAMPLES" in text


def test_snakemake_dry_run_parses_ltr_pipeline_or_matrix(tmp_path):
    import shutil
    import subprocess

    if shutil.which("snakemake") is None:
        pytest.skip("snakemake not installed")

    samples_file = tmp_path / "samples.txt"
    bins_bed = tmp_path / "bins.bed"
    te_bed = tmp_path / "te.bed"
    genome_fasta = tmp_path / "genome.fa"
    genome_fai = tmp_path / "genome.fa.fai"
    te_fasta = tmp_path / "te.fa"
    config_file = tmp_path / "snakemake.yaml"
    output_dir = tmp_path / "output"

    samples_file.write_text("sampleA\n")
    bins_bed.write_text("chr1\t0\t100\n")
    te_bed.write_text("chr1\t0\t100\tTE1\t0\t+\n")
    genome_fasta.write_text(">chr1\n" + "A" * 100 + "\n")
    genome_fai.write_text("chr1\t100\t6\t100\t101\n")
    te_fasta.write_text(">TE1\n" + "A" * 20 + "\n")
    config_file.write_text(
        "\n".join(
            [
                f"dir: {output_dir}",
                f"samples_file: {samples_file}",
                f"bins_bed: {bins_bed}",
                f"te_bed: {te_bed}",
                f"genome_fasta: {genome_fasta}",
                f"genome_fai: {genome_fai}",
                f"te_fasta: {te_fasta}",
                "use_mamba_run: false",
            ]
        )
        + "\n"
    )

    result = subprocess.run(
        [
            "snakemake",
            "-s",
            str(SNAKEFILE),
            "-n",
            "--cores",
            "1",
            "--configfile",
            str(config_file),
            "ltr_pipeline_all",
        ],
        check=False,
        capture_output=True,
        text=True,
        cwd=PROJECT_ROOT,
    )
    assert result.returncode == 0, f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
