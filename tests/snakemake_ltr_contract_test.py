#!/usr/bin/env python3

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


def test_snakefile_has_make_bins_rule():
    snakefile = SNAKEFILE.read_text()
    assert "rule make_bins" in snakefile
    assert "makewindows" in snakefile


def test_snakefile_uses_scripts_tepid_map_entrypoint():
    text = (PROJECT_ROOT / "Snakefile").read_text()
    assert 'os.path.join(SCRIPTS_DIR, "tepid-map")' in text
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
