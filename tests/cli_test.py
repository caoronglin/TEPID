#!/usr/bin/env python3

import runpy
import re
import subprocess
import sys
import tomllib

import pytest

from tepid import tepid

from tests.helpers import ANNOTATION, PROJECT_ROOT


DISCOVER_SCRIPT = PROJECT_ROOT / "Scripts" / "tepid-discover"
REFINE_SCRIPT = PROJECT_ROOT / "Scripts" / "tepid-refine"
LTR_PIPELINE_SCRIPT = PROJECT_ROOT / "Scripts" / "tepid-ltr-pipeline"
TEPID_MAP_PY = PROJECT_ROOT / "Scripts" / "tepid-map"
TEPID_MAP_SE_PY = PROJECT_ROOT / "Scripts" / "tepid-map-se"
PYPROJECT = PROJECT_ROOT / "pyproject.toml"
SETUP_PY = PROJECT_ROOT / "setup.py"
SETUP_CFG = PROJECT_ROOT / "setup.cfg"
MANIFEST_IN = PROJECT_ROOT / "MANIFEST.in"
VERSIONEER_PY = PROJECT_ROOT / "versioneer.py"
TEPID_VERSION_PY = PROJECT_ROOT / "tepid" / "_version.py"
GITATTRIBUTES = PROJECT_ROOT / ".gitattributes"
CI_WORKFLOW = PROJECT_ROOT / ".github" / "workflows" / "ci.yml"
RELEASE_WORKFLOW = PROJECT_ROOT / ".github" / "workflows" / "release.yml"
ENVIRONMENT_YAML = PROJECT_ROOT / "environment.yml"
EXAMPLE_CONFIG = PROJECT_ROOT / "config.snakemake.example.yaml"
REQUIREMENTS_TXT = PROJECT_ROOT / "requirements.txt"
PY312_CONSTRAINTS = PROJECT_ROOT / "constraints" / "py312.txt"
PY314_CONSTRAINTS = PROJECT_ROOT / "constraints" / "py314.txt"


def test_project_metadata_targets_python_314():
    metadata = PYPROJECT.read_text()
    assert 'requires-python = ">=3.14"' in metadata
    assert 'Programming Language :: Python :: 3.14' in metadata
    assert 'Programming Language :: Python :: 3.12' not in metadata

    legacy_build_files = (
        SETUP_PY,
        SETUP_CFG,
        MANIFEST_IN,
        VERSIONEER_PY,
        TEPID_VERSION_PY,
        GITATTRIBUTES,
        PY312_CONSTRAINTS,
    )
    for legacy_file in legacy_build_files:
        assert not legacy_file.exists(), (
            f"legacy build/runtime file must not remain: "
            f"{legacy_file.relative_to(PROJECT_ROOT)}"
        )

    ci_text = CI_WORKFLOW.read_text()
    release_text = RELEASE_WORKFLOW.read_text()
    environment_text = ENVIRONMENT_YAML.read_text()
    example_config = EXAMPLE_CONFIG.read_text()
    requirements = REQUIREMENTS_TXT.read_text()
    constraints = PY314_CONSTRAINTS.read_text()

    assert 'python-version: "3.14"' in ci_text
    assert 'constraints/py314.txt' in ci_text
    assert "3.12" not in ci_text
    assert "py312" not in ci_text

    assert 'python-version: "3.14"' in release_text
    assert 'constraints/py314.txt' in release_text
    assert "3.12" not in release_text
    assert "py312" not in release_text

    assert "name: tepid-py314" in environment_text
    assert "python=3.14" in environment_text
    assert "snakemake==9.21.0" in environment_text

    assert "tepid-py314" in example_config
    assert "tepid-py312" not in example_config

    assert "# Runtime dependencies mirrored from pyproject.toml." in requirements
    assert "setup.py" not in requirements
    assert "<2.1" not in requirements

    assert "numpy==2.4.4" in constraints
    assert "pybedtools==0.12.0" in constraints
    assert "pysam==0.23.3" in constraints
    assert "pytest==9.0.3" in constraints
    assert "snakemake==9.21.0" in constraints
    assert "build==1.5.0" in constraints
    assert re.search(r"^hatchling==\S+", constraints, re.MULTILINE)
    assert "twine==6.2.0" in constraints
    assert "pip-audit==2.10.0" in constraints

    assert 'python -m pip install build hatchling -c constraints/py314.txt' in ci_text
    assert 'python -m pip install pip-audit -c constraints/py314.txt' in ci_text
    assert 'python -m pip install snakemake -c constraints/py314.txt' in ci_text
    assert 'python -m pip install build hatchling -c constraints/py314.txt' in release_text
    assert 'python -m pip install twine -c constraints/py314.txt' in release_text

    for workflow_text, workflow_name in (
        (ci_text, "ci.yml"),
        (release_text, "release.yml"),
    ):
        for line in workflow_text.splitlines():
            if "python -m pip install" not in line:
                continue
            for package in ("build", "twine", "pip-audit", "snakemake", "hatchling"):
                package_pattern = rf"(^|\s){re.escape(package)}($|\s)"
                if re.search(package_pattern, line):
                    assert "-c constraints/py314.txt" in line, (
                        f"{workflow_name} must install {package} with py314 "
                        f"constraints: {line.strip()}"
                    )

        for line in workflow_text.splitlines():
            if "python -m build" in line and "python -m pip install" not in line:
                assert "--no-isolation" in line, (
                    f"{workflow_name} must build with pinned hatchling via "
                    f"--no-isolation: {line.strip()}"
                )


def test_ci_runs_clean_wheel_and_sdist_cli_smoke_outside_checkout():
    ci_text = CI_WORKFLOW.read_text()

    assert "wheel-smoke" in ci_text
    assert "sdist-smoke" in ci_text
    assert "RUNNER_TEMP" in ci_text
    assert "tepid-map -h" in ci_text
    assert "tepid-map-se -h" in ci_text
    assert "tepid-ltr-pipeline --help" in ci_text
    assert "pip check" in ci_text


def test_ci_validates_mamba_environment_solve():
    ci_text = CI_WORKFLOW.read_text()

    assert "conda-solve" in ci_text
    assert "mamba env create -f environment.yml" in ci_text
    assert "tepid-py314" in ci_text


def test_release_workflow_checks_tag_version_consistency():
    release_text = RELEASE_WORKFLOW.read_text()

    assert "Check tag matches package version" in release_text
    assert "pyproject.toml" in release_text
    assert "tepid.__version__" in release_text
    assert "GITHUB_REF_NAME" in release_text


def test_current_docs_do_not_advertise_py312_workflows():
    current_docs = {
        "README.md": PROJECT_ROOT / "README.md",
        "QUICKSTART.md": PROJECT_ROOT / "QUICKSTART.md",
        "docs/01-Installation.md": PROJECT_ROOT / "docs" / "01-Installation.md",
        "CONTRIBUTING.md": PROJECT_ROOT / "CONTRIBUTING.md",
        "AGENTS.md": PROJECT_ROOT / "AGENTS.md",
    }
    forbidden = (
        "tepid-py312",
        "constraints/py312.txt",
        "Python 3.12",
        "python=3.12",
        ">=3.12",
    )
    for label, path in current_docs.items():
        text = path.read_text()
        for token in forbidden:
            assert token not in text, f"{label} still advertises current {token} workflow"


def test_package_import_exposes_pyproject_version():
    import tepid

    metadata = tomllib.loads(PYPROJECT.read_text())

    assert tepid.__version__ == metadata["project"]["version"]


def test_tepid_discover_dispatches_to_pe(monkeypatch):
    called = {}

    def fake_pe(options):
        called["mode"] = "pe"
        called["mask"] = options.mask
        called["prefix"] = options.prefix

    def fake_se(options):
        called["mode"] = "se"

    monkeypatch.setattr(tepid, "discover_pe", fake_pe)
    monkeypatch.setattr(tepid, "discover_se", fake_se)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            str(DISCOVER_SCRIPT),
            "-n",
            "sample",
            "-c",
            "conc.bam",
            "-s",
            "split.bam",
            "-t",
            str(ANNOTATION),
        ],
    )

    with pytest.raises(SystemExit) as exc:
        runpy.run_path(str(DISCOVER_SCRIPT), run_name="__main__")

    assert exc.value.code == 0

    assert called["mode"] == "pe"
    assert called["mask"] == ""
    assert called["prefix"].endswith("_")


def test_tepid_discover_dispatches_to_se_and_expands_mask(tmp_path, monkeypatch):
    mask_file = tmp_path / "mask.txt"
    mask_file.write_text("chrM,chrC\nchrPt\n")
    called = {}

    def fake_pe(options):
        called["mode"] = "pe"

    def fake_se(options):
        called["mode"] = "se"
        called["mask"] = options.mask

    monkeypatch.setattr(tepid, "discover_pe", fake_pe)
    monkeypatch.setattr(tepid, "discover_se", fake_se)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            str(DISCOVER_SCRIPT),
            "-n",
            "sample",
            "-c",
            "conc.bam",
            "-s",
            "split.bam",
            "-t",
            str(ANNOTATION),
            "--se",
            "--mask",
            str(mask_file),
        ],
    )

    with pytest.raises(SystemExit) as exc:
        runpy.run_path(str(DISCOVER_SCRIPT), run_name="__main__")

    assert exc.value.code == 0

    assert called["mode"] == "se"
    assert called["mask"] == "chrM,chrC,chrPt"


def test_tepid_discover_rejects_unimplemented_statistical_mode(monkeypatch):
    from tepid import cli

    called = {"invoked": False}

    def fake_pe(options):
        called["invoked"] = True

    monkeypatch.setattr(tepid, "discover_pe", fake_pe)

    with pytest.raises(SystemExit) as exc:
        cli.discover_main(
            [
                "-n",
                "sample",
                "-c",
                "conc.bam",
                "-s",
                "split.bam",
                "-t",
                str(ANNOTATION),
                "--statistical",
            ]
        )

    assert exc.value.code == 2
    assert called["invoked"] is False


def test_tepid_refine_rejects_unimplemented_statistical_mode(tmp_path, monkeypatch):
    from tepid import cli

    called = {"invoked": False}
    insertions = tmp_path / "insertions.bed"
    samples = tmp_path / "all_samples.txt"
    insertions.write_text("chr1\t1\t2\n")
    samples.write_text("sample\n")

    def fake_refine(options):
        called["invoked"] = True

    monkeypatch.setattr(tepid, "refine", fake_refine)

    with pytest.raises(SystemExit) as exc:
        cli.refine_main(
            [
                "-i",
                str(insertions),
                "-t",
                str(ANNOTATION),
                "-n",
                "sample",
                "-c",
                "conc.bam",
                "-s",
                "split.bam",
                "-a",
                str(samples),
                "--statistical",
            ]
        )

    assert exc.value.code == 2
    assert called["invoked"] is False


def test_tepid_refine_requires_input_file(tmp_path):
    result = subprocess.run(
        [
            sys.executable,
            str(REFINE_SCRIPT),
            "-t",
            str(ANNOTATION),
            "-n",
            "sample",
            "-c",
            str(tmp_path / "conc.bam"),
            "-s",
            str(tmp_path / "split.bam"),
            "-a",
            str(tmp_path / "all_samples.txt"),
        ],
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode != 0
    assert (
        "Error -- you have not supplied an insertions or deletions file"
        in result.stderr
    )


def test_cli_help_and_version_smoke():
    for script in (DISCOVER_SCRIPT, REFINE_SCRIPT):
        help_result = subprocess.run(
            [sys.executable, str(script), "--help"],
            capture_output=True,
            text=True,
            check=False,
        )
        version_result = subprocess.run(
            [sys.executable, str(script), "--version"],
            capture_output=True,
            text=True,
            check=False,
        )

        assert help_result.returncode == 0
        assert "usage:" in help_result.stdout
        assert version_result.returncode == 0
        assert version_result.stdout.strip()


def test_map_scripts_usage_smoke():
    """映射脚本功能测试（Python 版）。"""
    for script in (TEPID_MAP_PY, TEPID_MAP_SE_PY):
        # --help
        help_result = subprocess.run(
            [sys.executable, str(script), "--help"],
            capture_output=True, text=True, check=False,
        )
        assert help_result.returncode == 0
        assert "tepid-map" in help_result.stdout
        # 必需参数校验 → 非零退出
        missing_args = subprocess.run(
            [sys.executable, str(script), "-x", "/tmp/x", "-y", "/tmp/y"],
            capture_output=True, text=True, check=False,
        )
        assert missing_args.returncode != 0
        assert "error" in missing_args.stderr


def test_ltr_pipeline_cli_help_smoke():
    result = subprocess.run(
        [sys.executable, str(LTR_PIPELINE_SCRIPT), "--help"],
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode == 0
    assert "TEPID LTR helper pipeline commands" in result.stdout


def test_pyproject_declares_ltr_pipeline_script():
    pyproject_text = PYPROJECT.read_text()
    assert 'tepid-ltr-pipeline = "tepid.ltr_pipeline:main"' in pyproject_text


def test_pyproject_declares_console_scripts_for_core_entrypoints():
    metadata = tomllib.loads(PYPROJECT.read_text())
    scripts = metadata["project"]["scripts"]

    assert scripts["tepid-discover"] == "tepid.cli:discover_main"
    assert scripts["tepid-refine"] == "tepid.cli:refine_main"
    assert scripts["tepid-ltr-pipeline"] == "tepid.ltr_pipeline:main"
    assert scripts["tepid-map"] == "tepid.mapping:paired_end_main"
    assert scripts["tepid-map-se"] == "tepid.mapping:single_end_main"


def test_console_entrypoint_module_exists_and_exports_main_functions():
    from tepid import cli

    assert hasattr(cli, "discover_main")
    assert hasattr(cli, "refine_main")


def test_discover_script_delegates_to_package_cli(monkeypatch):
    from tepid import cli

    called = {"ok": False}

    def fake_discover_main(argv=None):
        called["ok"] = True
        return 0

    monkeypatch.setattr(cli, "discover_main", fake_discover_main)
    monkeypatch.setattr(sys, "argv", [str(DISCOVER_SCRIPT)])

    with pytest.raises(SystemExit) as exc:
        runpy.run_path(str(DISCOVER_SCRIPT), run_name="__main__")

    assert exc.value.code == 0

    assert called["ok"] is True


def test_refine_script_delegates_to_package_cli(monkeypatch):
    from tepid import cli

    called = {"ok": False}

    def fake_refine_main(argv=None):
        called["ok"] = True
        return 0

    monkeypatch.setattr(cli, "refine_main", fake_refine_main)
    monkeypatch.setattr(sys, "argv", [str(REFINE_SCRIPT)])

    with pytest.raises(SystemExit) as exc:
        runpy.run_path(str(REFINE_SCRIPT), run_name="__main__")

    assert exc.value.code == 0

    assert called["ok"] is True
