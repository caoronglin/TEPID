#!/usr/bin/env python3

import runpy
import subprocess
import sys

from tepid import tepid

from tests.helpers import ANNOTATION, PROJECT_ROOT


DISCOVER_SCRIPT = PROJECT_ROOT / "Scripts" / "tepid-discover"
REFINE_SCRIPT = PROJECT_ROOT / "Scripts" / "tepid-refine"
MAP_SCRIPT = PROJECT_ROOT / "Scripts" / "tepid-map"
MAP_SE_SCRIPT = PROJECT_ROOT / "Scripts" / "tepid-map-se"
LTR_PIPELINE_SCRIPT = PROJECT_ROOT / "Scripts" / "tepid-ltr-pipeline"
SETUP_SCRIPT = PROJECT_ROOT / "setup.py"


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

    runpy.run_path(str(DISCOVER_SCRIPT), run_name="__main__")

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

    runpy.run_path(str(DISCOVER_SCRIPT), run_name="__main__")

    assert called["mode"] == "se"
    assert called["mask"] == "chrM,chrC,chrPt"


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
    for script in (MAP_SCRIPT, MAP_SE_SCRIPT):
        no_args = subprocess.run(
            ["bash", str(script)],
            capture_output=True,
            text=True,
            check=False,
        )
        help_result = subprocess.run(
            ["bash", str(script), "-h"],
            capture_output=True,
            text=True,
            check=False,
        )
        bad_option = subprocess.run(
            ["bash", str(script), "-Q"],
            capture_output=True,
            text=True,
            check=False,
        )

        assert no_args.returncode == 1
        assert "show help and exit" in no_args.stdout
        assert help_result.returncode == 0
        assert "show help and exit" in help_result.stdout
        assert bad_option.returncode == 1
        assert "illegal option" in bad_option.stderr


def test_ltr_pipeline_cli_help_smoke():
    result = subprocess.run(
        [sys.executable, str(LTR_PIPELINE_SCRIPT), "--help"],
        capture_output=True,
        text=True,
        check=False,
    )

    assert result.returncode == 0
    assert "TEPID LTR helper pipeline commands" in result.stdout


def test_setup_declares_ltr_pipeline_script():
    assert '"Scripts/tepid-ltr-pipeline"' in SETUP_SCRIPT.read_text()
