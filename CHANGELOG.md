# Changelog

All notable changes to this project will be documented in this file.

## Unreleased

### Features
- Add a Python 3.12+ LTR insertion helper pipeline and Snakemake target that replaces FIFO shell concurrency with scheduler-managed rules.
- Parameterize the historical SRA/LTR/BWA workflow with the user-provided tool paths and switch coverage bins to 1kb.

### Changed
- Move the supported Python baseline to 3.12+ and retire the Python 3.9 CI constraint path.

## 0.11 - 2026-04-17

### Features
- Finalize the Python 3.9 modernization and add explicit dependency constraints for CI-tested Python 3.9 and 3.12 environments.
- Add editable, wheel, and sdist validation workflows with smoke testing for discovery and refinement commands.
- Expand regression coverage for CLI dispatch, single-end discovery, refine outputs, helper scripts, and shell entrypoints.
- Add a checked-in `environment.yml` for reproducible Python 3.9 development environments.

### Fixes
- Remove `shell=True` from `merge_insertions.py` and harden helper scripts against malformed rows and ambiguous accession filtering edge cases.
- Improve quoting and recursive file handling in `tepid-map` and `tepid-map-se`, including path names with spaces.
- Align script entrypoints and packaging metadata with modern Python 3 execution and build behavior.

### Documentation
- Update installation, testing, and release guidance in `README.md`.
- Add a minimal `pyproject.toml` build-system definition for setuptools/versioneer builds.
- Add a dedicated `CONTRIBUTING.md` guide and consolidate internal modernization notes under `docs/internal/`.

### CI/CD
- Publish JUnit XML reports for editable test runs and upload smoke-test output artifacts for wheel, sdist, and release validation jobs.

### Notes
- Core TE discovery and refinement algorithms were intentionally kept unchanged in this release.
- `pandas` remains an indirect dependency via `pybedtools` and is not declared as a direct runtime requirement.
