# Python 3.9 Modernization Notes

This note consolidates the temporary planning and verification files that were used while modernizing TEPID for Python 3.9.

## Goal

Upgrade the project runtime baseline to Python 3.9 while preserving the TE discovery and refinement algorithms.

## Boundaries

- Keep the discovery and refinement thresholds and decision logic unchanged.
- Prefer compatibility and packaging fixes over algorithm rewrites.
- Preserve the existing output file contracts used by the regression suite.

## Final Decisions

- Support Python `>=3.9`.
- Keep `numpy` on the newest Python 3.9-compatible line: `2.0.x`.
- Keep `pandas` out of direct runtime requirements; it remains an indirect dependency through `pybedtools`.
- Replace legacy Python 2 syntax and deprecated `pysam` aliases with current Python 3 APIs.
- Standardize testing on `pytest` instead of the legacy `nose` flow.

## Python 3.9 Environment Notes

The cleanest reproducible setup is a `mamba` environment that includes both Python packages and required external tools:

```bash
mamba create -n tepid-py39 python=3.9 gxx_linux-64 bedtools samtools -y
mamba run -n tepid-py39 python -m pip install -e '.[dev]' -c constraints/py39.txt
```

Two environment issues were validated during the migration:

- `pybedtools` may build from source under Python 3.9, which requires a working C++ compiler such as `gxx_linux-64`.
- `pybedtools` disables wrappers such as `bamToBed` and `sortBed` if `bedtools` is not installed inside the active environment `PATH`.

## What Changed

- Ported `tepid/tepid.py` away from Python 2 syntax without changing algorithm behavior.
- Updated legacy `pysam` calls to current `AlignmentFile` APIs and modern sort invocation.
- Updated helper scripts in `Scripts/` to current Python 3 execution.
- Refreshed packaging metadata, dependency constraints, and install/test documentation.
- Expanded the regression suite to cover CLI dispatch, single-end discovery, refine outputs, helper scripts, and shell entrypoints.

## Validation Summary

The Python 3.9 validation path completed successfully with the dedicated `mamba` environment.

- Full test suite: `41 passed`
- Example paired-end `tepid-discover` run completed normally.
- Example insertion/deletion outputs matched the checked-in fixture files exactly.

## Repository Layout Decision

- Keep `README.md` short and focused on overview, quick start, and navigation.
- Keep detailed operational documentation in `docs/`.
- Keep historical migration/planning notes out of the project root.
