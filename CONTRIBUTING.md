# Contributing

## Development Environment

TEPID currently targets Python 3.9+ and is validated in CI on Python 3.9 and 3.12.

The fastest reproducible setup is:

```bash
mamba env create -f environment.yml
mamba run -n tepid-py39 python -m pip install -e '.[dev]' -c constraints/py39.txt
```

The checked-in `environment.yml` installs the core external tools required for discovery/refinement validation:

- `bedtools`
- `samtools`
- `gxx_linux-64`

If you plan to exercise the mapping scripts end to end, you will also need the mapping toolchain on `PATH`:

- `bowtie2`
- `yaha`
- `samblaster`

## Common Commands

Run the full regression suite:

```bash
mamba run -n tepid-py39 python -m pytest tests -q
```

Run the quick CLI-only subset:

```bash
mamba run -n tepid-py39 python -m pytest tests/cli_test.py -q
```

Run the smoke script used by CI and preserve its outputs in a local directory:

```bash
mamba run -n tepid-py39 bash .github/scripts/smoke-discover-refine.sh --check-cli-help --artifact-dir .artifacts/smoke-local
```

## Repository Conventions

- Keep `README.md` short and use `docs/` for detailed workflow documentation.
- Keep algorithm changes separate from packaging, CI, and documentation cleanup when possible.
- Prefer small compatibility fixes over broad rewrites.

## BAM Preprocessing Contract

The current `tepid.tepid.check_bam()` and `check_name_sorted()` helpers may sort and index the BAM path you pass in place.

That behavior is part of the current runtime contract. If you change it, add explicit regression coverage and update both user-facing and contributor-facing documentation.

## Before Opening A PR

- Run `mamba run -n tepid-py39 python -m pytest tests -q`
- If you changed shell entrypoints or CI shell scripts, run `bash -n` or `shellcheck` locally when available.
- If you changed packaging or release behavior, make sure wheel/sdist smoke flows still succeed.
