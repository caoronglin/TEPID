# AGENTS.md

## Project Shape
- This repo is a Python package plus Bash CLI wrappers plus a Snakemake workflow for TEPID transposable-element polymorphism analysis.
- Runtime package code lives in `tepid/tepid.py`; installed command scripts are declared in `setup.py` from `Scripts/tepid-map`, `Scripts/tepid-map-se`, `Scripts/tepid-discover`, and `Scripts/tepid-refine`.
- Population merge/genotype helpers are standalone Python scripts in `Scripts/*.py`; do not treat `.agents/skills/` as project runtime code.

## Python And Dependencies
- Current supported Python matrix is `>=3.12`, with CI validating Python `3.12`.
- Main Python deps are pinned through `constraints/py312.txt`; install with `python -m pip install -e '.[dev]' -c constraints/py312.txt` for local setup.
- `environment.yml` creates `tepid-py312` with `bedtools`, `bowtie2`, `bwa`, `samtools`, `samblaster`, `sra-tools`, `snakemake`, `yaha`, and `gxx_linux-64`.

## Commands
- Reproducible setup: `mamba env create -f environment.yml && mamba run -n tepid-py312 python -m pip install -e '.[dev]' -c constraints/py312.txt`.
- Full Python verification: `python -m compileall tepid Scripts tests && python -m pytest tests -q`.
- Focused CLI tests: `python -m pytest tests/cli_test.py -q`.
- Smoke script after installing commands on `PATH`: `bash .github/scripts/smoke-discover-refine.sh --check-cli-help --artifact-dir .artifacts/smoke-local`.
- If editing shell entrypoints, run `shellcheck .github/scripts/*.sh Scripts/tepid-map Scripts/tepid-map-se` when available.

## Important Runtime Contracts
- `tepid.tepid.check_bam()` and `check_name_sorted()` may sort/index/rewrite the BAM path passed in place; keep `tests/bam_preparation_contract_test.py` updated if this changes.
- `Scripts/tepid-map` and `Scripts/tepid-map-se` are Bash scripts; tests assert recursive mode handles paths with spaces, so keep all path variables quoted.
- `tepid-discover` writes outputs like `insertions_<sample>.bed`, `deletions_<sample>.bed`, `insertion_reads_<sample>.txt`, and `tepid_discover_log_<sample>.txt`; smoke tests depend on these names.

## Snakemake Workflow
- `Snakefile` reads samples from `sv3.txt` by default and targets `{dir}/final/final_LTR_1kb_matrix.tsv`.
- Use `config.snakemake.example.yaml` for path/config shape; avoid adding hard-coded lab paths to rules.
- The default `rule all` still targets the TEPID matrix; run the translated LTR insertion workflow explicitly with `snakemake ltr_pipeline_all --cores <N>`.
- The older TEPID workflow calls `kingfisher get`, which is not listed in `environment.yml`; add it if relying on that path end to end.
- The `ltr_pipeline_all` rules translate the pasted FIFO shell driver; keep its tool paths configurable in `config.snakemake.example.yaml` and keep coverage bins at 1kb unless the user asks otherwise.

## Rewrite Guidance
- For the requested full Python modernization, use Python 3.12+ as the support floor and keep setup, constraints, CI, docs, and environment files in sync.
- Translate the pasted `mkfifo` pipeline into parameterized Python/Snakemake steps: SRA to FASTQ, bowtie2 to LTR BAM, flag-filtered FASTQ extraction, BWA remap, unique insertion BED, bedtools coverage, library stats, and organized outputs.
- Replace FIFO token concurrency with Snakemake resources/threads or Python `concurrent.futures`; keep external tool paths configurable.
- Before broad behavior changes, use the relevant OpenCode skills for brainstorming, writing plans, TDD, systematic debugging, and verification.
