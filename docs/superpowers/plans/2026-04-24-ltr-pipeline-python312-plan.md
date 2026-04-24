# LTR Pipeline Python 3.12+ Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the pasted `mkfifo` LTR insertion workflow with a Python 3.12+ tested helper module, CLI, and Snakemake rules using the user-provided tool parameters and 1kb bins.

**Architecture:** Snakemake handles sample-level scheduling and external tool dependencies. `tepid/ltr_pipeline.py` contains pure Python transformation helpers and a CLI wrapper used by Snakemake. Existing TEPID commands remain intact.

**Tech Stack:** Python 3.12+, `pysam`, Snakemake, Bowtie2, BWA, Samtools, Bedtools, SRA Toolkit, pytest.

---

### Task 1: Add TDD Coverage For Python Helpers

**Files:**
- Create: `tests/ltr_pipeline_test.py`
- Later create: `tepid/ltr_pipeline.py`

- [x] **Step 1: Write failing tests**

Test behaviors:
- `read_samples()` ignores blank lines and trims whitespace from `sv3.txt`.
- `write_flagged_fastq_from_bam()` emits FASTQ only for flags `69,101,117,133,165,181`.
- `write_unique_insertions_from_sam()` keeps only query names with one primary mapped BWA alignment.
- `filter_coverage_counts()` keeps 1kb-bin coverage rows where column 4 is `>=2`.
- `write_paste_sorted()` sorts rows by chromosome, start, and end.
- `write_library_summary()` writes total read count from `samtools flagstat` text.

- [x] **Step 2: Run RED verification**

Run: `python -m pytest tests/ltr_pipeline_test.py -q`

Expected: fail because `tepid.ltr_pipeline` does not exist yet.

### Task 2: Implement Python Helper Module And CLI

**Files:**
- Create: `tepid/ltr_pipeline.py`
- Create: `Scripts/tepid-ltr-pipeline`
- Modify: `setup.py`
- Modify: `tests/cli_test.py`

- [x] **Step 1: Implement minimal helpers**

Use `pathlib.Path`, dataclasses, and `pysam`. Keep subprocess execution in small wrapper functions and keep parsing helpers pure.

- [x] **Step 2: Add CLI subcommands**

Subcommands:
- `extract-flagged-fastq --bam IN --out OUT`
- `unique-insertions --sam IN --bed-out OUT --summary-out OUT`
- `filter-coverage --input IN --output OUT --min-count 2 --count-column 4`
- `sort-for-paste --input IN --output OUT`
- `library-summary --flagstat IN --output OUT`

- [x] **Step 3: Register script**

Add `Scripts/tepid-ltr-pipeline` to `setup.py` `scripts=[...]`.

- [x] **Step 4: Run GREEN verification**

Run: `python -m pytest tests/ltr_pipeline_test.py tests/cli_test.py -q`

Expected: all selected tests pass.

### Task 3: Add Snakemake LTR Target

**Files:**
- Modify: `Snakefile`
- Modify: `config.snakemake.example.yaml`

- [x] **Step 1: Add config defaults**

Add defaults matching the user-provided script and 1kb bins:
- `fastq_dump`
- `sra_root`
- `ltr_bt2_index`
- `bwa_reference`
- `bins_bed: Sv_A10-1NCBIv2-chr-leng_1kb.bed`
- `min_ltr_bin_count: 2`
- `ltr_tool_threads: 2`

- [x] **Step 2: Add named target**

Add `rule ltr_pipeline_all` that expands final outputs in `01_LTR-bam`, `02_LTR-bed`, `03_unique-sum`, and `04_LTR-paste`.

- [x] **Step 3: Add rules**

Rules:
- `ltr_sra_to_fastq`
- `ltr_map_to_ltr`
- `ltr_extract_flagged_fastq`
- `ltr_bwa_remap`
- `ltr_unique_insertions`
- `ltr_coverage_1kb`
- `ltr_paste_sort`
- `ltr_library_stats`
- `ltr_archive_bam`

- [x] **Step 4: Verify DAG when Snakemake is available**

Run: `snakemake -n ltr_pipeline_all --configfile config.snakemake.example.yaml --cores 4`

Expected: DAG builds or fails only because local absolute data paths are unavailable.

### Task 4: Upgrade Python Support Matrix To 3.12+

**Files:**
- Modify: `setup.py`
- Delete or retire: `constraints/py39.txt`
- Modify: `.github/workflows/ci.yml`
- Modify: `environment.yml`
- Modify: `README.md`
- Modify: `docs/01-Installation.md`
- Modify: `CONTRIBUTING.md`
- Modify: `AGENTS.md`

- [x] **Step 1: Change package metadata**

Set `python_requires=">=3.12"`.

- [x] **Step 2: Change environment**

Rename environment to `tepid-py312` and use `python=3.12`.

- [x] **Step 3: Change CI matrix**

Remove Python 3.9 job and use `constraints/py312.txt`.

- [x] **Step 4: Update docs**

Replace 3.9/3.12 language with 3.12+ language and update setup commands.

### Task 5: Final Verification

**Files:**
- No new files expected.

- [x] **Step 1: Syntax verification**

Run: `python -m compileall tepid Scripts tests`

Expected: exit 0.

- [x] **Step 2: Test verification**

Run: `python -m pytest tests -q`

Expected: all tests pass.

- [x] **Step 3: Shellcheck when available**

Run: `shellcheck .github/scripts/*.sh Scripts/tepid-map Scripts/tepid-map-se`

Expected: exit 0, or report `shellcheck` unavailable.

- [x] **Step 4: Inspect git diff**

Run: `git diff -- AGENTS.md README.md CONTRIBUTING.md environment.yml setup.py .github/workflows/ci.yml Snakefile config.snakemake.example.yaml tepid/ltr_pipeline.py Scripts/tepid-ltr-pipeline tests/ltr_pipeline_test.py tests/cli_test.py docs/01-Installation.md docs/superpowers/specs/2026-04-24-ltr-pipeline-python312-design.md docs/superpowers/plans/2026-04-24-ltr-pipeline-python312-plan.md`

Expected: changes match this plan. Do not commit unless the user explicitly requests a commit.
