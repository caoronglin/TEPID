# LTR Pipeline Python 3.12+ Design

## Goal
Modernize the pasted `mkfifo` LTR insertion workflow into a reproducible Python 3.12+ and Snakemake pipeline while preserving the user-provided tool parameters and switching coverage bins to 1kb.

## Scope
- Upgrade the project support matrix from Python 3.9/3.12 to Python 3.12+.
- Add a Python module and CLI for testable LTR pipeline helper steps that replace fragile `awk` and Perl post-processing.
- Add Snakemake rules that replace FIFO token concurrency with `threads`, `resources`, and `--cores` scheduling.
- Keep existing TEPID discovery/refinement commands working unless intentionally changed by tests.

## Defaults From User Pipeline
- Sample manifest: `sv3.txt`.
- SRA root: `/DATA2/maize2/99_others_datas/03_LTR/05_ft/10_rawdata/02_wgs/01_sv3`.
- `fastq-dump`: `/DATA2/maize2/21_software/sratoolkit.2.9.1-centos_linux64/bin/fastq-dump.2.9.1`.
- LTR Bowtie2 index: `/DATA2/maize2/99_others_datas/03_LTR/05_ft/07_all_TIPs/01_genome/02_Sv_A10_total_allseq.fa`.
- BWA reference: `/DATA2/maize2/99_others_datas/03_LTR/05_ft/00_genome/Sviridis_A10-1_NCBIv2.fa`.
- Coverage bins: `Sv_A10-1NCBIv2-chr-leng_1kb.bed`.
- Per-tool threads: `2` by default, matching `bowtie2 -p 2` and `bwa mem -t 2`.
- LTR read flags: `69,101,117,133,165,181`.
- Minimum 1kb-bin count: `2`.

## Architecture
Snakemake owns sample-level concurrency and file dependencies. Python owns deterministic parsing and transformation steps that are easy to test without requiring real aligners.

The new Python helper module exposes pure functions for sample reading, flag-based FASTQ extraction, BWA SAM unique insertion extraction, 1kb-bin count filtering, paste sorting, and library-stat summarization. The CLI wraps these helpers for Snakemake shell rules.

## Snakemake Flow
For each sample in `sv3.txt`:
- `fastq-dump --split-files` writes paired FASTQ files.
- `bowtie2 --time --end-to-end -k 1 --very-fast -p {threads}` maps reads to the LTR index and pipes to `samtools view -bS`.
- Python extracts reads whose SAM flag is one of `69,101,117,133,165,181` into FASTQ.
- `bwa mem -t {threads}` maps those reads to the reference genome.
- Python keeps uniquely mapped primary BWA alignments and writes `{sample}-vs-LTRinsertion_unique.bed` plus `{sample}_unique-sum.txt`.
- `bedtools coverage -counts -nonamecheck` counts unique insertions over 1kb bins.
- Python keeps bins with count `>=2` and writes sorted paste-ready output.
- `samtools flagstat` is summarized into `{sample}-library_change.txt`.
- Outputs are organized under `01_LTR-bam`, `02_LTR-bed`, `03_unique-sum`, and `04_LTR-paste`.

## Compatibility And Risks
- Dropping Python 3.9 requires synchronized changes to setup metadata, CI, constraints, docs, and environment files.
- The original Perl scripts are not present in this repository. The Python replacement defines explicit behavior based on filenames and surrounding shell usage: unique insertion BED records come from reads with exactly one primary mapped BWA alignment.
- Existing shell entrypoint path quoting remains important because tests cover spaces in filenames.

## Verification
- Unit tests must cover sample parsing, flag FASTQ extraction, unique insertion BED generation, 1kb coverage filtering, paste sorting, and library-stat parsing.
- CLI tests must cover `tepid-ltr-pipeline --help` and at least one subcommand without external aligners.
- Existing tests must continue to pass with Python 3.12.
- Snakemake verification should include a dry-run of the new LTR target when Snakemake is installed.
