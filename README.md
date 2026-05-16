# 🧬 TEPID
**Transposable Element Polymorphism Identification**

[![Python Versions](https://img.shields.io/badge/Python-3.14-blue)](https://www.python.org/)
[![License](https://img.shields.io/github/license/caoronglin/TEPID)](LICENSE)
[![Build Status](https://img.shields.io/github/actions/workflow/status/caoronglin/TEPID/ci.yml?branch=master)](https://github.com/caoronglin/TEPID/actions/workflows/ci.yml)

TEPID is a highly optimized, dual-mapping pipeline designed to identify structural variants—specifically novel transposable element (TE) insertions and reference TE deletions—from Illumina sequencing reads.

By leveraging both concordant mapping (`bowtie2`) and split-read mapping (`yaha`), TEPID constructs a highly accurate map of TE presence/absence variations across single genomes or large-scale population studies.

TEPID supports Python 3.14 and is validated in CI on Python 3.14.

---

## 🧰 What TEPID Can Do

| Capability | Command | Description |
|------------|---------|-------------|
| **Paired-End Read Mapping** | `tepid-map` | Align PE FASTQ with bowtie2 + split-read mapping with yaha, output BAM + split BAM |
| **Single-End Read Mapping** | `tepid-map-se` | Same as above for SE data |
| **TE Variant Discovery** | `tepid-discover` | Identify novel TE insertions + reference TE deletions from mapped reads |
| **Population Refinement** | `tepid-refine` | Cross-sample validation of TE calls across a population cohort |
| **Insertion Merging** | `merge_insertions.py` | Collapse identical TE insertions across multiple samples |
| **Deletion Merging** | `merge_deletions.py` | Collapse identical TE deletions across multiple samples |
| **Deletion Flipping** | `flip_deletions.py` | Invert deletion calls to presence/absence matrix |
| **Genotype Matrix** | `genotype.py` | Generate final TE presence/absence matrix for population studies |
| **LTR Insertion Pipeline** | `tepid-ltr-pipeline` | End-to-end LTR insertion analysis: flag extraction, unique insertion detection, coverage binning |
| **Snakemake Batch Workflow** | `snakemake ltr_pipeline_all` | Run entire LTR pipeline in parallel across N samples with automatic scheduling |

---

## 📊 Pipeline Architecture

```mermaid
graph TD
    A([Raw FASTQ Reads]) --> B{tepid-map}
    B -- Concordant --> C[Bowtie2]
    B -- Split/Discordant --> D[Yaha & Samblaster]
    C --> E[(sample.bam)]
    D --> F[(sample.split.bam)]
    E --> G{tepid-discover}
    F --> G
    G -- High-Confidence Filters --> H(TE Deletions BED)
    G -- High-Confidence Filters --> I(TE Insertions BED)
    H -.-> J{tepid-refine}
    I -.-> J
    J --> K([Population Genotype Matrix])
    
    classDef default fill:#f9f9f9,stroke:#333,stroke-width:2px;
    classDef highlight fill:#e1f5fe,stroke:#3b82f6,stroke-width:2px;
    class A,K highlight;
```

---

## 🚀 Quick Start

Ensure you have the [required mapping tools](docs/01-Installation.md) (`bowtie2`, `yaha`, `bedtools`, `samtools`, and `samblaster` for paired-end mapping) in your `PATH`.

```bash
# 1. Clone the repository
git clone git@github.com:caoronglin/TEPID.git
cd TEPID

# 2. Create a reproducible Python 3.14 environment
mamba env create -f environment.yml

# 3. Install TEPID (editable, with dev dependencies)
mamba run -n tepid-py314 python -m pip install -e '.[dev]' -c constraints/py314.txt

# 4. Run the validation commands
python -m compileall tepid Scripts tests
python -m pytest tests -q
```

---

## 📚 Documentation Hub

We've completely refactored our documentation into a comprehensive, step-by-step Wiki guide. Whether you're running a single sample or analyzing a multi-generational pedigree, start here:

1. **[Installation & Dependencies](docs/01-Installation.md)** — Setting up your environment.
2. **[Step 1: Read Mapping](docs/02-Mapping.md)** — Aligning Paired-end and Single-end FASTQ data.
3. **[Step 2: Variant Discovery](docs/03-Variant-Discovery.md)** — Extracting TE insertions and deletions using `tepid-discover`.
4. **[Step 3: Population Refinement](docs/04-Refinement.md)** — Merging calls and genotyping across multiple accessions (`tepid-refine`).
5. **[Contributing](CONTRIBUTING.md)** — Developer setup, testing workflow, and repository conventions.

---

## 🧬 LTR Insertion Snakemake Workflow

The translated LTR insertion workflow replaces the historical `mkfifo` shell driver with Snakemake scheduling. Configure tool paths in `config.snakemake.example.yaml`, keep samples in `sv3.txt`, and run:

```bash
snakemake ltr_pipeline_all --configfile config.snakemake.example.yaml --cores <THREAD_NUM>
```

The default configuration uses the supplied SRA Toolkit, LTR Bowtie2 index, BWA reference, and `Sv_A10-1NCBIv2-chr-leng_100bp.bed` bins while preserving the historical `per10kb` paste-output names.

The final LTR matrix name follows the configured bin size: `final_LTR_<bins_size>bp_matrix.tsv`. For example, `bins_size: 1000` produces `final_LTR_1000bp_matrix.tsv`.

---

## 🔬 Ideal Input Data
For the highest quality TE presence/absence calls, we strongly recommend:
*   **Deep Sequencing Coverage:** `>20x`
*   **Long Reads:** `100 bp` or greater
*   A high-quality reference genome assembly.
*   A meticulously curated TE annotation BED file (see [Variant Discovery](docs/03-Variant-Discovery.md) for strict format requirements).

---

## 📝 Citation

If you use TEPID in your research, please cite our eLife publication:

> Stuart T, Eichten SR, Cahn J, Karpievitch Y, Borevitz JO, Lister R. **Population scale mapping of transposable element diversity reveals links to gene regulation and epigenomic variation.** *eLife*. 2016. [doi:10.7554/eLife.20777](http://dx.doi.org/10.7554/eLife.20777)
