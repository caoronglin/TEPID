# 🛠️ Installation & Dependencies

Welcome to **TEPID**, a high-performance toolset for identifying Transposable Element (TE) polymorphisms from Illumina sequencing reads. This guide will walk you through the necessary dependencies and the installation process to get your environment ready for large-scale genome analysis.

---

## 🧬 Dependencies Checklist

Before installing TEPID, ensure that the following core bioinformatics tools are available on your system's `PATH`.

### 1. Mapping Toolchain
To align your fastq data effectively (required for both paired-end and single-end runs), TEPID relies on a dual-mapper approach:
*   [**bowtie2**](http://bowtie-bio.sourceforge.net/bowtie2/index.shtml) (>= v2.1.0)
*   [**yaha**](https://github.com/GregoryFaust/yaha) (>= v0.1.82) - specialized for split-read mapping.
*   [**samtools**](http://www.htslib.org/download/) (> v1.3) - for BAM file manipulation.
*   [**samblaster**](https://github.com/GregoryFaust/samblaster) (>= v0.1.19) - *Required for paired-end data only* to mark duplicates and extract discordant/split reads.
*   [**bwa**](https://bio-bwa.sourceforge.net/) - required by the translated LTR insertion workflow.
*   [**kingfisher**](https://github.com/wwood/kingfisher-download) (>= v0.4.1) - recommended for SRA/ENA download in both LTR and TEPID workflows. Also included in `environment.yml`.
*   [**SRA Toolkit**](https://github.com/ncbi/sra-tools) - alternative SRA download tool (still available in `environment.yml` for compatibility).

### 2. Core Discovery & Refinement
For variant identification (`tepid-discover`) and population-scale refinement (`tepid-refine`):
*   [**bedtools**](http://bedtools.readthedocs.org/en/latest/) (>= v2.25.0)
*   [**Snakemake**](https://snakemake.github.io/) - required for the batch LTR insertion workflow.

---

## 💻 Installing TEPID

TEPID is built with Python. We currently support Python 3.14.

### Step 1: Clone the Repository
Retrieve the latest stable codebase directly from GitHub:
```bash
git clone git@github.com:caoronglin/TEPID.git
cd TEPID
```

### Recommended: Create a Python 3.14 `mamba` Environment
For the most reproducible setup, we recommend using `mamba` or `conda` and installing the external binaries in the same environment:

```bash
mamba env create -f environment.yml
```

If you prefer not to use the checked-in environment file, the equivalent manual command is:

```bash
mamba create -n tepid-py314 python=3.14 gxx_linux-64 bedtools bowtie2 bwa samblaster samtools snakemake sra-tools yaha -y
```

This avoids a common failure mode where `pybedtools` falls back to a source build and needs a C++ compiler, or where `bedtools` is installed on the host machine but not visible on the active environment `PATH`.

### Step 2: Install via Pip
We strongly recommend installing TEPID within an active Python virtual environment (e.g., `venv` or `conda`). Run the following command to install the package and its direct Python dependencies (`numpy`, `pybedtools`, and `pysam`):

```bash
python3 -m pip install -e .
```

If you are using the `tepid-py314` environment above, the equivalent command is:

```bash
mamba run -n tepid-py314 python -m pip install -e .
```

### Step 3: (Optional) Development & Testing Setup
If you intend to run our automated regression test suite or contribute to TEPID's codebase, install the extra testing dependencies (`pytest`):

```bash
python3 -m pip install -e '.[dev]' -c constraints/py314.txt
```

For Python 3.14 validation, prefer the pinned regression set in `constraints/py314.txt`:

```bash
mamba run -n tepid-py314 python -m pip install -e '.[dev]' -c constraints/py314.txt
```

---

## 🧪 Testing Your Installation

To ensure everything is installed correctly, TEPID includes a built-in testing suite. Running these tests verifies that the core algorithms can successfully identify known, experimentally-verified TE insertions and deletions.

```bash
# Check syntax and run the regression tests
python -m compileall tepid Scripts tests
python -m pytest tests -q
```

If you are testing shell entrypoints, run ShellCheck as an optional extra when it is installed:

```bash
shellcheck .github/scripts/*.sh Scripts/tepid-map Scripts/tepid-map-se
```

*If the tests pass without errors, your TEPID environment is fully operational! Proceed to the [Mapping Guide](02-Mapping.md) to start analyzing your data.*

For contributor-specific workflow notes such as editable installs, release checks, and BAM preprocessing behavior, see [`CONTRIBUTING.md`](../CONTRIBUTING.md).
