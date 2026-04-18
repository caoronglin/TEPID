# 🗺️ Step 1: Read Mapping

Before TEPID can identify any transposable element (TE) variants, your raw sequencing reads must be mapped against a high-quality reference genome. 

We utilize a robust dual-mapping strategy: **Bowtie2** for standard alignment and **Yaha** to capture split reads indicative of TE insertion breakpoints. This guide covers how to align both paired-end and single-end datasets using our bundled mapping scripts.

> 💡 **Pro Tip for Deep Profiling:** TEPID performs best with deep sequencing coverage (>20x) and reads that are 100 bp or longer. High-quality inputs significantly reduce false positives in variant calls.

---

## 🔀 Paired-End Mode (Recommended)

When working with paired-end Illumina data, the `tepid-map` script orchestrates the entire alignment pipeline, including discordant and split read extraction using `samblaster`.

### Usage
```bash
tepid-map [OPTIONS] -x <bowtie2_index> -y <yaha_index> -1 <reads_1.fq> -2 <reads_2.fq> -n <sample_name>
```

### Key Parameters:
*   `-x`: The absolute path to your **Bowtie2** genome index prefix.
*   `-y`: The absolute path to your **Yaha** genome index prefix.
*   `-1` & `-2`: The paths to your forward (`R1`) and reverse (`R2`) raw FASTQ files.
*   `-n`: The base name assigned to all output alignment files (e.g., `sample_A`).
*   `-p`: (Optional) The number of CPU cores to allocate for parallel processing.
*   `-s`: (Optional) The estimated average **insert size** of your sequencing library. Supplying an accurate insert size improves structural variant detection.
*   `-r`: (Optional) Recursive mode. Automatically search for paired-end FASTQ files not only in the current directory, but also in **directories immediately below**.
*   `-z`: (Optional) Compress the output unmapped read fastq files using gzip.

### How it Works:
`tepid-map` expects the FASTQ files specified by `-1` and `-2` to reside in your current working directory (or sub-directories if `-r` is active). The pipeline maps them concurrently, pipes output through SAM/BAM processors, and handles read segregation.

---

## ➡️ Single-End Mode

If your dataset only consists of single-end reads, you can process them via the `tepid-map-se` script. While lacking discordant read information, TEPID still leverages split-read mapping via Yaha to accurately detect insertions.

### Usage
```bash
tepid-map-se [OPTIONS] -x <bowtie2_index> -y <yaha_index> -q <reads.fq> -n <sample_name>
```

### Key Parameters:
*   `-x`: Path to your **Bowtie2** index prefix.
*   `-y`: Path to your **Yaha** index prefix.
*   `-q`: The FASTQ file containing your single-end reads.
*   `-n`: Base name for output alignments.
*   `-p`: Number of processor cores.
*   `-r`: Recursive file search (like paired-end mode).
*   `-z`: Gzip compress unmapped outputs.

---

## 📦 Pipeline Outputs

Upon successful completion of the mapping phase, you should find the following files generated in your directory:

1.  `[sample_name].bam` — The primary BAM file containing concordantly mapped reads.
2.  `[sample_name].bam.bai` — The indexed BAM file for rapid querying.
3.  `[sample_name].split.bam` — The BAM file isolating reads that split across mapping coordinates (crucial for pinpointing novel TE insertion sites).
4.  `[sample_name].umap.fastq` — Unmapped reads (useful for downstream de novo assembly or quality checks). *Note: This will be `.fastq.gz` if the `-z` flag was enabled.*

Once your BAM files are ready, proceed to [Step 2: Variant Discovery](03-Variant-Discovery.md) to extract transposon polymorphism signals.