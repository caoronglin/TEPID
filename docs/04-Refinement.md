# 🧬 Step 3: Population Refinement & Genotyping

When analyzing multiple individuals (e.g., a genome-wide association study, a recombinant inbred line population, or an evolutionary pedigree), TEPID provides a powerful suite of scripts to distill your independent variant calls into a unified, high-confidence genotype matrix.

This step is **optional** and specifically designed for groups of related samples. First, we merge the independent calls across your cohort, and then we run `tepid-refine` to systematically interrogate the presence/absence of each variant in every sample.

---

## 🛠️ Step 3a: Merging Population Variants

Before refining, you must generate a master list of all identified variants across your entire group. We use a set of specialized Python scripts (located in the `Scripts/` directory) to collapse identical TE insertions or deletions discovered in different samples into single representative coordinate ranges.

### 1. Merging Insertions (`merge_insertions.py`)

This script analyzes TE insertions across the population. If two accessions have an insertion of the **same TE name** within **± 100 bp** of each other, they are merged into a single event.

```bash
python merge_insertions.py -f <filename_prefix>
```
*   `-f`: The prefix of the files to merge (e.g., `insertions`, `ambiguous_insertions`, or `refined_insertions`).

**Output Format:**
Generates a master file where each row represents a unique insertion event, appending a comma-separated list of all accessions that share this variant.

```text
[chromosome]  [start]  [stop]  [TE name]  [sample_A,sample_B,...]
```
*Example:*
```text
chr1    23094   23200   AT1TE69285      Sorbo,Nok-3,Col-0
```
It also outputs a second file containing only the insertion coordinates, formatted identically to the deletion output, allowing the two datasets to be combined downstream.

### 2. Merging Deletions (`merge_deletions.py`)

Identical in concept to insertion merging, but applied to reference TEs missing in your samples.

```bash
python merge_deletions.py -f <filename_prefix>
```
*   `-f`: The prefix (e.g., `deletions`).

**Output Format:**
A single file delineating the coordinates of each deleted TE and the list of accessions lacking that element.

### 3. Flipping Deletions (`flip_deletions.py`)

To create a consistent "presence/absence" matrix, we must invert the logic of deletions. A deletion means the reference has the TE, but the sample *lacks* it. This script flips the list of accessions so that it explicitly lists the samples that **contain** the TE at those coordinates, aligning perfectly with the insertion data structure.

```bash
python flip_deletions.py -s <sample_list.txt> -d <merged_deletions.bed> -r <reference_name> -o <output.bed>
```
*   `-s`: A text file containing all sample names in your population (one per line).
*   `-d`: The merged deletions file from the previous step.
*   `-r`: The name of your reference accession (e.g., `Col-0`).
*   `-o`: Desired output filename.

---

## 🔍 Step 3b: Refining Variant Calls (`tepid-refine`)

Now that you have your merged insertion and deletion master lists, you can run `tepid-refine`. This engine systematically re-evaluates the BAM files of *every* sample at *every* merged coordinate to confirm whether the variant is genuinely present, genuinely absent, or if there is insufficient coverage to make a confident call.

```bash
tepid-refine [OPTIONS] -n <sample_name> -c <concordant.bam> -s <split.bam> -t <TE_annotation.bed> -a <all_samples_list.txt>
```

### Essential Parameters
*   `-i`, `--insertions`: The master file containing collapsed TE insertions for the population (output of `merge_insertions.py`).
*   `-d`, `--deletions`: The master file containing collapsed TE deletions for the population.
*   `-a`, `--all_samples`: A text file containing a list of all sample names in the study (one per line).
*   `-n`, `-c`, `-s`, `-t`: The same sample name, BAM files, and TE annotation used in `tepid-discover`.
*   `-p`, `--proc`: Number of processors.

### What it Does:
`tepid-refine` dramatically reduces false negatives. If a variant was confidently called in Sample A but fell just below the detection threshold in Sample B, `tepid-refine` will closely inspect Sample B's mapped reads at that specific locus to rescue the call if evidence exists.

---

## 📊 Step 3c: Final Genotyping (`genotype.py`)

Run this script **only after** `tepid-refine` has processed all samples. It synthesizes the refined data into the final genotype matrix.

```bash
python genotype.py -d <deletions_flag> -i <insertions_flag> -a <ambiguous_filename> -r <reference_name>
```

### Outputs (stdout):
The final output is a definitive matrix detailing the exact genomic coordinates of every TE polymorphism in your population. Crucially, it provides two comprehensive lists per variant:
1.  Accessions **containing** the variant.
2.  Accessions **lacking** the variant.

*(Note: Accessions missing from both lists at a given locus had insufficient sequencing depth to make a reliable call.)*