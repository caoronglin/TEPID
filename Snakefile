import os

import pandas as pd


REPO_ROOT = os.path.dirname(workflow.snakefile)
SCRIPTS_DIR = os.path.join(REPO_ROOT, "Scripts")

#前1M数据去测
# ----------------------------
# Sample manifest
# ----------------------------
SAMPLES_FILE = config.get("samples_file", "sv3.txt")

with open(SAMPLES_FILE, "r") as f:
    SAMPLES = [line.strip() for line in f if line.strip()]


# ----------------------------
# Core paths and runtime config
# ----------------------------
DIR = config.get("dir", "/mnt/data05/norD509HPC/T25ronglin/output")
MAMBA = config.get("mamba", "/mnt/data02/T25ronglin/.miniforge3/condabin/mamba")
TEPID_ENV = config.get("tepid_env", "tepid-py312")
REFERENCE_SAMPLE = config.get("reference_sample", "B73")
FASTQ_DUMP = config.get(
    "fastq_dump",
    "/DATA2/maize2/21_software/sratoolkit.2.9.1-centos_linux64/bin/fastq-dump.2.9.1",
)
SRA_ROOT = config.get(
    "sra_root",
    "/DATA2/maize2/99_others_datas/03_LTR/05_ft/10_rawdata/02_wgs/01_sv3",
)
LTR_BT2_INDEX = config.get(
    "ltr_bt2_index",
    "/DATA2/maize2/99_others_datas/03_LTR/05_ft/07_all_TIPs/01_genome/02_Sv_A10_total_allseq.fa",
)
BWA_REFERENCE = config.get(
    "bwa_reference",
    "/DATA2/maize2/99_others_datas/03_LTR/05_ft/00_genome/Sviridis_A10-1_NCBIv2.fa",
)
LTR_TOOL_THREADS = int(config.get("ltr_tool_threads", 2))
MIN_LTR_BIN_COUNT = int(config.get("min_ltr_bin_count", 2))

BT2_INDEX = config.get(
    "bt2_index", "/mnt/data05/norD509HPC/T25ronglin/data/redna/bt2_idx"
)
YAHA_INDEX = config.get(
    "yaha_index",
    "/mnt/data05/norD509HPC/T25ronglin/data/redna/yaha_idx/b73.X15_01_65525S",
)
BINS_BED = config.get(
    "bins_bed", "Sv_A10-1NCBIv2-chr-leng_1kb.bed"
)

# Supported TE annotations:
# - 7-column TEPID-style BED: chrom start end strand TE_name family superfamily
# - 6-column BED like the supplied maize annotation: chrom start end TE_name score strand
# In the 6-column case, LTR filtering is inferred from column 4 (TE name containing "LTR").
TE_BED = config.get(
    "te_bed", "/mnt/data05/norD509HPC/T25ronglin/data/redna/b73/maize_B73.TE.bed"
)
COHORT_DIR = config.get("cohort_dir", f"{DIR}/cohort")


rule all:
    input:
        f"{DIR}/final/final_LTR_1kb_matrix.tsv"


rule ltr_pipeline_all:
    input:
        expand(f"{DIR}/01_LTR-bam/{{sample}}.bam", sample=SAMPLES),
        expand(f"{DIR}/02_LTR-bed/{{sample}}-vs-LTRinsertion_unique.bed", sample=SAMPLES),
        expand(f"{DIR}/03_unique-sum/{{sample}}-library_change.txt", sample=SAMPLES),
        expand(f"{DIR}/03_unique-sum/{{sample}}_unique-sum.txt", sample=SAMPLES),
        expand(f"{DIR}/04_LTR-paste/{{sample}}-vs-LTR_per1kb-for_paste.txt", sample=SAMPLES)


rule ltr_sra_to_fastq:
    output:
        r1=temp(f"{DIR}/temp/{{sample}}/ltr_fastq/{{sample}}_1.fastq"),
        r2=temp(f"{DIR}/temp/{{sample}}/ltr_fastq/{{sample}}_2.fastq")
    log:
        f"{DIR}/temp/{{sample}}/ltr_fastq/fastq_dump.log"
    threads: LTR_TOOL_THREADS
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/temp/{wildcards.sample}/ltr_fastq"
        "{FASTQ_DUMP}" --split-files --outdir "{DIR}/temp/{wildcards.sample}/ltr_fastq" "{SRA_ROOT}/{wildcards.sample}" > "{log}" 2>&1
        test -s "{output.r1}"
        test -s "{output.r2}"
        """


rule ltr_map_to_ltr:
    input:
        r1=f"{DIR}/temp/{{sample}}/ltr_fastq/{{sample}}_1.fastq",
        r2=f"{DIR}/temp/{{sample}}/ltr_fastq/{{sample}}_2.fastq"
    output:
        temp(f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR.bam")
    log:
        f"{DIR}/temp/{{sample}}/ltr/bowtie2_ltr.log"
    threads: LTR_TOOL_THREADS
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/temp/{wildcards.sample}/ltr"
        bowtie2 --time --end-to-end -k 1 --very-fast -p {threads} -x "{LTR_BT2_INDEX}" -1 "{input.r1}" -2 "{input.r2}" 2> "{log}" \
        | samtools view -bS - > "{output}"
        test -s "{output}"
        """


rule ltr_extract_flagged_fastq:
    input:
        bam=f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR.bam"
    output:
        temp(f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR.fq")
    shell:
        r"""
        set -euo pipefail
        python "{SCRIPTS_DIR}/tepid-ltr-pipeline" extract-flagged-fastq --bam "{input.bam}" --out "{output}"
        """


rule ltr_bwa_remap:
    input:
        fq=f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR.fq"
    output:
        temp(f"{DIR}/temp/{{sample}}/ltr/{{sample}}.sam")
    log:
        f"{DIR}/temp/{{sample}}/ltr/bwa_mem.log"
    threads: LTR_TOOL_THREADS
    shell:
        r"""
        set -euo pipefail
        bwa mem -t {threads} "{BWA_REFERENCE}" "{input.fq}" > "{output}" 2> "{log}"
        test -s "{output}"
        """


rule ltr_unique_insertions:
    input:
        sam=f"{DIR}/temp/{{sample}}/ltr/{{sample}}.sam"
    output:
        bed=f"{DIR}/02_LTR-bed/{{sample}}-vs-LTRinsertion_unique.bed",
        summary=f"{DIR}/03_unique-sum/{{sample}}_unique-sum.txt"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/02_LTR-bed" "{DIR}/03_unique-sum"
        python "{SCRIPTS_DIR}/tepid-ltr-pipeline" unique-insertions --sam "{input.sam}" --bed-out "{output.bed}" --summary-out "{output.summary}"
        """


rule ltr_coverage_1kb:
    input:
        bins=BINS_BED,
        bed=f"{DIR}/02_LTR-bed/{{sample}}-vs-LTRinsertion_unique.bed"
    output:
        raw=temp(f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR_coverage_1kb.raw.bed"),
        filtered=temp(f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR_per1kb.bed")
    log:
        f"{DIR}/temp/{{sample}}/ltr/bedtools_coverage_1kb.log"
    params:
        min_count=MIN_LTR_BIN_COUNT
    shell:
        r"""
        set -euo pipefail
        bedtools coverage -counts -nonamecheck -a "{input.bins}" -b "{input.bed}" > "{output.raw}" 2> "{log}"
        python "{SCRIPTS_DIR}/tepid-ltr-pipeline" filter-coverage --input "{output.raw}" --output "{output.filtered}" --min-count {params.min_count} --count-column 4
        """


rule ltr_paste_sort:
    input:
        f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR_per1kb.bed"
    output:
        f"{DIR}/04_LTR-paste/{{sample}}-vs-LTR_per1kb-for_paste.txt"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/04_LTR-paste"
        python "{SCRIPTS_DIR}/tepid-ltr-pipeline" sort-for-paste --input "{input}" --output "{output}"
        """


rule ltr_library_stats:
    input:
        bam=f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR.bam"
    output:
        flagstat=temp(f"{DIR}/temp/{{sample}}/ltr/{{sample}}-library.txt"),
        summary=f"{DIR}/03_unique-sum/{{sample}}-library_change.txt"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/03_unique-sum"
        samtools flagstat "{input.bam}" > "{output.flagstat}"
        python "{SCRIPTS_DIR}/tepid-ltr-pipeline" library-summary --flagstat "{output.flagstat}" --output "{output.summary}"
        """


rule ltr_archive_bam:
    input:
        sam=f"{DIR}/temp/{{sample}}/ltr/{{sample}}.sam"
    output:
        f"{DIR}/01_LTR-bam/{{sample}}.bam"
    threads: LTR_TOOL_THREADS
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/01_LTR-bam"
        samtools view -bS "{input.sam}" | samtools sort -@ {threads} -o "{output}" -
        test -s "{output}"
        """


rule cohort_outputs:
    input:
        f"{COHORT_DIR}/all_samples.txt",
        f"{COHORT_DIR}/merged_insertions.bed",
        f"{COHORT_DIR}/merged_insertions_poly_te.bed",
        f"{COHORT_DIR}/merged_deletions.bed",
        f"{COHORT_DIR}/flipped_deletions.bed"


rule cohort_genotypes:
    input:
        f"{COHORT_DIR}/genotype_insertions.tsv",
        f"{COHORT_DIR}/genotype_deletions.tsv",
        f"{COHORT_DIR}/refined_insertions.bed",
        f"{COHORT_DIR}/refined_deletions.bed",
        f"{COHORT_DIR}/refined_flipped_deletions.bed",
        f"{COHORT_DIR}/ambiguous_insertion.bed",
        f"{COHORT_DIR}/ambiguous_deletion.bed"


rule sra_to_fastq:
    output:
        r1=temp(f"{DIR}/temp/{{sample}}/fastq/{{sample}}_1.fastq.gz"),
        r2=temp(f"{DIR}/temp/{{sample}}/fastq/{{sample}}_2.fastq.gz"),
    log:
        f"{DIR}/temp/{{sample}}/fastq/kingfisher.log"
    threads: 4
    shell:
        r"""
        set -euo pipefail

        mkdir -p {DIR}/temp/{wildcards.sample}/fastq

        {MAMBA} run -n {TEPID_ENV} kingfisher get \
            -r {wildcards.sample} \
            -m ena-ftp aws-http prefetch \
            -t {threads} \
            --output-directory {DIR}/temp/{wildcards.sample}/fastq \
            > {log} 2>&1

        test -s {output.r1}
        test -s {output.r2}
        """


rule tepid_map:
    input:
        r1=f"{DIR}/temp/{{sample}}/fastq/{{sample}}_1.fastq.gz",
        r2=f"{DIR}/temp/{{sample}}/fastq/{{sample}}_2.fastq.gz",
    output:
        bam=temp(f"{DIR}/temp/{{sample}}/bam/{{sample}}.bam"),
        bai=temp(f"{DIR}/temp/{{sample}}/bam/{{sample}}.bam.bai"),
        split_bam=temp(f"{DIR}/temp/{{sample}}/bam/{{sample}}.split.bam"),
    log:
        f"{DIR}/temp/{{sample}}/bam/tepid_map.log"
    threads: 4
    shell:
        r"""
        set -euo pipefail

        mkdir -p {DIR}/temp/{wildcards.sample}/bam
        cd {DIR}/temp/{wildcards.sample}/bam

        {MAMBA} run -n {TEPID_ENV} tepid-map \
            -x {BT2_INDEX} \
            -y {YAHA_INDEX} \
            -p {threads} \
            -s 500 \
            -n {wildcards.sample} \
            -1 {input.r1} \
            -2 {input.r2} \
            > {log} 2>&1

        test -s {output.bam}
        test -s {output.bai}
        test -s {output.split_bam}
        """


rule tepid_discover:
    input:
        bam=f"{DIR}/temp/{{sample}}/bam/{{sample}}.bam",
        bai=f"{DIR}/temp/{{sample}}/bam/{{sample}}.bam.bai",
        split_bam=f"{DIR}/temp/{{sample}}/bam/{{sample}}.split.bam",
        te=TE_BED,
    output:
        deletions=temp(f"{DIR}/temp/{{sample}}/bam/deletions_{{sample}}.bed"),
        insertions=temp(f"{DIR}/temp/{{sample}}/bam/insertions_{{sample}}.bed"),
        deletion_reads=temp(f"{DIR}/temp/{{sample}}/bam/deletion_reads_{{sample}}.txt"),
        insertion_reads=temp(f"{DIR}/temp/{{sample}}/bam/insertion_reads_{{sample}}.txt"),
        discover_log=temp(
            f"{DIR}/temp/{{sample}}/bam/tepid_discover_log_{{sample}}.txt"
        ),
    log:
        f"{DIR}/temp/{{sample}}/bam/tepid_discover.stdout.log"
    threads: 4
    shell:
        r"""
        set -euo pipefail

        cd {DIR}/temp/{wildcards.sample}/bam

        {MAMBA} run -n {TEPID_ENV} tepid-discover \
            -n {wildcards.sample} \
            -c {input.bam} \
            -s {input.split_bam} \
            -t {input.te} \
            -p {threads} \
            --strict \
            > {log} 2>&1

        test -f {output.deletions}
        test -f {output.insertions}
        test -f {output.deletion_reads}
        test -f {output.insertion_reads}
        test -f {output.discover_log}
        """


rule filter_and_map:
    input:
        bed=f"{DIR}/temp/{{sample}}/bam/deletions_{{sample}}.bed",
        te=TE_BED,
        bins=BINS_BED,
    output:
        counts=f"{DIR}/temp/{{sample}}/bam/{{sample}}_bin_counts.txt"
    log:
        f"{DIR}/temp/{{sample}}/bam/filter_and_map.log"
    shell:
        r"""
        set -euo pipefail

        workdir="{DIR}/temp/{wildcards.sample}/bam"
        ltr_names="$workdir/ltr_names.txt"
        ltr_bed="$workdir/{wildcards.sample}.ltr_deletions.bed"

        # Support both:
        # 1) 7-column TEPID BED: TE name in col5, family/superfamily in col6/7
        # 2) 6-column BED: TE name in col4 and LTR inferred from the TE name itself
        zcat -f {input.te} \
        | awk 'BEGIN{{FS=OFS="\t"}} (NF >= 7 && ($6 ~ /LTR/ || $7 ~ /LTR/)) {{print $5}} (NF == 6 && $4 ~ /LTR/) {{print $4}}' \
        | sort -u > "$ltr_names"

        awk 'BEGIN{{FS=OFS="\t"}} NR==FNR {{keep[$1]=1; next}} ($5 in keep) {{print $1, $2, $3}}' \
            "$ltr_names" {input.bed} > "$ltr_bed"

        {MAMBA} run -n {TEPID_ENV} bedtools intersect -a {input.bins} -b "$ltr_bed" -c > {output.counts} 2> {log}
        """


rule merge_matrix:
    input:
        expand(f"{DIR}/temp/{{sample}}/bam/{{sample}}_bin_counts.txt", sample=SAMPLES)
    output:
        f"{DIR}/final/final_LTR_1kb_matrix.tsv"
    run:
        final_df = None

        for counts_file in input:
            sample = os.path.basename(counts_file).replace("_bin_counts.txt", "")

            df = pd.read_csv(
                counts_file,
                sep="\t",
                header=None,
                names=["chr", "start", "end", sample],
            )
            df["Bin_ID"] = (
                df["chr"].astype(str)
                + ":"
                + df["start"].astype(str)
                + "-"
                + df["end"].astype(str)
            )

            sample_df = df[["Bin_ID", sample]].set_index("Bin_ID")

            if final_df is None:
                final_df = sample_df
            else:
                final_df = final_df.join(sample_df, how="outer")

        final_df = final_df.fillna(0).astype(int)

        os.makedirs(os.path.dirname(output[0]), exist_ok=True)
        final_df.to_csv(output[0], sep="\t")


rule write_all_samples:
    output:
        f"{COHORT_DIR}/all_samples.txt"
    run:
        os.makedirs(os.path.dirname(output[0]), exist_ok=True)
        with open(output[0], "w") as out:
            for sample in SAMPLES:
                out.write(f"{sample}\n")


rule merge_insertions:
    input:
        expand(f"{DIR}/temp/{{sample}}/bam/insertions_{{sample}}.bed", sample=SAMPLES)
    output:
        merged=f"{COHORT_DIR}/merged_insertions.bed",
        poly=f"{COHORT_DIR}/merged_insertions_poly_te.bed"
    params:
        workdir=f"{COHORT_DIR}/_merge_insertions_work",
        script=os.path.join(SCRIPTS_DIR, "merge_insertions.py"),
        samples=" ".join(SAMPLES)
    shell:
        r"""
        set -euo pipefail

        rm -rf "{params.workdir}"
        mkdir -p "{params.workdir}"

        linked=0

        for sample in {params.samples}; do
            src="{DIR}/temp/${{sample}}/bam/insertions_${{sample}}.bed"
            if [ -s "$src" ]; then
                mkdir -p "{params.workdir}/${{sample}}"
                ln -sf "$src" "{params.workdir}/${{sample}}/insertions_${{sample}}.bed"
                linked=$((linked + 1))
            fi
        done

        mkdir -p "$(dirname {output.merged})"

        if [ "$linked" -eq 0 ]; then
            : > {output.merged}
            : > {output.poly}
        else
            (
                cd "{params.workdir}"
                python "{params.script}" -f insertions
            )
            cp "{params.workdir}/insertions.bed" {output.merged}
            cp "{params.workdir}/insertions_poly_te.bed" {output.poly}
        fi
        """


rule merge_deletions:
    input:
        expand(f"{DIR}/temp/{{sample}}/bam/deletions_{{sample}}.bed", sample=SAMPLES)
    output:
        f"{COHORT_DIR}/merged_deletions.bed"
    params:
        workdir=f"{COHORT_DIR}/_merge_deletions_work",
        script=os.path.join(SCRIPTS_DIR, "merge_deletions.py"),
        samples=" ".join(SAMPLES)
    shell:
        r"""
        set -euo pipefail

        rm -rf "{params.workdir}"
        mkdir -p "{params.workdir}"

        linked=0

        for sample in {params.samples}; do
            src="{DIR}/temp/${{sample}}/bam/deletions_${{sample}}.bed"
            if [ -s "$src" ]; then
                mkdir -p "{params.workdir}/${{sample}}"
                ln -sf "$src" "{params.workdir}/${{sample}}/deletions_${{sample}}.bed"
                linked=$((linked + 1))
            fi
        done

        mkdir -p "$(dirname {output})"

        if [ "$linked" -eq 0 ]; then
            : > {output}
        else
            (
                cd "{params.workdir}"
                python "{params.script}" -f deletions
            )
            cp "{params.workdir}/deletions.bed" {output}
        fi
        """


rule flip_deletions:
    input:
        samples=f"{COHORT_DIR}/all_samples.txt",
        deletions=f"{COHORT_DIR}/merged_deletions.bed"
    output:
        f"{COHORT_DIR}/flipped_deletions.bed"
    params:
        script=os.path.join(SCRIPTS_DIR, "flip_deletions.py"),
        reference=REFERENCE_SAMPLE
    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {output})"
        python "{params.script}" \
            -s {input.samples} \
            -d {input.deletions} \
            -r {params.reference} \
            -o {output}
        """


rule tepid_refine:
    input:
        bam=f"{DIR}/temp/{{sample}}/bam/{{sample}}.bam",
        bai=f"{DIR}/temp/{{sample}}/bam/{{sample}}.bam.bai",
        split_bam=f"{DIR}/temp/{{sample}}/bam/{{sample}}.split.bam",
        te=TE_BED,
        insertions=f"{COHORT_DIR}/merged_insertions.bed",
        deletions=f"{COHORT_DIR}/merged_deletions.bed",
        samples=f"{COHORT_DIR}/all_samples.txt"
    output:
        second_pass_insertion=temp(
            f"{DIR}/temp/{{sample}}/bam/second_pass_insertion_{{sample}}.bed"
        ),
        second_pass_insertion_reads=temp(
            f"{DIR}/temp/{{sample}}/bam/second_pass_reads_insertion_{{sample}}.txt"
        ),
        ambiguous_insertion=temp(
            f"{DIR}/temp/{{sample}}/bam/ambiguous_insertion_{{sample}}.bed"
        ),
        second_pass_deletion=temp(
            f"{DIR}/temp/{{sample}}/bam/second_pass_deletion_{{sample}}.bed"
        ),
        second_pass_deletion_reads=temp(
            f"{DIR}/temp/{{sample}}/bam/second_pass_reads_deletion_{{sample}}.txt"
        ),
        ambiguous_deletion=temp(
            f"{DIR}/temp/{{sample}}/bam/ambiguous_deletion_{{sample}}.bed"
        )
    log:
        f"{DIR}/temp/{{sample}}/bam/tepid_refine.log"
    threads: 4
    shell:
        r"""
        set -euo pipefail

        cd {DIR}/temp/{wildcards.sample}/bam

        {MAMBA} run -n {TEPID_ENV} tepid-refine \
            -n {wildcards.sample} \
            -c {input.bam} \
            -s {input.split_bam} \
            -t {input.te} \
            -a {input.samples} \
            -i {input.insertions} \
            -d {input.deletions} \
            -p {threads} \
            > {log} 2>&1

        test -f {output.second_pass_insertion}
        test -f {output.second_pass_insertion_reads}
        test -f {output.ambiguous_insertion}
        test -f {output.second_pass_deletion}
        test -f {output.second_pass_deletion_reads}
        test -f {output.ambiguous_deletion}
        """


rule build_refined_insertions_per_sample:
    input:
        original=f"{DIR}/temp/{{sample}}/bam/insertions_{{sample}}.bed",
        second_pass=f"{DIR}/temp/{{sample}}/bam/second_pass_insertion_{{sample}}.bed"
    output:
        temp(f"{DIR}/temp/{{sample}}/bam/refined_insertions_{{sample}}.bed")
    shell:
        r"""
        set -euo pipefail
        cat {input.original} {input.second_pass} > {output}
        """


rule build_refined_deletions_per_sample:
    input:
        original=f"{DIR}/temp/{{sample}}/bam/deletions_{{sample}}.bed",
        second_pass=f"{DIR}/temp/{{sample}}/bam/second_pass_deletion_{{sample}}.bed"
    output:
        temp(f"{DIR}/temp/{{sample}}/bam/refined_deletions_{{sample}}.bed")
    shell:
        r"""
        set -euo pipefail
        cat {input.original} {input.second_pass} > {output}
        """


rule merge_refined_insertions:
    input:
        expand(
            f"{DIR}/temp/{{sample}}/bam/refined_insertions_{{sample}}.bed", sample=SAMPLES
        )
    output:
        merged=f"{COHORT_DIR}/refined_insertions.bed",
        poly=f"{COHORT_DIR}/refined_insertions_poly_te.bed"
    params:
        workdir=f"{COHORT_DIR}/_merge_refined_insertions_work",
        script=os.path.join(SCRIPTS_DIR, "merge_insertions.py"),
        samples=" ".join(SAMPLES),
        prefix="refined_insertions"
    shell:
        r"""
        set -euo pipefail

        rm -rf "{params.workdir}"
        mkdir -p "{params.workdir}"

        linked=0
        for sample in {params.samples}; do
            src="{DIR}/temp/${{sample}}/bam/refined_insertions_${{sample}}.bed"
            if [ -s "$src" ]; then
                mkdir -p "{params.workdir}/${{sample}}"
                ln -sf "$src" "{params.workdir}/${{sample}}/{params.prefix}_${{sample}}.bed"
                linked=$((linked + 1))
            fi
        done

        mkdir -p "$(dirname {output.merged})"

        if [ "$linked" -eq 0 ]; then
            : > {output.merged}
            : > {output.poly}
        else
            (
                cd "{params.workdir}"
                python "{params.script}" -f {params.prefix}
            )
            cp "{params.workdir}/{params.prefix}.bed" {output.merged}
            cp "{params.workdir}/{params.prefix}_poly_te.bed" {output.poly}
        fi
        """


rule merge_refined_deletions:
    input:
        expand(
            f"{DIR}/temp/{{sample}}/bam/refined_deletions_{{sample}}.bed", sample=SAMPLES
        )
    output:
        f"{COHORT_DIR}/refined_deletions.bed"
    params:
        workdir=f"{COHORT_DIR}/_merge_refined_deletions_work",
        script=os.path.join(SCRIPTS_DIR, "merge_deletions.py"),
        samples=" ".join(SAMPLES),
        prefix="refined_deletions"
    shell:
        r"""
        set -euo pipefail

        rm -rf "{params.workdir}"
        mkdir -p "{params.workdir}"

        linked=0
        for sample in {params.samples}; do
            src="{DIR}/temp/${{sample}}/bam/refined_deletions_${{sample}}.bed"
            if [ -s "$src" ]; then
                mkdir -p "{params.workdir}/${{sample}}"
                ln -sf "$src" "{params.workdir}/${{sample}}/{params.prefix}_${{sample}}.bed"
                linked=$((linked + 1))
            fi
        done

        mkdir -p "$(dirname {output})"

        if [ "$linked" -eq 0 ]; then
            : > {output}
        else
            (
                cd "{params.workdir}"
                python "{params.script}" -f {params.prefix}
            )
            cp "{params.workdir}/{params.prefix}.bed" {output}
        fi
        """


rule merge_ambiguous_insertions:
    input:
        expand(
            f"{DIR}/temp/{{sample}}/bam/ambiguous_insertion_{{sample}}.bed", sample=SAMPLES
        )
    output:
        f"{COHORT_DIR}/ambiguous_insertion.bed"
    params:
        workdir=f"{COHORT_DIR}/_merge_ambiguous_insertions_work",
        script=os.path.join(SCRIPTS_DIR, "merge_insertions.py"),
        samples=" ".join(SAMPLES),
        prefix="ambiguous_insertion"
    shell:
        r"""
        set -euo pipefail

        rm -rf "{params.workdir}"
        mkdir -p "{params.workdir}"

        linked=0
        for sample in {params.samples}; do
            src="{DIR}/temp/${{sample}}/bam/ambiguous_insertion_${{sample}}.bed"
            if [ -s "$src" ]; then
                mkdir -p "{params.workdir}/${{sample}}"
                ln -sf "$src" "{params.workdir}/${{sample}}/{params.prefix}_${{sample}}.bed"
                linked=$((linked + 1))
            fi
        done

        mkdir -p "$(dirname {output})"

        if [ "$linked" -eq 0 ]; then
            : > {output}
        else
            (
                cd "{params.workdir}"
                python "{params.script}" -f {params.prefix}
            )
            cp "{params.workdir}/{params.prefix}.bed" {output}
        fi
        """


rule merge_ambiguous_deletions:
    input:
        expand(
            f"{DIR}/temp/{{sample}}/bam/ambiguous_deletion_{{sample}}.bed", sample=SAMPLES
        )
    output:
        f"{COHORT_DIR}/ambiguous_deletion.bed"
    params:
        workdir=f"{COHORT_DIR}/_merge_ambiguous_deletions_work",
        script=os.path.join(SCRIPTS_DIR, "merge_deletions.py"),
        samples=" ".join(SAMPLES),
        prefix="ambiguous_deletion"
    shell:
        r"""
        set -euo pipefail

        rm -rf "{params.workdir}"
        mkdir -p "{params.workdir}"

        linked=0
        for sample in {params.samples}; do
            src="{DIR}/temp/${{sample}}/bam/ambiguous_deletion_${{sample}}.bed"
            if [ -s "$src" ]; then
                mkdir -p "{params.workdir}/${{sample}}"
                ln -sf "$src" "{params.workdir}/${{sample}}/{params.prefix}_${{sample}}.bed"
                linked=$((linked + 1))
            fi
        done

        mkdir -p "$(dirname {output})"

        if [ "$linked" -eq 0 ]; then
            : > {output}
        else
            (
                cd "{params.workdir}"
                python "{params.script}" -f {params.prefix}
            )
            cp "{params.workdir}/{params.prefix}.bed" {output}
        fi
        """


rule flip_refined_deletions:
    input:
        samples=f"{COHORT_DIR}/all_samples.txt",
        deletions=f"{COHORT_DIR}/refined_deletions.bed"
    output:
        f"{COHORT_DIR}/refined_flipped_deletions.bed"
    params:
        script=os.path.join(SCRIPTS_DIR, "flip_deletions.py"),
        reference=REFERENCE_SAMPLE
    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {output})"
        python "{params.script}" \
            -s {input.samples} \
            -d {input.deletions} \
            -r {params.reference} \
            -o {output}
        """


rule genotype_insertions:
    input:
        ambiguous=f"{COHORT_DIR}/ambiguous_insertion.bed",
        merged=f"{COHORT_DIR}/refined_insertions.bed",
        samples=f"{COHORT_DIR}/all_samples.txt"
    output:
        f"{COHORT_DIR}/genotype_insertions.tsv"
    params:
        script=os.path.join(SCRIPTS_DIR, "genotype.py"),
        reference=REFERENCE_SAMPLE
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {output})"
        python "{params.script}" \
            -i \
            -a {input.ambiguous} \
            -m {input.merged} \
            -s {input.samples} \
            -r {params.reference} \
            > {output}
        """


rule genotype_deletions:
    input:
        ambiguous=f"{COHORT_DIR}/ambiguous_deletion.bed",
        merged=f"{COHORT_DIR}/refined_deletions.bed",
        samples=f"{COHORT_DIR}/all_samples.txt"
    output:
        f"{COHORT_DIR}/genotype_deletions.tsv"
    params:
        script=os.path.join(SCRIPTS_DIR, "genotype.py"),
        reference=REFERENCE_SAMPLE
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {output})"
        python "{params.script}" \
            -d \
            -a {input.ambiguous} \
            -m {input.merged} \
            -s {input.samples} \
            -r {params.reference} \
            > {output}
        """
