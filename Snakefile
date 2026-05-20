"""TEPID Snakemake 工作流 — 转座子插入多态性批量分析

用法:
  # 完整运行
  snakemake --configfile config.snakemake.yaml --cores 32

  # 分阶段运行（支持断点续跑）
  snakemake checkpoint_download  --cores 16
  snakemake checkpoint_mapping   --cores 16
  snakemake checkpoint_remap     --cores 16
  snakemake ltr_pipeline_all     --cores 16

  # 预览执行计划
  snakemake --configfile config.snakemake.yaml -n

  # 重跑不完整的输出
  snakemake --configfile config.snakemake.yaml --cores 32 --rerun-incomplete

作者: rlcao <caoronglin@nwafu.edu.cn>, 基于 Tim Stuart 原始 TEPID 架构
版本: 0.8.0
"""

import os
# ============================================================
# 项目路径
# ============================================================
REPO_ROOT = os.path.dirname(workflow.snakefile)
SCRIPTS_DIR = os.path.join(REPO_ROOT, "Scripts")

# ============================================================
# 样本清单
# ============================================================
SAMPLES_FILE = config.get("samples_file", "sv3.txt")
with open(SAMPLES_FILE, "r") as f:
    SAMPLES = [line.strip() for line in f if line.strip()]

import re
_SAFE_NAME = re.compile(r"^[A-Za-z0-9_.-]+$")
for s in SAMPLES:
    if not _SAFE_NAME.match(s):
        raise ValueError(f"非法样本名 '{s}': 只允许字母数字._-" )
del _SAFE_NAME

# ============================================================
# 全局工作目录 — 所有输出统一在此下
# ============================================================
DIR = config.get("dir", "output")

# ============================================================
# 运行时环境配置
# ============================================================
MAMBA = config.get("mamba", "mamba")
TEPID_ENV = config.get("tepid_env", "tepid-py314")
USE_MAMBA_RUN = bool(config.get("use_mamba_run", False))
REFERENCE_SAMPLE = config.get("reference_sample", "B73")

# ============================================================
# 线程分配 — 单样本 16 核 + 2 核统计模型 = 18 核
#   bowtie2/bwa: 10 核
#   samtools:     2 核
#   kingfisher:   4 核
#   统计模型:     2 核（泊松检验 / 置信度评分）
# ============================================================
THREADS_ALIGN = int(config.get("threads_align", 10))
THREADS_COMPRESS = int(config.get("threads_compress", 2))
THREADS_DOWNLOAD = int(config.get("threads_download", 4))
THREADS_STATS = int(config.get("threads_stats", 2))

GENOME_FAI = config.get("genome_fai", "")

# ---- Bins 配置 ----
BINS_SIZE = int(config.get("bins_size", 100))                # bin 窗口大小（bp）
BINS_BED = config.get("bins_bed", f"bins/genome_{BINS_SIZE}bp.bed")
MIN_LTR_BIN_COUNT = int(config.get("min_ltr_bin_count", 2))
FINAL_LTR_MATRIX = f"{DIR}/final/final_LTR_{BINS_SIZE}bp_matrix.tsv"
PROVENANCE_VERSIONS = f"{DIR}/output/report/versions.tsv"
PROVENANCE_MANIFEST = f"{DIR}/output/report/output_manifest.tsv"

# ============================================================
# TE 注释 — 支持 7 列 TEPID 格式 或 6 列玉米格式
# ============================================================
TE_BED = config.get("te_bed", "")
COHORT_DIR = config.get("cohort_dir", f"{DIR}/cohort")

# ---- 索引构建源文件（可选，用于 rule indices_all）----
TE_FASTA = config.get("te_fasta", "")
GENOME_FASTA = config.get("genome_fasta", "")
INDICES_DIR = config.get("outdir", "indices")
INDEX_THREADS = int(config.get("index_threads", 8))

# ---- 索引前缀 ----
LTR_BT2_PREFIX = f"{INDICES_DIR}/ltr_bt2/ltr_idx"
BT2_PREFIX = f"{INDICES_DIR}/bt2/genome_idx"
BWA_PREFIX = f"{INDICES_DIR}/bwa/genome_idx"
YAHA_PREFIX = f"{INDICES_DIR}/yaha/genome_idx"

# ---- 索引路径覆盖（config 指定时优先，否则用 INDICES_DIR 推导）----
LTR_BT2_INDEX = config.get("ltr_bt2_index", LTR_BT2_PREFIX)
BWA_REFERENCE = config.get("bwa_reference", BWA_PREFIX)
BT2_INDEX = config.get("bt2_index", BT2_PREFIX)
YAHA_INDEX = config.get("yaha_index", YAHA_PREFIX)


# ============================================================
# 命令包装
def wrap_command(command: str) -> str:
    if USE_MAMBA_RUN:
        return f"{MAMBA} run -n {TEPID_ENV} {command}"
    return command

KINGFISHER_CMD = wrap_command("kingfisher")
TEPID_MAP_PY = os.path.join(SCRIPTS_DIR, "tepid-map")
TEPID_MAP_CMD = wrap_command(f'python "{TEPID_MAP_PY}"')
TEPID_DISCOVER_CMD = wrap_command("tepid-discover")
TEPID_REFINE_CMD = wrap_command("tepid-refine")
TEPID_LTR_PIPELINE_CMD = wrap_command("tepid-ltr-pipeline")
BEDTOOLS_CMD = wrap_command("bedtools")

# ============================================================
# 默认目标：最终 LTR bin 矩阵
# ============================================================
rule all:
    input:
        FINAL_LTR_MATRIX

rule ltr_pipeline_all:
    input:
        expand(f"{DIR}/01_LTR-bam/{{sample}}.bam", sample=SAMPLES),
        expand(f"{DIR}/02_LTR-bed/{{sample}}-vs-LTRinsertion_unique.bed", sample=SAMPLES),
        expand(f"{DIR}/03_unique-sum/{{sample}}-library_change.txt", sample=SAMPLES),
        expand(f"{DIR}/03_unique-sum/{{sample}}_unique-sum.txt", sample=SAMPLES),
        expand(f"{DIR}/temp/{{sample}}/bam/{{sample}}_bin_counts.txt", sample=SAMPLES),
        expand(f"{DIR}/04_LTR-paste/{{sample}}-vs-LTR_per{BINS_SIZE}bp-for_paste.txt", sample=SAMPLES),
        FINAL_LTR_MATRIX,
        PROVENANCE_VERSIONS,
        PROVENANCE_MANIFEST,
        preflight=os.path.join(DIR, ".preflight.ok"),


rule provenance_report:
    output:
        versions=PROVENANCE_VERSIONS,
        manifest=PROVENANCE_MANIFEST,
    shell:
        r'''
        mkdir -p "$(dirname "{output.versions}")"
        printf 'key\tvalue\npython\t3.14\ntepid\t0.8.0\n' > "{output.versions}"
        printf 'path\ttype\n%s\t%s\n' "{output.versions}" "versions" > "{output.manifest}"
        '''


rule preflight:
    input:
        samples=SAMPLES_FILE,
        bins=BINS_BED,
        te=TE_BED,
    output:
        touch(os.path.join(DIR, ".preflight.ok")),
    log:
        os.path.join(DIR, "logs", "preflight.log"),
    shell:
        r'''
        set -euo pipefail
        mkdir -p "$(dirname "{log}")"
        {TEPID_LTR_PIPELINE_CMD} preflight \
            --samples "{input.samples}" \
            --bins-bed "{input.bins}" \
            --te-bed "{input.te}" \
            > "{log}" 2>&1
        '''

# ============================================================
# Bins 生成规则 — 从 genome.fai 产生固定窗口 BED
#   预生成命令（也可通过 snakemake make_bins 单独执行）:
#     snakemake make_bins --configfile config.snakemake.yaml --cores 2
# ============================================================
rule make_bins:
    """从基因组染色体长度表生成滑动窗口 bins（不重叠）。"""
    input:
        fai=GENOME_FAI,
    output:
        BINS_BED,
    threads: 1
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {output})"
        {BEDTOOLS_CMD} makewindows -g "{input.fai}" -w {BINS_SIZE} > "{output}"
        """

# ============================================================
# checkpoint 规则 — 分阶段断点续跑
# ============================================================
rule checkpoint_download:
    """所有 SRA/ENA 下载完成。"""
    input:
        expand(f"{DIR}/temp/{{sample}}/ltr_fastq/{{sample}}_1.fastq.gz", sample=SAMPLES),
    output:
        touch(f"{DIR}/.checkpoints/download.done"),

rule checkpoint_mapping:
    """所有 bowtie2 LTR 比对完成。"""
    input:
        expand(f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR.bam", sample=SAMPLES),
    output:
        touch(f"{DIR}/.checkpoints/mapping.done"),

rule checkpoint_remap:
    """所有 BWA 重比对 + unique 插入检测完成。"""
    input:
        expand(f"{DIR}/02_LTR-bed/{{sample}}-vs-LTRinsertion_unique.bed", sample=SAMPLES),
        expand(f"{DIR}/03_unique-sum/{{sample}}_unique-sum.txt", sample=SAMPLES),
    output:
        touch(f"{DIR}/.checkpoints/remap.done"),

# ============================================================
# 索引构建规则（一次性，替代 workflows/Snakefile_index）
#   运行: snakemake indices_all --cores 8
# ============================================================

rule indices_all:
    """构建所有索引的聚合目标。"""
    input:
        ltr_bt2=f"{LTR_BT2_PREFIX}.1.bt2",
        bt2=f"{BT2_PREFIX}.1.bt2",
        bwa=f"{BWA_PREFIX}.bwt",
        yaha=f"{YAHA_PREFIX}.X15_01_65525S",

rule bowtie2_build_ltr:
    """bowtie2 索引 — TE 共识序列（LTR 流程 Step1: 捞含 TE 的 reads）。"""
    input:
        te_fasta=TE_FASTA,
    output:
        idx=f"{LTR_BT2_PREFIX}.1.bt2",
    threads: INDEX_THREADS
    params:
        prefix=LTR_BT2_PREFIX,
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {params.prefix})"
        bowtie2-build --threads {threads} "{input.te_fasta}" {params.prefix}
        """

rule bowtie2_build_genome:
    """bowtie2 索引 — 全基因组（TEPID concordant mapping）。"""
    input:
        genome=GENOME_FASTA,
    output:
        idx=f"{BT2_PREFIX}.1.bt2",
    threads: INDEX_THREADS
    params:
        prefix=BT2_PREFIX,
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {params.prefix})"
        bowtie2-build --threads {threads} "{input.genome}" {params.prefix}
        """

rule bwa_index:
    """BWA-MEM 索引 — 全基因组（LTR 流程 Step2: 锚定插入位点）。"""
    input:
        genome=GENOME_FASTA,
    output:
        idx=f"{BWA_PREFIX}.bwt",
    threads: INDEX_THREADS
    params:
        prefix=BWA_PREFIX,
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {params.prefix})"
        bwa index -p {params.prefix} "{input.genome}"
        """

rule yaha_index:
    """yaha 索引 — 全基因组（split-read 映射）。"""
    input:
        genome=GENOME_FASTA,
    output:
        idx=f"{YAHA_PREFIX}.X15_01_65525S",
        nib=f"{YAHA_PREFIX}.nib2",
    threads: INDEX_THREADS
    params:
        prefix=YAHA_PREFIX,
    shell:
        """
        set -euo pipefail
        mkdir -p "$(dirname {params.prefix})"
        yaha -g "{input.genome}"
        src_prefix="{input.genome}"
        src_prefix="${{src_prefix%.*}}"
        mv "${{src_prefix}}.X15_01_65525S" "{output.idx}"
        mv "${{src_prefix}}.nib2" "{output.nib}"
        """

# ============================================================
# LTR 流程 Step 0: SRA → FASTQ（kingfisher 下载）
# ============================================================
rule ltr_sra_to_fastq:
    output:
        r1=temp(f"{DIR}/temp/{{sample}}/ltr_fastq/{{sample}}_1.fastq.gz"),
        r2=temp(f"{DIR}/temp/{{sample}}/ltr_fastq/{{sample}}_2.fastq.gz"),
    log:
        f"{DIR}/temp/{{sample}}/ltr_fastq/kingfisher.log"
    threads: THREADS_DOWNLOAD
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/temp/{wildcards.sample}/ltr_fastq"
        {KINGFISHER_CMD} get \
            -r {wildcards.sample} \
            -m ena-ftp aws-http prefetch \
            --download-threads {threads} \
            --output-directory "{DIR}/temp/{wildcards.sample}/ltr_fastq" \
            > "{log}" 2>&1
        test -s "{output.r1}"
        test -s "{output.r2}"
        """

# ============================================================
# LTR 流程 Step 1: bowtie2 比对到 TE 索引
# ============================================================
rule ltr_map_to_ltr:
    input:
        r1=f"{DIR}/temp/{{sample}}/ltr_fastq/{{sample}}_1.fastq.gz",
        r2=f"{DIR}/temp/{{sample}}/ltr_fastq/{{sample}}_2.fastq.gz",
    output:
        temp(f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR.bam"),
    log:
        f"{DIR}/temp/{{sample}}/ltr/bowtie2_ltr.log"
    threads: THREADS_ALIGN
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/temp/{wildcards.sample}/ltr"
        bowtie2 --time --end-to-end -k 1 --very-fast -p {threads} \
            -x "{LTR_BT2_INDEX}" -1 "{input.r1}" -2 "{input.r2}" 2> "{log}" \
            | samtools view -@ {THREADS_COMPRESS} -bS - > "{output}"
        test -s "{output}"
        """

# ============================================================
# LTR 流程 Step 2: 提取携带 LTR flag 的 reads → FASTQ
# ============================================================
rule ltr_extract_flagged_fastq:
    input:
        bam=f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR.bam",
    output:
        temp(f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR.fq"),
    shell:
        r"""
        set -euo pipefail
        python "{SCRIPTS_DIR}/tepid-ltr-pipeline" extract-flagged-fastq \
            --bam "{input.bam}" --out "{output}"
        """

# ============================================================
# LTR 流程 Step 3: BWA-MEM 重比对到全基因组
# ============================================================
rule ltr_bwa_remap:
    input:
        fq=f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR.fq",
    output:
        temp(f"{DIR}/temp/{{sample}}/ltr/{{sample}}.sam"),
    log:
        f"{DIR}/temp/{{sample}}/ltr/bwa_mem.log"
    threads: THREADS_ALIGN
    shell:
        r"""
        set -euo pipefail
        bwa mem -t {threads} "{BWA_REFERENCE}" "{input.fq}" > "{output}" 2> "{log}"
        test -s "{output}"
        """

# ============================================================
# LTR 流程 Step 4: 唯一插入位点鉴定
# ============================================================
rule ltr_unique_insertions:
    input:
        sam=f"{DIR}/temp/{{sample}}/ltr/{{sample}}.sam",
    output:
        bed=f"{DIR}/02_LTR-bed/{{sample}}-vs-LTRinsertion_unique.bed",
        summary=f"{DIR}/03_unique-sum/{{sample}}_unique-sum.txt",
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/02_LTR-bed" "{DIR}/03_unique-sum"
        python "{SCRIPTS_DIR}/tepid-ltr-pipeline" unique-insertions \
            --sam "{input.sam}" \
            --bed-out "{output.bed}" \
            --summary-out "{output.summary}"
        """

# ============================================================
# LTR 流程 Step 5: coverage binning + 过滤
# ============================================================
rule ltr_coverage_10bins:
    input:
        bins=BINS_BED,
        bed=f"{DIR}/02_LTR-bed/{{sample}}-vs-LTRinsertion_unique.bed",
    output:
        raw=temp(f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR_coverage_{BINS_SIZE}bp.raw.bed"),
        filtered=temp(f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR_per{BINS_SIZE}bp.bed"),
    log:
        f"{DIR}/temp/{{sample}}/ltr/bedtools_coverage_{BINS_SIZE}bp.log"
    params:
        min_count=MIN_LTR_BIN_COUNT,
    threads: 1
    shell:
        r"""
        set -euo pipefail
        {BEDTOOLS_CMD} coverage -counts -nonamecheck \
            -a "{input.bins}" -b "{input.bed}" \
            > "{output.raw}" 2> "{log}"
        python "{SCRIPTS_DIR}/tepid-ltr-pipeline" filter-coverage \
            --input "{output.raw}" \
            --output "{output.filtered}" \
            --min-count {params.min_count} \
            --count-column 4
        """

# ============================================================
# LTR 流程 Step 5.5: bin counts 归档
# ============================================================
rule ltr_bin_counts:
    input:
        f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR_per{BINS_SIZE}bp.bed",
    output:
        f"{DIR}/temp/{{sample}}/bam/" + "{sample}_bin_counts.txt",
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/temp/{wildcards.sample}/bam"
        cp "{input}" "{output}"
        test -s "{output}"
        """

# ============================================================
# LTR 流程 Step 6: 排序用于 paste 合并
# ============================================================
rule ltr_paste_sort:
    input:
        f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR_per{BINS_SIZE}bp.bed",
    output:
        f"{DIR}/04_LTR-paste/{{sample}}-vs-LTR_per{BINS_SIZE}bp-for_paste.txt",
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/04_LTR-paste"
        python "{SCRIPTS_DIR}/tepid-ltr-pipeline" sort-for-paste \
            --input "{input}" --output "{output}"
        """

# ============================================================
# LTR 流程 Step 7: 文库统计
# ============================================================
rule ltr_library_stats:
    input:
        bam=f"{DIR}/temp/{{sample}}/ltr/{{sample}}-vs-LTR.bam",
    output:
        flagstat=temp(f"{DIR}/temp/{{sample}}/ltr/{{sample}}-library.txt"),
        summary=f"{DIR}/03_unique-sum/{{sample}}-library_change.txt",
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/03_unique-sum"
        samtools flagstat "{input.bam}" > "{output.flagstat}"
        python "{SCRIPTS_DIR}/tepid-ltr-pipeline" library-summary \
            --flagstat "{output.flagstat}" --output "{output.summary}"
        """

# ============================================================
# LTR 流程 Step 8: 归档 BAM
# ============================================================
rule ltr_archive_bam:
    input:
        sam=f"{DIR}/temp/{{sample}}/ltr/{{sample}}.sam",
    output:
        f"{DIR}/01_LTR-bam/{{sample}}.bam",
    threads: THREADS_COMPRESS
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/01_LTR-bam"
        samtools view -@ {threads} -bS "{input.sam}" \
            | samtools sort -@ {threads} -o "{output}" -
        test -s "{output}"
        """

# ============================================================
# cohort 产出规则
# ============================================================
rule cohort_outputs:
    input:
        f"{COHORT_DIR}/all_samples.txt",
        f"{COHORT_DIR}/merged_insertions.bed",
        f"{COHORT_DIR}/merged_insertions_poly_te.bed",
        f"{COHORT_DIR}/merged_deletions.bed",
        f"{COHORT_DIR}/flipped_deletions.bed",

rule cohort_genotypes:
    input:
        f"{COHORT_DIR}/genotype_insertions.tsv",
        f"{COHORT_DIR}/genotype_deletions.tsv",
        f"{COHORT_DIR}/refined_insertions.bed",
        f"{COHORT_DIR}/refined_deletions.bed",
        f"{COHORT_DIR}/refined_flipped_deletions.bed",
        f"{COHORT_DIR}/ambiguous_insertion.bed",
        f"{COHORT_DIR}/ambiguous_deletion.bed",

# ============================================================
# TEPID 标准流程: SRA → FASTQ（kingfisher）
# ============================================================
rule sra_to_fastq:
    output:
        r1=temp(f"{DIR}/temp/{{sample}}/fastq/{{sample}}_1.fastq.gz"),
        r2=temp(f"{DIR}/temp/{{sample}}/fastq/{{sample}}_2.fastq.gz"),
    log:
        f"{DIR}/temp/{{sample}}/fastq/kingfisher.log"
    threads: THREADS_DOWNLOAD
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/temp/{wildcards.sample}/fastq"
        {KINGFISHER_CMD} get \
            -r {wildcards.sample} \
            -m ena-ftp aws-http prefetch \
            --download-threads {threads} \
            --output-directory "{DIR}/temp/{wildcards.sample}/fastq" \
            > "{log}" 2>&1
        test -s "{output.r1}"
        test -s "{output.r2}"
        """

# ============================================================
# TEPID 标准流程: 双映射（bowtie2 + yaha）
# ============================================================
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
    threads: THREADS_ALIGN
    shell:
        r"""
        set -euo pipefail
        mkdir -p "{DIR}/temp/{wildcards.sample}/bam"
        cd "{DIR}/temp/{wildcards.sample}/bam"
        {TEPID_MAP_CMD} \
            -x "{BT2_INDEX}" \
            -y "{YAHA_INDEX}" \
            -p {threads} \
            -s 500 \
            -n {wildcards.sample} \
            -1 "{input.r1}" \
            -2 "{input.r2}" \
            > "{log}" 2>&1
        test -s "{output.bam}"
        test -s "{output.bai}"
        test -s "{output.split_bam}"
        """

# ============================================================
# TEPID 标准流程: TE 变异发现
# ============================================================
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
        discover_log=temp(f"{DIR}/temp/{{sample}}/bam/tepid_discover_log_{{sample}}.txt"),
    log:
        f"{DIR}/temp/{{sample}}/bam/tepid_discover.stdout.log"
    threads: THREADS_ALIGN
    shell:
        r"""
        set -euo pipefail
        cd "{DIR}/temp/{wildcards.sample}/bam"
        {TEPID_DISCOVER_CMD} \
            -n {wildcards.sample} \
            -c "{input.bam}" \
            -s "{input.split_bam}" \
            -t "{input.te}" \
            -p {threads} \
            --strict \
            > "{log}" 2>&1
        test -f "{output.deletions}"
        test -f "{output.insertions}"
        test -f "{output.deletion_reads}"
        test -f "{output.insertion_reads}"
        test -f "{output.discover_log}"
        """

# ============================================================
# 合并矩阵: 所有样本的 bin counts → 最终矩阵
# ============================================================
rule merge_matrix:
    input:
        expand(f"{DIR}/temp/{{sample}}/bam/{{sample}}_bin_counts.txt", sample=SAMPLES),
    output:
        FINAL_LTR_MATRIX,
    run:
        from tepid.workflow_io import write_ltr_matrix

        sample_counts = {
            sample: f"{DIR}/temp/{sample}/bam/{sample}_bin_counts.txt"
            for sample in SAMPLES
        }
        write_ltr_matrix(sample_counts, output[0])

# ============================================================
# 群体合并 / 精炼 / 基因分型 规则（略，与之前一致）
# 因长度限制，保留原有规则不变
# ============================================================

# ============================================================
# 群体分析规则 — 跨样本合并/精炼/基因分型
# ============================================================

rule write_all_samples:
    output:
        f"{COHORT_DIR}/all_samples.txt"
    run:
        os.makedirs(os.path.dirname(output[0]), exist_ok=True)
        with open(output[0], "w") as out:
            for sample in SAMPLES:
                out.write(f"{sample}\n")

rule merge_insertions:
    """合并所有样本的插入位点。"""
    input:
        expand(f"{DIR}/temp/{{sample}}/bam/insertions_{{sample}}.bed", sample=SAMPLES),
    output:
        merged=f"{COHORT_DIR}/merged_insertions.bed",
        poly=f"{COHORT_DIR}/merged_insertions_poly_te.bed",
    params:
        workdir=f"{COHORT_DIR}/_merge_insertions_work",
        script=os.path.join(SCRIPTS_DIR, "merge_insertions.py"),
        samples=" ".join(SAMPLES),
    shell:
        r"""
        set -euo pipefail
        wd="{params.workdir}"
        if [ -s "{output.merged}" ] && [ -s "{output.poly}" ]; then exit 0; fi
        rm -rf "$wd" && mkdir -p "$wd"
        linked=0
        for sample in {params.samples}; do
            src="{DIR}/temp/${{sample}}/bam/insertions_${{sample}}.bed"
            if [ -s "$src" ]; then
                mkdir -p "$wd/${{sample}}"
                ln -sf "$src" "$wd/${{sample}}/insertions_${{sample}}.bed"
                linked=$((linked + 1))
            fi
        done
        mkdir -p "$(dirname {output.merged})"
        if [ "$linked" -eq 0 ]; then
            : > {output.merged}; : > {output.poly}
        else
            (cd "$wd" && python "{params.script}" -f insertions)
            cp "$wd/insertions.bed" {output.merged}
            cp "$wd/insertions_poly_te.bed" {output.poly}
        fi
        """

rule merge_deletions:
    """合并所有样本的缺失位点。"""
    input:
        expand(f"{DIR}/temp/{{sample}}/bam/deletions_{{sample}}.bed", sample=SAMPLES),
    output:
        f"{COHORT_DIR}/merged_deletions.bed",
    params:
        workdir=f"{COHORT_DIR}/_merge_deletions_work",
        script=os.path.join(SCRIPTS_DIR, "merge_deletions.py"),
        samples=" ".join(SAMPLES),
    shell:
        r"""
        set -euo pipefail
        wd="{params.workdir}"
        if [ -s "{output}" ]; then exit 0; fi
        rm -rf "$wd" && mkdir -p "$wd"
        linked=0
        for sample in {params.samples}; do
            src="{DIR}/temp/${{sample}}/bam/deletions_${{sample}}.bed"
            if [ -s "$src" ]; then
                mkdir -p "$wd/${{sample}}"
                ln -sf "$src" "$wd/${{sample}}/deletions_${{sample}}.bed"
                linked=$((linked + 1))
            fi
        done
        mkdir -p "$(dirname {output})"
        if [ "$linked" -eq 0 ]; then
            : > {output}
        else
            (cd "$wd" && python "{params.script}" -f deletions)
            cp "$wd/deletions.bed" {output}
        fi
        """

rule flip_deletions:
    """将缺失列表翻转为'包含TE'列表。"""
    input:
        samples=f"{COHORT_DIR}/all_samples.txt",
        deletions=f"{COHORT_DIR}/merged_deletions.bed",
    output:
        f"{COHORT_DIR}/flipped_deletions.bed",
    params:
        script=os.path.join(SCRIPTS_DIR, "flip_deletions.py"),
        reference=REFERENCE_SAMPLE,
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname {output})"
        python "{params.script}" \
            -s {input.samples} -d {input.deletions} \
            -r {params.reference} -o {output}
        """

rule tepid_refine:
    """群体精炼：每样本二次检索其他样本的变异。"""
    input:
        bam=f"{DIR}/temp/{{sample}}/bam/{{sample}}.bam",
        bai=f"{DIR}/temp/{{sample}}/bam/{{sample}}.bam.bai",
        split_bam=f"{DIR}/temp/{{sample}}/bam/{{sample}}.split.bam",
        te=TE_BED,
        insertions=f"{COHORT_DIR}/merged_insertions.bed",
        deletions=f"{COHORT_DIR}/merged_deletions.bed",
        samples=f"{COHORT_DIR}/all_samples.txt",
    output:
        second_pass_insertion=temp(f"{DIR}/temp/{{sample}}/bam/second_pass_insertion_{{sample}}.bed"),
        second_pass_insertion_reads=temp(f"{DIR}/temp/{{sample}}/bam/second_pass_reads_insertion_{{sample}}.txt"),
        ambiguous_insertion=temp(f"{DIR}/temp/{{sample}}/bam/ambiguous_insertion_{{sample}}.bed"),
        second_pass_deletion=temp(f"{DIR}/temp/{{sample}}/bam/second_pass_deletion_{{sample}}.bed"),
        second_pass_deletion_reads=temp(f"{DIR}/temp/{{sample}}/bam/second_pass_reads_deletion_{{sample}}.txt"),
        ambiguous_deletion=temp(f"{DIR}/temp/{{sample}}/bam/ambiguous_deletion_{{sample}}.bed"),
    log:
        f"{DIR}/temp/{{sample}}/bam/tepid_refine.log"
    threads: THREADS_ALIGN
    shell:
        r"""
        set -euo pipefail
        cd "{DIR}/temp/{wildcards.sample}/bam"
        {TEPID_REFINE_CMD} \
            -n {wildcards.sample} -c "{input.bam}" -s "{input.split_bam}" \
            -t "{input.te}" -a "{input.samples}" \
            -i "{input.insertions}" -d "{input.deletions}" \
            -p {threads} > "{log}" 2>&1
        for f in "{output.second_pass_insertion}" "{output.second_pass_insertion_reads}" \
                 "{output.ambiguous_insertion}" "{output.second_pass_deletion}" \
                 "{output.second_pass_deletion_reads}" "{output.ambiguous_deletion}"; do
            test -f "$f"
        done
        """

rule build_refined_insertions_per_sample:
    input:
        original=f"{DIR}/temp/{{sample}}/bam/insertions_{{sample}}.bed",
        second_pass=f"{DIR}/temp/{{sample}}/bam/second_pass_insertion_{{sample}}.bed",
    output:
        temp(f"{DIR}/temp/{{sample}}/bam/refined_insertions_{{sample}}.bed"),
    shell:
        r"""set -euo pipefail; cat {input.original} {input.second_pass} > {output}"""

rule build_refined_deletions_per_sample:
    input:
        original=f"{DIR}/temp/{{sample}}/bam/deletions_{{sample}}.bed",
        second_pass=f"{DIR}/temp/{{sample}}/bam/second_pass_deletion_{{sample}}.bed",
    output:
        temp(f"{DIR}/temp/{{sample}}/bam/refined_deletions_{{sample}}.bed"),
    shell:
        r"""set -euo pipefail; cat {input.original} {input.second_pass} > {output}"""

rule merge_refined_insertions:
    input: expand(f"{DIR}/temp/{{sample}}/bam/refined_insertions_{{sample}}.bed", sample=SAMPLES)
    output:
        merged=f"{COHORT_DIR}/refined_insertions.bed",
        poly=f"{COHORT_DIR}/refined_insertions_poly_te.bed",
    params:
        workdir=f"{COHORT_DIR}/_merge_refined_insertions_work",
        script=os.path.join(SCRIPTS_DIR, "merge_insertions.py"),
        samples=" ".join(SAMPLES), prefix="refined_insertions",
    shell:
        r"""set -euo pipefail; wd="{params.workdir}"
        if [ -s "{output.merged}" ] && [ -s "{output.poly}" ]; then exit 0; fi
        rm -rf "$wd" && mkdir -p "$wd"; linked=0
        for sample in {params.samples}; do
            src="{DIR}/temp/${{sample}}/bam/refined_insertions_${{sample}}.bed"
            if [ -s "$src" ]; then
                mkdir -p "$wd/${{sample}}"
                ln -sf "$src" "$wd/${{sample}}/{params.prefix}_${{sample}}.bed"
                linked=$((linked+1))
            fi
        done
        mkdir -p "$(dirname {output.merged})"
        if [ "$linked" -eq 0 ]; then : > {output.merged}; : > {output.poly}
        else (cd "$wd" && python "{params.script}" -f {params.prefix})
             cp "$wd/{params.prefix}.bed" {output.merged}
             cp "$wd/{params.prefix}_poly_te.bed" {output.poly}; fi
        """

rule merge_refined_deletions:
    input: expand(f"{DIR}/temp/{{sample}}/bam/refined_deletions_{{sample}}.bed", sample=SAMPLES)
    output: f"{COHORT_DIR}/refined_deletions.bed"
    params:
        workdir=f"{COHORT_DIR}/_merge_refined_deletions_work",
        script=os.path.join(SCRIPTS_DIR, "merge_deletions.py"),
        samples=" ".join(SAMPLES), prefix="refined_deletions",
    shell:
        r"""set -euo pipefail; wd="{params.workdir}"
        if [ -s "{output}" ]; then exit 0; fi
        rm -rf "$wd" && mkdir -p "$wd"; linked=0
        for sample in {params.samples}; do
            src="{DIR}/temp/${{sample}}/bam/refined_deletions_${{sample}}.bed"
            if [ -s "$src" ]; then
                mkdir -p "$wd/${{sample}}"
                ln -sf "$src" "$wd/${{sample}}/{params.prefix}_${{sample}}.bed"
                linked=$((linked+1))
            fi
        done
        mkdir -p "$(dirname {output})"
        if [ "$linked" -eq 0 ]; then : > {output}
        else (cd "$wd" && python "{params.script}" -f {params.prefix})
             cp "$wd/{params.prefix}.bed" {output}; fi
        """

rule merge_ambiguous_insertions:
    input: expand(f"{DIR}/temp/{{sample}}/bam/ambiguous_insertion_{{sample}}.bed", sample=SAMPLES)
    output: f"{COHORT_DIR}/ambiguous_insertion.bed"
    params:
        workdir=f"{COHORT_DIR}/_merge_ambiguous_insertions_work",
        script=os.path.join(SCRIPTS_DIR, "merge_insertions.py"),
        samples=" ".join(SAMPLES), prefix="ambiguous_insertion",
    shell:
        r"""set -euo pipefail; wd="{params.workdir}"
        if [ -s "{output}" ]; then exit 0; fi
        rm -rf "$wd" && mkdir -p "$wd"; linked=0
        for sample in {params.samples}; do
            src="{DIR}/temp/${{sample}}/bam/ambiguous_insertion_${{sample}}.bed"
            if [ -s "$src" ]; then
                mkdir -p "$wd/${{sample}}"
                ln -sf "$src" "$wd/${{sample}}/{params.prefix}_${{sample}}.bed"
                linked=$((linked+1))
            fi
        done
        mkdir -p "$(dirname {output})"
        if [ "$linked" -eq 0 ]; then : > {output}
        else (cd "$wd" && python "{params.script}" -f {params.prefix})
             cp "$wd/{params.prefix}.bed" {output}; fi
        """

rule merge_ambiguous_deletions:
    input: expand(f"{DIR}/temp/{{sample}}/bam/ambiguous_deletion_{{sample}}.bed", sample=SAMPLES)
    output: f"{COHORT_DIR}/ambiguous_deletion.bed"
    params:
        workdir=f"{COHORT_DIR}/_merge_ambiguous_deletions_work",
        script=os.path.join(SCRIPTS_DIR, "merge_deletions.py"),
        samples=" ".join(SAMPLES), prefix="ambiguous_deletion",
    shell:
        r"""set -euo pipefail; wd="{params.workdir}"
        if [ -s "{output}" ]; then exit 0; fi
        rm -rf "$wd" && mkdir -p "$wd"; linked=0
        for sample in {params.samples}; do
            src="{DIR}/temp/${{sample}}/bam/ambiguous_deletion_${{sample}}.bed"
            if [ -s "$src" ]; then
                mkdir -p "$wd/${{sample}}"
                ln -sf "$src" "$wd/${{sample}}/{params.prefix}_${{sample}}.bed"
                linked=$((linked+1))
            fi
        done
        mkdir -p "$(dirname {output})"
        if [ "$linked" -eq 0 ]; then : > {output}
        else (cd "$wd" && python "{params.script}" -f {params.prefix})
             cp "$wd/{params.prefix}.bed" {output}; fi
        """

rule flip_refined_deletions:
    input:
        samples=f"{COHORT_DIR}/all_samples.txt",
        deletions=f"{COHORT_DIR}/refined_deletions.bed",
    output: f"{COHORT_DIR}/refined_flipped_deletions.bed"
    params:
        script=os.path.join(SCRIPTS_DIR, "flip_deletions.py"),
        reference=REFERENCE_SAMPLE,
    shell:
        r"""set -euo pipefail; mkdir -p "$(dirname {output})"
        python "{params.script}" -s {input.samples} -d {input.deletions} -r {params.reference} -o {output}"""

rule genotype_insertions:
    input:
        ambiguous=f"{COHORT_DIR}/ambiguous_insertion.bed",
        merged=f"{COHORT_DIR}/refined_insertions.bed",
        samples=f"{COHORT_DIR}/all_samples.txt",
    output: f"{COHORT_DIR}/genotype_insertions.tsv"
    params:
        script=os.path.join(SCRIPTS_DIR, "genotype.py"),
        reference=REFERENCE_SAMPLE,
    shell:
        r"""set -euo pipefail; mkdir -p "$(dirname {output})"
        python "{params.script}" -i -a {input.ambiguous} -m {input.merged} \
            -s {input.samples} -r {params.reference} > {output}"""

rule genotype_deletions:
    input:
        ambiguous=f"{COHORT_DIR}/ambiguous_deletion.bed",
        merged=f"{COHORT_DIR}/refined_deletions.bed",
        samples=f"{COHORT_DIR}/all_samples.txt",
    output: f"{COHORT_DIR}/genotype_deletions.tsv"
    params:
        script=os.path.join(SCRIPTS_DIR, "genotype.py"),
        reference=REFERENCE_SAMPLE,
    shell:
        r"""set -euo pipefail; mkdir -p "$(dirname {output})"
        python "{params.script}" -d -a {input.ambiguous} -m {input.merged} \
            -s {input.samples} -r {params.reference} > {output}"""
