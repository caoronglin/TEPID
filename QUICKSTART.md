# TEPID 快速入门 — 从零到第一个结果

## 环境准备

```bash
git clone git@github.com:caoronglin/TEPID.git
cd TEPID
mamba env create -f environment.yml
mamba run -n tepid-py314 python -m pip install -e '.[dev]' -c constraints/py314.txt
```

## Step 1: 构建索引

编辑你的 Snakemake 配置文件（例如复制并修改 `config.snakemake.example.yaml`），填入 TE 序列和基因组 FASTA 路径：

```yaml
te_fasta: data/my_te_consensus.fa
genome_fasta: data/my_genome.fa
outdir: indices
index_threads: 8
```

```bash
mamba run -n tepid-py314 snakemake indices_all \
    --configfile config.snakemake.example.yaml --cores 8
```

产出 `indices/` 下四个索引：`bt2/`、`yaha/`、`ltr_bt2/`、`bwa/`。
如果已经准备好索引，也可以直接配置路径后运行后面的 `ltr_pipeline_all`。

## Step 2: 生成 bins

```bash
# 先获得染色体长度表
samtools faidx data/my_genome.fa

# 生成 100bp bins
mamba run -n tepid-py314 snakemake make_bins \
    --configfile config.snakemake.example.yaml \
    --config genome_fai=data/my_genome.fa.fai bins_size=100 --cores 2
```

## Step 3: 准备样本列表和配置

`sv3.txt`（每行一个 SRA accession）：
```
SRR12345678
SRR12345679
SRR12345680
```

编辑 `config.snakemake.example.yaml`，填入索引路径和 TE 注释：

```yaml
samples_file: sv3.txt
bt2_index: indices/bt2/genome_idx
yaha_index: indices/yaha/genome_idx
ltr_bt2_index: indices/ltr_bt2/ltr_idx
bwa_reference: indices/bwa/genome_idx
genome_fai: data/my_genome.fa.fai
te_bed: data/my_te_annotation.bed
```

## Step 4: 运行 LTR 流水线

```bash
# 分阶段跑（推荐，支持断点续跑）
mamba run -n tepid-py314 snakemake checkpoint_download --configfile config.snakemake.example.yaml --cores 16
mamba run -n tepid-py314 snakemake checkpoint_mapping  --configfile config.snakemake.example.yaml --cores 16
mamba run -n tepid-py314 snakemake checkpoint_remap    --configfile config.snakemake.example.yaml --cores 16
mamba run -n tepid-py314 snakemake ltr_pipeline_all    --configfile config.snakemake.example.yaml --cores 16

# 或一次性全跑 LTR workflow
mamba run -n tepid-py314 snakemake ltr_pipeline_all --configfile config.snakemake.example.yaml --cores 32
```

## Step 5: 查看结果

```bash
# 每个样本的插入位点
head output/02_LTR-bed/SRR12345678-vs-LTRinsertion_unique.bed

# 最终 bin 矩阵（GWAS 输入）。文件名随 bins_size 改变：
# bins_size: 1000 时为 final_LTR_1000bp_matrix.tsv
# 默认示例 bins_size: 100 时为 final_LTR_100bp_matrix.tsv
head output/final/final_LTR_100bp_matrix.tsv

# 群体基因型矩阵（需额外跑 cohort 规则）
head output/cohort/genotype_insertions.tsv
```

## 单样本 TE 发现流程（非 LTR）

```bash
# 映射（安装后使用 tepid-map；源码树中也可用 Scripts/tepid-map）
tepid-map -x indices/bt2/genome_idx -y indices/yaha/genome_idx \
    -p 16 -s 500 -n S1 -1 S1_1.fastq.gz -2 S1_2.fastq.gz

# 单端 reads 使用 tepid-map-se（源码树中为 Scripts/tepid-map-se）

# 发现
tepid-discover -n S1 -c S1.bam -s S1.split.bam \
    -t data/te_annotation.bed --strict -p 16

# 输出
ls insertions_S1.bed deletions_S1.bed
```

## 故障排查

- `kingfisher: command not found` → `mamba install -n tepid-py314 kingfisher`
- Snakemake 中断 → 直接重跑同一条命令，自动跳过已完成步骤
- 强制重跑不完整输出 → 加 `--rerun-incomplete`
