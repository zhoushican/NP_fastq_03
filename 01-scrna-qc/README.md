# 01-scrna-qc

单细胞 RNA-seq 上游定量与 QC 模块，基于 SC00 课程 `sc06/01-scrna-qc` 脚手架，并扩展了 **NP_fastq** 项目的批量矩阵 QC 与 Seurat 过滤流程。

本仓库 GitHub 地址：<https://github.com/zhoushican/01-scrna-qc>，是 **NP_fastq** 分析链路的第一步，后续模块为 `02-annotation` → `03-integration` → `04-grn` → `05-from-pathway-to-program`。

## 项目背景

**NP_fastq** 当前使用的是**已定量**的 10x 风格矩阵，而非原始 FASTQ：

| 数据类型 | 本地路径 | 说明 |
|----------|----------|------|
| 基因表达矩阵 | `../data/raw_matrix/NP_fastq/` | 软链接至 `/mnt/j/scRNA_matrix/NP_fastq` |
| Velocity 矩阵 | `../data/velocyto/NP_fastq/` | 软链接至 `/mnt/j/scRNA_Velocyto/NP_fastq` |
| 样本表 | `../metadata/samples.tsv` | 9 个样本的路径与分组信息 |

**9 个样本：**

| sample_id | condition | replicate |
|-----------|-----------|-----------|
| Control1–Control3 | Control | 1–3 |
| NP1–NP6 | NP | 1–6 |

注意：`Control1` 的表达矩阵目录名为 `Control1`，但 velocity 目录对应样本名为 `Control`（已在 `samples.tsv` 中记录）。

## 两条工作流

### A. NP 项目主流程（从已有矩阵开始）

适用于当前 NP_fastq 数据，**不需要**重新跑 Cell Ranger / STARsolo：

```text
04-np_qc_from_matrix.R  →  05-create_filtered_seurat.R  →  02-annotation
         ↓                            ↓
   results/qc/              results/qc/filtered_seurat/
```

### B. 课程演示流程（从 FASTQ 开始）

适用于 SC00 课程原始示例数据（`HS_BM_P1_cells_1/2`），需自行准备 FASTQ 与参考基因组：

```text
01-cellranger.sh  →  02-starsolo.sh  →  03-calculate_metrics.R
         ↓                  ↓                    ↓
  data/cellranger/    data/starsolo/      data/processed/
```

## 环境准备

依赖由 [pixi](https://pixi.sh) 管理（R 4.4 + Seurat 5.4 + celda 等）。

```bash
cd 01-scrna-qc
pixi install
pixi run init          # 写入 .vscode/settings.json，指向项目内 R
```

可选：单独安装 STAR 环境（仅 `02-starsolo.sh` 需要）：

```bash
pixi install -e star
```

Cell Ranger 不在 pixi 中，需自行安装并加入 `PATH`（见下方脚本 01）。

## 目录结构

```text
NP_fastq/
├── metadata/
│   └── samples.tsv              # 9 个样本的 matrix_dir / velocity_dir
├── data/
│   ├── raw_matrix/NP_fastq/     # 表达矩阵（软链接）
│   └── velocyto/NP_fastq/       # spliced/unspliced 矩阵（软链接）
├── results/
│   └── qc/                      # 04/05 脚本的输出目录
└── 01-scrna-qc/                 # 本仓库
    ├── pixi.toml / pixi.lock
    ├── data/chrY_genes.txt      # chrY_frac 计算用参考基因
    ├── R/doubletFinder.R        # doublet 检测辅助函数
    └── scripts/
        ├── 01-cellranger.sh
        ├── 02-starsolo.sh
        ├── 03-calculate_metrics.R
        ├── 04-np_qc_from_matrix.R
        └── 05-create_filtered_seurat.R
```

## 快速开始（NP 项目）

所有命令从 **NP_fastq 根目录**运行：

```bash
cd /home/zsc/projects/NP_fastq
export PATH="$HOME/.pixi/bin:$PATH"
```

### 1. 校验输入

检查矩阵维度、barcode 数量是否与 velocity 矩阵一致：

```bash
pixi run -C 01-scrna-qc Rscript scripts/04-np_qc_from_matrix.R --dry-run
```

### 2. 单样本试跑

建议先用一个样本确认耗时与输出格式：

```bash
pixi run -C 01-scrna-qc Rscript scripts/04-np_qc_from_matrix.R --sample Control1
```

### 3. 全部样本 QC

```bash
pixi run -C 01-scrna-qc Rscript scripts/04-np_qc_from_matrix.R
```

快速模式（跳过 decontX、doublet、细胞周期，适合先看基础指标）：

```bash
pixi run -C 01-scrna-qc Rscript scripts/04-np_qc_from_matrix.R --skip-advanced-qc
```

### 4. 过滤并构建 Seurat 对象

基于 QC 结果过滤细胞，合并样本，做标准降维聚类：

```bash
# 先看过滤后各样本保留细胞数
pixi run -C 01-scrna-qc Rscript scripts/05-create_filtered_seurat.R --dry-run

# 正式运行
pixi run -C 01-scrna-qc Rscript scripts/05-create_filtered_seurat.R
```

## 脚本说明

| 脚本 | 用途 | 运行位置 |
|------|------|----------|
| `01-cellranger.sh` | Cell Ranger 定量 | `scripts/` 目录 |
| `02-starsolo.sh` | STARsolo 定量 + Velocyto | `scripts/` 目录 |
| `03-calculate_metrics.R` | 单样本 QC（课程示例） | 项目根或 `01-scrna-qc/` |
| `04-np_qc_from_matrix.R` | **批量矩阵 QC（NP 主脚本）** | NP_fastq 根目录 |
| `05-create_filtered_seurat.R` | **过滤 + 合并 + Seurat 对象** | NP_fastq 根目录 |

### 04-np_qc_from_matrix.R

自动向上查找含 `metadata/samples.tsv` 的项目根目录。

**计算的 QC 指标：**

- 基础：`n_genes`、`n_UMIs`、`mito_frac`、`chrY_frac`、`hbb_score`
- Velocity：`nuclear_frac`（unspliced / (spliced + unspliced)）
- 高级（HQ 细胞，`n_genes >= 500`）：`ambient_frac_decontx`、`doublet_score`、细胞周期（`phase`、`s_score`、`g2m_score`）
- 门槛标记：`initial_qc_pass`（默认 `n_genes >= 200`、`n_UMIs >= 500`、`mito_frac <= 0.25`）

**常用参数：**

```bash
--sample Control1,NP1       # 指定样本（逗号分隔）
--dry-run                   # 只校验输入，不计算
--combine-only              # 跳过单样本计算，只合并已有 per-sample 输出
--skip-advanced-qc          # 跳过 decontX / doublet / 细胞周期
--min-genes 200             # initial_qc_pass 阈值
--min-umis 500
--max-mito 0.25
--hq-min-genes 500          # 高级 QC 的 HQ 门槛
--project-root /path/to/NP_fastq
--outdir results/qc
```

**输出：**

```text
results/qc/
├── input_validation.tsv
├── sample_qc_summary.tsv
├── all_cell_qc_metadata.tsv.gz
├── qc_nUMI_nGene_by_sample.png
├── qc_mito_by_sample.png
└── <sample_id>/cell_qc_metadata.tsv.gz
```

使用 `--sample` 时，汇总文件名会带样本后缀（如 `sample_qc_summary_Control1.tsv`），避免覆盖全量运行结果。

### 05-create_filtered_seurat.R

读取 `04` 产出的 `all_cell_qc_metadata.tsv.gz`，按 QC 门槛过滤细胞，合并多样本矩阵，构建 Seurat 对象并做 PCA / UMAP / 聚类。

**默认过滤逻辑：**

- `initial_qc_pass == TRUE`
- `is_HQ == TRUE`（`n_genes >= 500`）
- `mito_frac <= 0.25`
- 可选：`ambient_frac_decontx`、`doublet_score` 上限

**常用参数：**

```bash
--dry-run                   # 只输出 filter_summary，不建对象
--sample NP1,NP2            # 指定样本
--max-mito 0.25
--max-ambient 0.1           # 限制 ambient 污染
--max-doublet 0.08          # 限制 doublet 分数
--keep-non-hq                # 保留非 HQ 细胞
--min-cells-per-gene 3      # 基因过滤
--prefix np_filtered_qc     # 输出文件前缀
--nfeatures 3000 --npcs 30 --resolution 0.5
```

**输出：**

```text
results/qc/filtered_seurat/
├── np_filtered_qc_seurat.rds
├── np_filtered_qc_cell_metadata.tsv.gz
├── np_filtered_qc_filter_summary.tsv
├── np_filtered_qc_object_summary.tsv
├── np_filtered_qc_umap_by_sample.png
├── np_filtered_qc_umap_by_condition.png
├── np_filtered_qc_umap_by_cluster.png
├── np_filtered_qc_umap_qc_metrics.png
└── np_filtered_qc_pca_elbow.png
```

## 课程演示流程（FASTQ → 矩阵 → QC）

### Cell Ranger

```bash
cd scripts
export PATH=/path/to/cellranger-10.0.0/bin:$PATH
bash 01-cellranger.sh
```

运行前修改脚本中的样本名、FASTQ 路径、参考基因组（默认 `../../resources/refdata-gex-GRCh38-2024-A/`）。

### STARsolo

```bash
cd scripts
bash 02-starsolo.sh
```

- 默认 10x 3' v2 barcode 配置
- WSL 环境使用 `--outTmpDir ~/solotmp` 避免临时目录问题
- 首次使用需按脚本顶部注释构建 STAR 索引

### 单样本 QC（课程版）

```bash
pixi run Rscript scripts/03-calculate_metrics.R
```

需先完成 Cell Ranger 与 STARsolo，并将 `sample_id` 改为目标样本。输出至 `data/processed/<sample_id>/`。

## 注意事项

1. **默认 QC 阈值仅供初筛**，不代表最终生物学过滤标准；请结合 `sample_qc_summary.tsv` 和 UMAP 图调整。
2. **04/05 依赖父目录 `metadata/samples.tsv`**，单独 clone 本仓库时需自行准备样本表，或通过 `--project-root` / `--sample-sheet` 指定路径。
3. **大体积数据不入库**：矩阵通过软链接引用，`data/` 下除 `chrY_genes.txt` 外均不纳入 git。
4. **已知样本差异**：NP2 ambient/doublet 偏高，NP4/NP6 nuclear_frac 偏高，过滤时可考虑 `--max-ambient` / `--max-doublet` 等参数。

## 下游模块

QC 与 Seurat 对象构建完成后，进入：

- `02-annotation`：细胞类型注释
- `03-integration`：多样本整合
- `04-grn` / `05-from-pathway-to-program`：需在注释/整合明确细胞类型与对比组后再进行
