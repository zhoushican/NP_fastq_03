# NP_fastq_03

9 样本（Control1–3、NP1–6）鼻息肉 vs 对照的单细胞 RNA-seq **隔离重分析**项目。复用 SC00 [`sc06`](file:///home/zsc/projects/sc06) 与 [`NP_fastq`](/home/zsc/projects/NP_fastq) 脚手架，**输入为已有 10x 定量矩阵**（非原始 FASTQ）。

**主线**：Track B（`epi_annotation` → `epi_integration`），逐样本上皮注释后再 Harmony 整合；下游 GRN / cNMF / DA 接 Track B 上皮对象。

**生物焦点**：上皮亚群重塑（Basal / Suprabasal / Secretory / Glandular / Ciliated 及 NP 富集状态）。

---

## 快速开始

```bash
cd /home/zsc/projects/NP_fastq_03
export PATH="$HOME/.pixi/bin:$PATH"

# 1) 验证样本表与矩阵
pixi run -C 01-scrna-qc Rscript scripts/04-np_qc_from_matrix.R --dry-run

# 2) 全样本 QC（见 README_NP_start.md 了解单样本试跑）
pixi run -C 01-scrna-qc Rscript scripts/04-np_qc_from_matrix.R
pixi run -C 01-scrna-qc Rscript scripts/05-create_filtered_seurat.R

# 3) 逐样本 auto screen → Harmony 全细胞整合
pixi run -C 02-annotation Rscript scripts/01-np_all_samples_auto_screen.R
pixi run -C 03-integration Rscript scripts/01-check-batch-effect.R
pixi run -C 03-integration Rscript scripts/03-inter-harmony.R
```

完整步骤、双轨上皮流程与命名规范见 **[workflow.md](workflow.md)**。  
AI / Codex 协作规则见 **[AGENTS.md](AGENTS.md)**。

---

## 项目结构

```text
NP_fastq/
├── metadata/samples.tsv          # 9 样本 central sample sheet
├── data/                         # 软链接（gitignore）：raw_matrix、velocyto
├── 01-scrna-qc/                  # 矩阵 QC → filtered Seurat
├── 02-annotation/                # 逐样本 auto screen + level1 手动注释
├── 03-integration/               # 全细胞整合（Harmony 主线）+ 轨 A 上皮定稿 08–11
├── epi_annotation/               # 轨 B：逐样本上皮 subset 重分析 + 注释
├── epi_integration/              # 轨 B：上皮多样本整合
├── 04-grn/                       # pySCENIC on 轨 A epi_main
├── 05-from-pathway-to-program/   # cNMF / PROGENy on 轨 A epi_main
├── 06-epithelial-da/             # 组成 / miloR / Augur-like / pseudobulk
├── results/                      # 全部分析输出（gitignore）
├── workflow.md                   # 分析流程详解
└── AGENTS.md                     # Agent 操作约定
```

软链接资源：`resources/`、`softwares/` → `sc06`。

---

## 样本

| sample_id | condition | 备注 |
|-----------|-----------|------|
| Control1–3 | Control | Control1 的 velocity 目录名为 `Control` |
| NP1–6 | NP | |

矩阵路径见 `metadata/samples.tsv`；数据挂载于 `/mnt/j/scRNA_matrix/NP_fastq/`。

---

## 分析主线（当前进度）

| 阶段 | 状态 | 关键输出 |
|------|------|----------|
| QC + filtered Seurat | ✅ | `results/qc/filtered_seurat/` |
| 逐样本 auto screen | ✅ 9/9 | `results/annotation/NP_all_samples_auto_screen/` |
| 全细胞 Harmony 整合 | ✅ | `results/integration/harmony/seurat_object.qs` |
| **轨 A** 上皮定稿 | ✅ | `results/annotation/harmony_epithelial/cluster_annotation/` |
| **轨 B** 上皮注释 + 整合 | ✅ | `results/epi_integration/NP_epithelial_integrated/harmony/` |
| GRN | ✅ 轨 A epi_main | `results/grn/np_epi_main_pyscenic/`、`results/grn/np_epi_main_*_after_pyscenic/` |
| cNMF / pathway | ✅ 轨 A epi_main | `results/epithelial_program/` |
| 组成 / miloR / Augur-like / pseudobulk | ✅ 轨 A epi_main | `results/epithelial_da/` |
| **NP_fastq_01 从头复现**（course→0725 main5）| ✅ | `results/repro_np_fastq_01/`（Harmony 20,698；miloR/Augur/pseudobulk 与 01 同向）|

### 双轨上皮（简要）

| | 轨 A `03-integration/08–11` | 轨 B `epi_annotation` → `epi_integration` |
|--|--|--|
| 起点 | Harmony **全细胞**对象 subset | 逐样本从 raw counts **重建上皮** |
| 注释 | `final_level2` + `final_level3` TSV | 每样本 `annotation.txt` → `epithelial_subtype` |
| 细胞数 | 38,217（定稿对象） | 23,906（剔除 Exclude 后整合） |
| 适用 | 批次校正后全局上皮组成 | 课程式流程、per-sample 聚类细节 |

命名映射：`epi_annotation/data/epithelial_subtype_aliases.tsv`。

---

## 环境与运行约定

- **每个编号目录是独立 Pixi workspace**；不要在项目根目录 `pixi install`。
- R 主线：Seurat 5.4 + qs；Python 整合对比：scVI / BBKNN（feature `scvi`）。
- R 脚本多在 `scripts/` 下 `setwd("scripts")`，相对路径指向 `../../results/`。
- 对象格式：`.qs` 为主；大文件与 `results/`、`data/` 不入 git。

```bash
cd 03-integration
pixi install --frozen
pixi run init          # 写 VS Code R 路径
pixi run Rscript scripts/03-inter-harmony.R
```

---

## 文档索引

| 文件 | 内容 |
|------|------|
| [README_NP_start.md](README_NP_start.md) | QC 首批命令、指标说明、默认门槛 |
| [workflow.md](workflow.md) | 全流程、脚本清单、命名、检查点 |
| [docs/analysis_version_audit.md](docs/analysis_version_audit.md) | 当前与历史分析版本的可靠性排序和使用边界 |
| [AGENTS.md](AGENTS.md) | AI Agent 边界、定稿路径、禁止操作 |
| 各模块 `README.md` | 模块级 sc06 对照与运行说明 |

---

## 下游分析入口

**轨 A 上皮定稿对象：**

```r
epi <- qs::qread("results/annotation/harmony_epithelial/cluster_annotation/np_harmony_epithelial_seurat_epithelial_keep.qs")
# epithelial_level2_final, epithelial_level3_final
```

**轨 B 上皮整合对象：**

```r
epi_b <- qs::qread("results/epi_integration/NP_epithelial_integrated/harmony/seurat_object.qs")
# epithelial_subtype
```

**NP_fastq_01 复现对象（0725 main5）：**

```r
# 复现 01：course 注释 + full/clean 双 Harmony（20,698 cells），不覆盖 Track B 定稿
bash scripts/run_repro_np_fastq_01_from_scratch.sh
epi_0725 <- qs::qread("results/repro_np_fastq_01/epi_integration/NP_epithelial_integrated/harmony/marker_naming_0725/seurat_object_0725_marker_named.qs")
# epithelial_subtype_0725
```

---

## 参考

- SC00 课程：`/home/zsc/projects/sc06`
- 0725 上皮 marker 流程：`/mnt/h/Rstudio/mydata/scRNAnp_epi/0725/step1-celltype_by_markers.R`
- Cursor skill：`ngs-master`（含 NP_fastq 项目 reference）
