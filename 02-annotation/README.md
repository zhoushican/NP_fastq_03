# 02-annotation

NP_fastq 项目的细胞类型注释模块。结构对齐 [`sc06/02-annotation`](file:///home/zsc/projects/sc06/02-annotation)。

## 环境

```bash
cd 02-annotation
pixi install
pixi run init
```

## sc06 脚本对照

| sc06 | NP_fastq | 用途 |
|------|----------|------|
| `05-HS_PBMC_auto_run.R` | `01-np_all_samples_auto_screen.R` | **整合前主线**：逐样本 auto_resolution + marker 自动注释 |
| `01-HS_BM_manual_annotation.R` | `02-np_level1_manual_annotation.R` | 整合后手动注释（`annotation.txt`） |
| — | `03-np_merged_manual_annotation.R` | 可选：整合前 merged 对象手动注释 |

## NP 分析主线

```text
01-scrna-qc (QC + filtered Seurat)
    ↓
01-np_all_samples_auto_screen.R     逐样本 marker 自动注释
    ↓
03-integration (Harmony 整合)
    ↓
03-integration/08–11（上皮 Harmony 定稿轨，见 03-integration/README）
```

## 脚本说明

| 脚本 | 用途 | 输入 | 输出 |
|------|------|------|------|
| `01-np_all_samples_auto_screen.R` | **逐样本自动注释**（整合前必需） | raw matrix + QC metadata | `results/annotation/NP_all_samples_auto_screen/` |
| `02-np_level1_manual_annotation.R` | Harmony 对象 level1 手动注释 | `results/integration/harmony/seurat_object.qs` | `results/annotation/level1/annotation.txt` |
| `03-np_merged_manual_annotation.R` | 整合前 merged 手动注释（可选） | `results/qc/filtered_seurat/np_filtered_qc_seurat.rds` | `results/annotation/NP_processed/` |

### 01-np_all_samples_auto_screen.R

≈ sc06 `05-HS_PBMC_auto_run.R`。对每个样本读取 HQ 细胞、auto_resolution 聚类、用 `NP_known_markers.tsv` 预测 `annotation_marker_pred`。

```bash
cd 02-annotation
pixi run Rscript scripts/01-np_all_samples_auto_screen.R
pixi run Rscript scripts/01-np_all_samples_auto_screen.R Control1,Control2
```

输出含：`seurat_object_auto.qs`、`metadata.tsv`、`auto_resolution_score.png`、`umap_annotation_marker_pred.png`

### 02-np_level1_manual_annotation.R

课程式流程：生成 dotplot → 填写 `annotation.txt` → 重跑写入注释。

```bash
cd 02-annotation
pixi run Rscript scripts/02-np_level1_manual_annotation.R
# 或指定输入
pixi run Rscript scripts/02-np_level1_manual_annotation.R --input-rds ../../results/integration/harmony/seurat_object.qs
```

### 03-np_merged_manual_annotation.R

在 **未整合** 的 merged QC 对象上探索 cluster 并手动注释。Harmony 主线通常可跳过。

## 辅助代码

| 文件 | 用途 |
|------|------|
| `R/auto_resolution.R` | bootstrap ARI 自动选分辨率（来自 sc06） |
| `R/snapseed_annotate.R` | marker AUC + 表达联合自动注释 |
| `R/h_dotplot.R` | 按 cluster 排序的 dotplot |
| `data/NP_known_markers.tsv` | NP 项目 marker 基因表 |

## 下游

- 全细胞整合：`03-integration/01–07`
- 上皮双轨：见 `epi_annotation/`、`epi_integration/` 与 `03-integration/08–11`
