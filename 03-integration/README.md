# 03-integration

多样本单细胞整合模块。结构对齐 [`sc06/03-integration`](file:///home/zsc/projects/sc06/03-integration)。

## 环境

```bash
cd 03-integration
pixi install --all
pixi run init
```

## sc06 脚本对照（01–07 课程核心段）

| sc06 | NP_fastq | 用途 |
|------|----------|------|
| `01-check-batch-effect.R` | `01-check-batch-effect.R` | 无校正 baseline |
| `02-inter-rpca.R` | `02-inter-rpca.R` | RPCA 整合 |
| `03-inter-harmony.R` | `03-inter-harmony.R` | **Harmony 主线** |
| `04-save-data.R` | `04-save-data.R` | 导出 mtx 供 scVI/scanpy |
| `05-inter-scvi.ipynb` | `05-inter-scvi.ipynb` | scVI |
| `06-inter-scanvi.ipynb` | `06-inter-scanvi.ipynb` | scANVI |
| `07-inter-bbknn.ipynb` | `07-inter-bbknn.ipynb` | BBKNN |

## NP 扩展段（08–12，Harmony-first 上皮定稿轨）

| 脚本 | 用途 |
|------|------|
| `08-harmony_level1_and_epithelial_subset.R` | 全细胞 level1 seed + 上皮 subset 重整合 |
| `09-epithelial_cluster_annotation.R` | 上皮 cluster proposed 注释 + 污染 cluster 标记 |
| `10-epithelial_review_clusters.R` | 疑难 cluster review 图 |
| `11-epithelial_apply_final_annotation.R` | 应用 final annotation 定稿；导出 `epithelial_keep` subset |
| `12-epithelial_epithelial_keep_qc_batch.R` | epi_main QC violin、batch mixing UMAP 与汇总表 |

## 双轨上皮分析对照

| 维度 | 轨 A：本模块 08–12 | 轨 B：`epi_annotation` → `epi_integration` |
|------|-------------------|-------------------------------------------|
| 起点 | 已整合 Harmony 全对象 | 逐样本上皮重分析对象 |
| 整合 | 上皮 subset 内重跑 Harmony | 上皮对象 01–07 整合 |
| 注释 | cluster → final_level2 TSV | `annotation.txt` 手动 + auto pred |
| 当前进度 | **已定稿** | **已定稿**（23,906 cells；Exclude 已剔除） |
| 适用 | 批次校正后全局上皮组成 | 课程式、可对比 scVI/BBKNN |

Marker 命名映射见 `epi_annotation/data/epithelial_subtype_aliases.tsv`。

## 运行

### 课程主线（01–07）

```bash
cd 03-integration

# 前置：02-annotation/01 已完成
pixi run Rscript scripts/01-check-batch-effect.R
pixi run Rscript scripts/03-inter-harmony.R

# 可选对比方法
pixi run Rscript scripts/02-inter-rpca.R
pixi run Rscript scripts/04-save-data.R
pixi run -e scvi jupyter notebook scripts/05-inter-scvi.ipynb
```

输出：`results/integration/{no_correction,harmony,rpca,scvi,scanvi,bbknn,data}/`

### NP 上皮定稿轨（08–12）

```bash
# 前置：harmony/seurat_object.qs
pixi run Rscript scripts/08-harmony_level1_and_epithelial_subset.R
pixi run Rscript scripts/09-epithelial_cluster_annotation.R
pixi run Rscript scripts/10-epithelial_review_clusters.R
# 编辑 cluster_annotation/np_harmony_epithelial_cluster_annotation_final.tsv
pixi run Rscript scripts/11-epithelial_apply_final_annotation.R
pixi run Rscript scripts/12-epithelial_epithelial_keep_qc_batch.R
```

输出：

- `results/annotation/harmony_level1/`
- `results/annotation/harmony_epithelial/cluster_annotation/` — 定稿对象、`epithelial_keep` subset（35,728 cells）
- `results/annotation/harmony_epithelial/cluster_annotation/epithelial_keep_qc/` — UMAP mixing、QC violin、mixing/qc TSV

## 路径映射（sc06 → NP）

| sc06 | NP |
|------|-----|
| `../data/HS_PBMC_processed/` | `../../results/annotation/NP_all_samples_auto_screen/` |
| `../data/HS_PBMC_integrated/` | `../../results/integration/` |
