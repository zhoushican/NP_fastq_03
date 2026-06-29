## 构建环境

```bash
pixi install --all
pixi run init
```

## pySCENIC workflow

### Step1: Make metacell
> 将相似细胞聚合为 metacell，降低输入矩阵规模，从而加速 pySCENIC 的 GRN 推断。

```bash
pixi run Rscript 01-metacell.R
```

输入文件：
- `data/ifnb_pbmc/counts.mtx.gz`：原始 count 矩阵。
- `data/ifnb_pbmc/genes.tsv.gz`：基因名。
- `data/ifnb_pbmc/barcodes.tsv.gz`：细胞 barcode。
- `data/ifnb_pbmc/metadata.tsv.gz`：细胞注释信息，包含 UMAP 坐标和分组信息。

输出文件：
- `data/ifnb_pbmc_pyscenic/seurat_object.qs`：由原始矩阵和 metadata 构建的 Seurat 对象，后续用于计算 regulon 活性分数。
- `data/ifnb_pbmc_pyscenic/metacell_violin_bar.png`：不同聚类分辨率下 metacell 大小和数量的可视化，用于选择合适分辨率。
- `data/ifnb_pbmc_pyscenic/metacell_umap_by_resolution.png`：不同分辨率的 metacell 在 UMAP 上的分布。
- `data/ifnb_pbmc_pyscenic/metacell_purity.png`：metacell 按 celltype/group 的纯度评估。
- `data/ifnb_pbmc_pyscenic/metacell_counts.csv`：pySCENIC 的表达矩阵输入；行为 metacell，列为基因，并已过滤低表达基因和不在 cisTarget 数据库中的基因。

### Step2: Run pySCENIC pipeline

```bash
cd scripts
bash 02-run_pyscenic.sh
```

该脚本包含三步：
- `arboreto_with_multiprocessing.py`：使用 GRNBoost2 从 `metacell_counts.csv` 推断 TF-target 候选调控网络。
- `pyscenic ctx`：结合 cisTarget motif 数据库对候选网络进行 motif 富集过滤，得到 regulon。
- `03-regulon_activity_score.R`：使用 AUCell 在单细胞层面计算 regulon 活性分数。

主要输入文件：
- `data/ifnb_pbmc_pyscenic/metacell_counts.csv`：Step1 生成的 metacell 表达矩阵。
- `data/ifnb_pbmc_pyscenic/seurat_object.qs`：Step1 保存的 Seurat 对象。
- `data/cistarget/hsa_hgnc_tfs.motifs-v10.txt`：人类转录因子列表。
- `data/cistarget/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl`：motif 注释表。
- `data/cistarget/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather`：500 bp promoter 区域的 cisTarget ranking 数据库。
- `data/cistarget/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather`：10 kb 上下游区域的 cisTarget ranking 数据库。

输出文件：
- `data/ifnb_pbmc_pyscenic/01-step1_adj.tsv`：GRNBoost2 推断得到的 TF-target 邻接表，包含候选调控边及其权重。
- `data/ifnb_pbmc_pyscenic/01-step2_reg.tsv`：`pyscenic ctx` 输出的 regulon 中间结果，记录 motif 支持的 TF-target 模块。
- `data/ifnb_pbmc_pyscenic/02-step2_regulons.gmt`：regulon 的 GMT 格式文件，便于其他基因集分析工具读取。
- `data/ifnb_pbmc_pyscenic/02-step2_regulons.txt`：regulon 的文本格式文件，包含 `regulon`、`motif`、`target` 三列，供后续 R 脚本解析。
- `data/ifnb_pbmc_pyscenic/regulon_list.rds`：R list 形式的 regulon 基因集对象。
- `data/ifnb_pbmc_pyscenic/regulon_activity_score.qs`：AUCell 计算得到的 regulon 活性分数矩阵，行为细胞、列为 regulon，可用于后续聚类、可视化和分组比较。

## After pySCENIC

问题1. 几百个regulons，我应该如何归纳，认识数据中潜在的“结构”？

### Step3: Unsupervised regulon clustering

#### Step3.1 基于regulon活性分数矩阵进行层次聚类
> 基于 regulon 活性分数矩阵，先计算 regulon 之间的 Pearson 相关性，再转换为 Connection Specificity Index (CSI)，最后对 regulon 进行无监督层次聚类，用于归纳具有相似活性模式的 regulon 模块。

```bash
pixi run Rscript scripts/03-unsupervised_partI.R
```

该脚本包含四个主要部分：
- 计算 regulon 活性分数矩阵列间的 Pearson 相关性，并绘制相关性热图。
- 将相关性矩阵转换为 CSI 矩阵，用于突出 regulon 之间更特异的连接关系。
- 使用 `1 - CSI` 作为距离，比较多种层次聚类方法，包括 `ward.D2`、`single`、`complete`、`average`、`mcquitty`、`median` 和 `centroid`。
- 选定聚类方法和聚类数量后，按照 cluster size 和 cluster 内平均 CSI 过滤 regulon cluster，并在 UMAP 上展示每个通过过滤的 regulon 模块平均活性。

主要输入文件：
- `data/ifnb_pbmc_pyscenic/regulon_activity_score.qs`：Step2 生成的 regulon 活性分数矩阵，行为细胞、列为 regulon。
- `data/ifnb_pbmc_pyscenic/seurat_object.qs`：Step1 保存的 Seurat 对象，用于读取 UMAP 坐标和 `group` 分组信息。

关键参数：
- `h_method = "complete"`：最终用于确定 regulon cluster 的层次聚类方法。
- `K = 40`：将层次聚类树切分为 40 个 regulon cluster。
- `min_cluster_size = 5`：保留至少包含 5 个 regulon 的 cluster。
- `min_cluster_avg_csi = 0.75`：保留 cluster 内平均 CSI 不低于 0.75 的 cluster。
- `is_label_clusters = TRUE`：在最终 CSI 热图中标记通过过滤的 cluster 名称。

输出目录：
- `data/ifnb_pbmc_after_pyscenic/unsupervised/`

输出文件：
- `pcc_mat.png`：regulon Pearson 相关性矩阵热图。
- `pcc_mat_ward.D2_dend.png`：使用 `1 - PCC` 距离和 `ward.D2` 聚类后的相关性热图。
- `csi_mat.png`：regulon CSI 矩阵热图。
- `csi_mat_<method>_dend.png`：不同层次聚类方法下的 CSI 热图，用于比较聚类效果。
- `csi_complete_40_clusters.tsv`：最终 regulon 聚类结果表，包含 regulon、cluster 编号、cluster size、cluster 内平均 CSI 以及是否通过过滤。
- `csi_mat_complete_40_dend.png`：最终选定参数下的 CSI 聚类热图，并用黄色方框标出通过过滤的 regulon cluster。
- `regulon_mean_activity_by_clusters.png`：通过过滤的 regulon cluster 在单细胞 UMAP 上的平均活性分布，并按 `group` 分面展示。

#### Step3.2 基于调控图进行图聚类

```bash
pixi run Rscript scripts/03-unsupervised_partII.R
```

## NP epi_main workflow（harmony epithelial_keep）

基于轨 A 定稿对象 `np_harmony_epithelial_seurat_epithelial_keep.qs`（35,728 cells）的 pySCENIC 流程。配置见 `R/np_epi_main_config.R`。

### 前置

```text
results/annotation/harmony_epithelial/cluster_annotation/np_harmony_epithelial_seurat_epithelial_keep.qs
04-grn/data/cistarget/          # cisTarget hg38 v10（可 symlink 自 sc06）
04-grn/data/resource/             # Hallmark GMT、GENCODE GTF
```

### 运行

```bash
cd 04-grn
pixi install --all

# 全流程
bash scripts/run_epi_main.sh

# 或分步
bash scripts/run_epi_main.sh 01    # metacell
bash scripts/run_epi_main.sh 02    # GRNBoost2 + ctx + AUCell
bash scripts/run_epi_main.sh 04b   # Suprabasal NP vs Control GSEA
```

### 输出

```text
results/grn/np_epi_main_pyscenic/
  seurat_object.qs
  metacell_counts.csv
  regulon_activity_score.qs
results/grn/np_epi_main_after_pyscenic/
  3.1-unsupervised_partI/
  4.1-hypothesis_driven_partI/
  4.2-hypothesis_driven_partII/    # focus: Suprabasal NP vs Control
  ...
```

### 脚本对照

| sc06 课程 | NP epi_main |
|-----------|-------------|
| `01-metacell.R` | `01-metacell_epi_main.R` |
| `run_all.sh` | `run_epi_main.sh` |
| `03–06 *.R` | `*_epi_main.R` |

对比组：`condition`（NP vs Control）；细胞类型列：`epithelial_level2_final`；默认深度分析类型：`Suprabasal`。

### ECRSwNP 三分组下游（复用 regulon，不重跑 pySCENIC）

`metadata/samples.tsv` 含 `np_endotype` 列：`control` / `nECRSwNP` / `ECRSwNP`。  
脚本 `00-attach_np_endotype.R` 将分组写入 epi_main 对象；下游通过 `NP_EPI_MODE` 切换对比。

```bash
cd 04-grn

# ECRSwNP vs control（默认，重点分析 ECRSwNP 上皮）
bash scripts/run_epi_ecrs.sh ecrs

# ECRSwNP vs nECRSwNP
bash scripts/run_epi_ecrs.sh ecrs_vs_necrs

# 单步，例如只跑 GSEA
bash scripts/run_epi_ecrs.sh ecrs 04b
```

输出：

```text
results/grn/np_epi_main_endotype_qc/           # 三分组成分 QC
results/grn/np_epi_main_ecrs_after_pyscenic/ # ECRSwNP vs control
results/grn/np_epi_main_ecrs_vs_necrs_after_pyscenic/
```

ECRS 模式从干净的 `epi_main qs` 加载 Seurat（含 `np_endotype`）；regulon 活性仍读 `np_epi_main_pyscenic/regulon_activity_score.qs`。  
Suprabasal GSEA 若无上调通路，自动 fallback 至 `Epithelial_mesenchymal_transition`（见 `select_focal_pathway()`）。
