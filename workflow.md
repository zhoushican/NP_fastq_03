# NP_fastq 分析流程

本文档描述从矩阵 QC 到上皮双轨定稿的完整 workflow，对齐 SC00 `sc06` 课程骨架并标注 NP 项目特有扩展。

---

## 总览

```mermaid
flowchart TD
  A[metadata/samples.tsv<br/>+ raw 10x matrix] --> B[01-scrna-qc<br/>QC + filtered Seurat]
  B --> C[02-annotation/01<br/>per-sample auto screen]
  C --> D[03-integration/01-07<br/>Harmony 全细胞]
  D --> E[02-annotation/02<br/>level1 手动注释 可选]
  D --> F[轨 A: 03-integration/08-11<br/>Harmony 上皮定稿]
  C --> G[轨 B: epi_annotation<br/>per-sample 上皮重分析]
  G --> H[轨 B: epi_integration<br/>上皮 Harmony 整合]
  F --> I[04-grn / 05 cNMF<br/>待接 NP]
  H --> I
```

**推荐顺序：**

```text
01-scrna-qc → 02-annotation/01 → 03-integration/01,03
              ├─ 轨 A: 08 → 09 → 10 → [编辑 final TSV] → 11
              └─ 轨 B: epi_annotation → epi_integration/01,03,08
```

---

## 0. 数据与配置

### 输入

| 类型 | 路径 |
|------|------|
| 样本表 | `metadata/samples.tsv` |
| 10x 矩阵 | `data/raw_matrix/NP_fastq/<sample_id>/` → `/mnt/j/scRNA_matrix/NP_fastq/` |
| Velocity | `data/velocyto/NP_fastq/<velocity_id>/` |
| Processed counts（轨 B） | `01-scrna-qc/data/processed/<sample_id>/counts.mtx.gz` |

**注意：** `Control1` 的 velocity 样本名为 `Control`，非 `Control1`。

### 输出约定

- 根目录：`results/`（gitignore）
- 逐样本子目录名 = `sample_id`
- Seurat 对象：`.qs`（`qs` 包），部分保留 `.rds`
- 手动注释模式：**pass1 生成 `annotation.txt` 模板 → 人工填写 → pass2 写入 metadata**

---

## 1. QC 与 filtered Seurat（01-scrna-qc）

### 脚本

| 脚本 | 用途 | NP 主线 |
|------|------|---------|
| `01-cellranger.sh` | FASTQ → Cell Ranger | 演示 |
| `02-starsolo.sh` | STARsolo + velocity | 演示 |
| `03-calculate_metrics.R` | 课程布局 QC | 演示 |
| **`04-np_qc_from_matrix.R`** | 从已有矩阵算 QC 指标 | **是** |
| **`05-create_filtered_seurat.R`** | 过滤 + 合并 9 样本 | **是** |

### 指标

`n_genes`, `n_UMIs`, `mito_frac`, `chrY_frac`, `nuclear_frac`, `ambient_frac_decontx`, `doublet_score`, `phase`, `s_score`, `g2m_score`, `hbb_score`

### 默认初筛门槛（非最终生物学阈值）

```text
min_genes = 200, min_umis = 500, max_mito = 0.25
```

### 输出

```text
results/qc/sample_qc_summary.tsv
results/qc/all_cell_qc_metadata.tsv.gz
results/qc/<sample_id>/cell_qc_metadata.tsv.gz
results/qc/filtered_seurat/np_filtered_qc_seurat.qs
```

### 检查点

```bash
pixi run -C 01-scrna-qc Rscript scripts/04-np_qc_from_matrix.R --dry-run
pixi run -C 01-scrna-qc Rscript scripts/05-create_filtered_seurat.R
```

---

## 2. 全细胞注释（02-annotation）

### 脚本

| 脚本 | 用途 |
|------|------|
| **`01-np_all_samples_auto_screen.R`** | 逐样本 auto_resolution 聚类 + `NP_known_markers.tsv` → `annotation_marker_pred` |
| `02-np_level1_manual_annotation.R` | Harmony 对象上 level1 手动注释（`annotation.txt`） |
| `03-np_merged_manual_annotation.R` | 未整合 merged 对象注释（Harmony 主线可跳过） |

### 输出

```text
results/annotation/NP_all_samples_auto_screen/<sample_id>/
  seurat_object_auto.qs
  metadata_with_marker_pred.tsv
  umap_clusters.png
```

### 检查点

- 9/9 样本均有 `seurat_object_auto.qs`
- `annotation_marker_pred` 含 Epithelial / T / Myeloid 等 broad labels

---

## 3. 全细胞整合（03-integration/01–07）

### 脚本

| # | 脚本 | 方法 |
|---|------|------|
| 01 | `01-check-batch-effect.R` | 无校正 baseline |
| 02 | `02-inter-rpca.R` | RPCA（可选对比） |
| **03** | **`03-inter-harmony.R`** | **Harmony 主线** |
| 04 | `04-save-data.R` | 导出 mtx 供 scanpy |
| 05–07 | notebooks | scVI / scANVI / BBKNN |

### 输入 / 输出

```text
输入: results/annotation/NP_all_samples_auto_screen/<sample_id>/seurat_object_auto.qs
输出: results/integration/harmony/seurat_object.qs
      results/integration/no_correction/seurat_object.qs
```

### 检查点

```bash
cd 03-integration && pixi install --frozen
pixi run Rscript scripts/01-check-batch-effect.R
pixi run Rscript scripts/03-inter-harmony.R
```

查看 `results/integration/harmony/check-batch-effect.png` 确认批次与 condition 分布。

---

## 4. 轨 A：Harmony 上皮定稿（03-integration/08–12）

从已整合全细胞对象提取上皮、subset 内重跑 Harmony，在**统一 cluster** 上定稿 level2/level3；script 12 对 `epithelial_keep` 主分析集做 QC 与 batch-check。

### 脚本链

| # | 脚本 | 产出 |
|---|------|------|
| 08 | `08-harmony_level1_and_epithelial_subset.R` | 上皮 subset + Harmony |
| 09 | `09-epithelial_cluster_annotation.R` | `proposed_level2/3` + 污染 cluster 标记 |
| 10 | `10-epithelial_review_clusters.R` | review 图 + final 模板 |
| 11 | `11-epithelial_apply_final_annotation.R` | 应用定稿 TSV；导出 `epithelial_keep` subset |
| 12 | `12-epithelial_epithelial_keep_qc_batch.R` | epi_main UMAP / QC violin / mixing 表 |

### 定稿文件

```text
results/annotation/harmony_epithelial/cluster_annotation/
  np_harmony_epithelial_cluster_annotation_final.tsv   # 人工定稿
  np_harmony_epithelial_seurat_with_final_annotation.qs
  np_harmony_epithelial_seurat_epithelial_keep.qs     # epi_main（35,728 cells）
  np_harmony_epithelial_umap_by_level2_final.png
  np_harmony_epithelial_umap_by_level3_final.png
  np_harmony_epithelial_umap_by_level2_epithelial_keep.png
  epithelial_keep_qc/                                  # script 12 输出
    umap_by_sample_id.png
    umap_by_condition.png
    umap_by_level2_split_by_sample.png
    umap_by_sample_split_by_level2.png
    violin_qc_by_sample.png
    violin_qc_by_level2.png
    mixing_by_level2_sample.tsv
    mixing_by_cluster_sample.tsv
    mixing_dominant_clusters.tsv
    qc_summary_epithelial_keep.tsv
    np_harmony_epithelial_seurat_epithelial_keep.qs
```

### epi_main（`epithelial_keep = TRUE`）

剔除 4 个 Suspect 污染 cluster（Immune/Mast/Fibroblast/Endothelial）后保留 **35,728** 个上皮细胞，供下游 DEG / 组成分析。QC 与 Harmony mixing 见 `epithelial_keep_qc/`。

### 定稿 level2（allowed）

`Basal`, `Suprabasal`, `Secretory`, `Glandular_Serous`, `Ciliated`, `Ionocyte`, `Tuft`, `Cycling`

### level3 示例

| level2 | level3 | 说明 |
|--------|--------|------|
| Suprabasal | Squamous_metaplastic | NP 富集；SERPINB4/KRT17 |
| Secretory | Club / Goblet | level2 统一 Secretory |
| Cycling | Cycling_Basal | cluster 16；MKI67+KRT5+ |
| Basal | Basal | 同名 |

### 当前定稿计数（38,217 cells）

| level2 | N |
|--------|---|
| Suprabasal | 16,139 |
| Secretory | 7,432 |
| Glandular_Serous | 5,671 |
| Basal | 4,819 |
| Ciliated | 3,522 |
| Cycling | 260 |
| Ionocyte | 250 |
| Tuft | 124 |

---

## 5. 轨 B：逐样本上皮（epi_annotation → epi_integration）

课程式流程：每样本独立 QC/聚类/注释，再整合。适合 per-sample 细节与 0725 marker 流程对齐。

### epi_annotation

| 脚本 | 用途 |
|------|------|
| `01-NP_epithelial_manual_annotation.R` | 上皮 barcode subset → 重建 Seurat → `annotation.txt` |
| `fill_epithelial_annotation_from_markers.py` | marker 启发式填充 + `MANUAL_OVERRIDES` |
| `02-NP_epithelial_auto_annotation.R` | snapseed 预测（可选） |
| `run_epithelial_batch.sh` | 9 样本 batch：pass1 → fill → pass2 |

**污染处理：** cluster 标 `Exclude`（PTPRC+ 免疫、内皮、成纤维、mast、plasma 等）→ 整合时剔除。

### epi_integration

| # | 脚本 | 用途 |
|---|------|------|
| 01 | `01-check-batch-effect.R` | merge + **剔除 Exclude/Unknown** |
| 03 | `03-inter-harmony.R` | Harmony |
| 08 | `08-map-labels-to-integrated.R` | 映射 `epithelial_subtype` |
| 04–07 | save + notebooks | 导出 / scVI / BBKNN |

### 批量运行

```bash
cd epi_annotation
bash scripts/run_epithelial_batch.sh

cd ../epi_integration
pixi install --frozen
pixi run Rscript scripts/01-check-batch-effect.R
pixi run Rscript scripts/03-inter-harmony.R
pixi run Rscript scripts/08-map-labels-to-integrated.R
```

### 输出

```text
results/epi_annotation/<sample_id>/annotation.txt
results/epi_annotation/<sample_id>/seurat_object.qs
results/epi_integration/NP_epithelial_integrated/harmony/seurat_object.qs
results/epi_integration/NP_epithelial_integrated/harmony/umap_epithelial_subtype.png
```

### 当前轨 B 整合计数（23,906 cells，Exclude 已剔除）

| epithelial_subtype | N |
|--------------------|---|
| Basal | 5,153 |
| Glandular | 4,291 |
| Secretory_Club | 3,969 |
| Squamous_metaplastic | 3,712 |
| Suprabasal | 2,443 |
| Ciliated | 1,413 |
| Goblet | 1,307 |
| Cycling_Basal | 1,045 |
| Ionocyte | 295 |
| Inflammatory_Epithelial | 265 |
| Brush_Tuft | 13 |

---

## 6. 命名体系与双轨映射

### 全细胞 Level1

`Epithelial`, `T_NK`, `B`, `Plasma`, `Myeloid`, `Mast`, `Fibroblast`, `Endothelial`, `Cycling`

### 轨 A ↔ 0725 五类核心

| 0725 | 轨 A level2 | 轨 A level3 |
|------|-------------|-------------|
| Basal | Basal | Basal |
| Suprabasal | Suprabasal | Suprabasal / Squamous_metaplastic |
| Secretory | Secretory | Club / Goblet |
| Glandular | Glandular_Serous | Glandular_Serous |
| Ciliated | Ciliated | Ciliated |
| — | Ionocyte, Tuft, Cycling | 稀有 / 增殖 |

### 轨 B → 轨 A（aliases）

文件：`epi_annotation/data/epithelial_subtype_aliases.tsv`

| epithelial_subtype（轨 B） | harmony level2 | harmony level3 |
|---------------------------|----------------|----------------|
| Secretory_Club | Secretory | Club |
| Goblet | Secretory | Goblet |
| Cycling_Basal | Cycling | Cycling_Basal |
| Squamous_metaplastic | Suprabasal | Squamous_metaplastic |
| Glandular | Glandular_Serous | Glandular_Serous |
| Brush_Tuft | Tuft | Tuft |

---

## 7. 下游模块

### 06-epithelial-da（组成 / miloR / Augur / pseudobulk）

```bash
cd 06-epithelial-da
pixi install && pixi run init
bash scripts/run_epi_da.sh
```

输出：`results/epithelial_da/{proportion,miloR,augur,pseudobulk}/`

### 04-grn（pySCENIC）

**二分组（NP vs Control）**

```text
01-metacell_epi_main.R → 02-run_pyscenic.sh → 03–06 *_epi_main.R
bash 04-grn/scripts/run_epi_main.sh
```

**三分组 ECRSwNP 聚焦（复用 regulon）**

```text
00-attach_np_endotype.R → 04a–06 *_epi_main.R（NP_EPI_MODE=ecrs）
bash 04-grn/scripts/run_epi_ecrs.sh ecrs              # ECRSwNP vs control
bash 04-grn/scripts/run_epi_ecrs.sh ecrs_vs_necrs     # ECRSwNP vs nECRSwNP
```

| 输出 | 路径 |
|------|------|
| pySCENIC | `results/grn/np_epi_main_pyscenic/` |
| 二分组下游 | `results/grn/np_epi_main_after_pyscenic/` |
| 三分组 QC | `results/grn/np_epi_main_endotype_qc/` |
| ECRSwNP vs control | `results/grn/np_epi_main_ecrs_after_pyscenic/` |

前置：轨 A 定稿 `np_harmony_epithelial_seurat_epithelial_keep.qs` + `metadata/samples.tsv` 的 `np_endotype`。

历史机制线索复验（不覆盖定稿结果）：`04-grn/scripts/07-validate_historical_klf5_hypoxia_epi_main.R`，输出到 `results/grn/np_epi_main_historical_validation/`，用于检查 `KLF5(+)` / Hypoxia / `CD44` 是否能在当前 `epi_main` 对象上复现。

### 05-from-pathway-to-program（cNMF / decoupler）

```bash
cd 05-from-pathway-to-program
bash scripts/run_np_program.sh 04    # 先跑 PROGENy（快）
bash scripts/run_np_program.sh       # 含 cNMF 全流程
```

```text
00-export → 01-cNMF → 02-interpret → 03-pathway_activity_np.R → 04-metabolism（可选）
```

输出：`results/epithelial_program/{cnmf_input,cnmf,pathway,metabolism}/`  
配置：`05-from-pathway-to-program/R/np_epi_program_config.R`

前置：轨 A 定稿 + `metadata/samples.tsv` 的 `np_endotype`。

---

## 8. 质量检查清单

### 每阶段最小验证

| 阶段 | 检查 |
|------|------|
| QC | `sample_qc_summary.tsv` 9 行；NP2 doublet/ambient 偏高已知 |
| Auto screen | 每样本 UMAP 无单一 cluster 占 >80% |
| Harmony | `check-batch-effect.png` 中 sample 与 biology 可分离 |
| 轨 A | `final_level2` 无 Unknown；cluster 16 = Cycling |
| 轨 B | `annotation.txt` 无 Unknown；PTPRC+ cluster = Exclude |
| 整合映射 | `epithelial_subtype` 非 NA 比例 = 100% |

### 已知样本注意点

- **NP2**：ambient/doublet 偏高；cluster 1 为 Glandular（PIGR+），非免疫
- **NP4**：细胞数少（~442），Exclude 比例高，建议单独复核 UMAP
- **NP6**：nuclear_frac 偏高（见 01-scrna-qc README）

---

## 10. NP_fastq_01 从头复现链（align main5 / 0725）

以 **NP_fastq_01** 为准，用课程式注释 + full/clean 双 Harmony 复现其 main5 结论。输出写入独立目录 `results/repro_np_fastq_01/`，**不覆盖 Track B 定稿**。

### 编排脚本

| 脚本 | 用途 |
|------|------|
| `scripts/run_repro_np_fastq_01_from_scratch.sh` | QC → course 注释 → epi → 整合 → 0725 → ECRS |
| `scripts/run_repro_np_fastq_01_epi_onward.sh` | 从上皮注释起续跑（course pass2 已完成时）|
| `epi_integration/scripts/bootstrap_milo_augur_deps.sh` | 补 miloR/Augur/SingleCellExperiment 依赖 |
| `epi_integration/scripts/map_trackb_vs_0725.R` | Track B ↔ 0725 逐 cluster 映射 |

### 环境变量（隔离输出）

```bash
export NP_EPI_ANN_ROOT=results/repro_np_fastq_01/epi_annotation
export NP_EPI_INT_ROOT=results/repro_np_fastq_01/epi_integration/NP_epithelial_integrated
export ECRS_INPUT_MODE=0725
```

### 与 Track B 主线的关键差异

| 环节 | Track B 主线 | 复现链（对齐 01） |
|------|--------------|-------------------|
| 全细胞注释 | auto screen | **course 手动**（`02-annotation/scripts/01-NP_manual_annotation_course.R` + `fill_annotation_from_markers.py`）→ `NP_processed_course` |
| 上皮注释 | `01-NP_epithelial_manual_annotation.R`（Exclude）| `01-NP_epithelial_manual_annotation_course.R`（Contaminant）|
| 整合 | 只 drop Exclude/Unknown | **保留 Contaminant，输出 full + clean 两对象** |
| Harmony | 单一对象 | full/clean 双 Harmony |
| 命名 | 11 细亚型 | **0725 main5**（Squamous→Suprabasal、Club+Goblet→Secretory）|
| 细胞数 | 24,104 | **20,698**（= 01）|

### 复现结果（`results/repro_np_fastq_01/.../ecrs_downstream/`）

组成分 log2FC 与 01 方向一致（5/5 中 4 同向）：Suprabasal +1.05、Glandular −2.26、Secretory +0.54、Ciliated −1.57（Basal 符号相反但幅度小）。对比表：`results/repro_np_fastq_01/repro_vs_np_fastq_01_proportion.tsv`。

| 下游 | 与 01 一致性 | 关键值 |
|------|--------------|--------|
| miloR DA | ✅ | Glandular mean_logFC −5.95（01 −6.02）、Ciliated −3.21、Suprabasal +0.18 |
| Augur AUC | ✅ | Glandular 0.96 最高（受扰动最强）|
| pseudobulk | ✅ | Secretory 1170 DEG > Suprabasal 909 > Basal 290 |

### Track B ↔ 0725 逐 cluster 映射（`mapping_trackB_vs_0725.tsv`）

| Track B 细亚型 | → 0725 main5（主）| 占比 |
|----------------|-------------------|------|
| Squamous_metaplastic | **Suprabasal** | 58% |
| Secretory_Club / Goblet | **Secretory** | 72% / 54% |
| Glandular | Glandular | 77% |
| Ciliated | Ciliated | 92% |
| Basal | Basal | 53% |

**核心洞见**：0725「Suprabasal 扩增」主体来自 **Squamous_metaplastic**（1665 cells），而非 Track B 窄定义 Suprabasal——这正是两套命名 narrative 差异的根源。

### 依赖修复说明

- `GenomeInfoDbData`（SingleCellExperiment 依赖）：bioc.org 下载超时，从 NP_fastq_01 同版本 R 4.4.3 库拷贝（对齐 01 的西湖镜像思路）。
- `03_Augur.R` bug：`rf_params` 缺 `importance="accuracy"` 导致 "argument is of length zero"，已补全并改用 matrix 接口规避 Seurat5 Assay5 不兼容。

---

## 9. sc06 路径对照

| sc06 | NP_fastq |
|------|----------|
| `01-scrna-qc/` | `01-scrna-qc/`（NP 用 04/05 替代 01–03） |
| `02-annotation/` | `02-annotation/` + `epi_annotation/` |
| `03-integration/` | `03-integration/` + `epi_integration/` |
| `04-grn/` | `04-grn/` |
| `06-epithelial-da/` | `06-epithelial-da/` |
| `05-from-pathway-to-program/` | `05-from-pathway-to-program/` |
| `../data/HS_PBMC_processed/` | `results/annotation/NP_all_samples_auto_screen/` |
| `../data/HS_PBMC_integrated/` | `results/integration/` |
