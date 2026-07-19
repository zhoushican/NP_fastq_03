# AGENTS.md

本文件为在 `/home/zsc/projects/NP_fastq_03` 中工作的 AI Agent（Cursor / Codex 等）提供操作约定。

**本项目主线为 Track B**（逐样本上皮 → `epi_integration`），不覆盖 `NP_fastq` / `NP_fastq_01` / `NP_fastq_02` 的 `results/`。

---

## 项目意图

课程式、可复现的 **NP vs Control 鼻息肉 scRNA-seq** 分析。结构对齐 SC00 `sc06`：

```text
01-scrna-qc → 02-annotation → 03-integration
                    ↓
         轨 A: 03-integration/08–11（Harmony 上皮定稿）
         轨 B: epi_annotation → epi_integration（逐样本上皮）
                    ↓
         04-grn / 05-from-pathway-to-program / 06-epithelial-da
```

**生物焦点**：上皮亚群重塑。全细胞 atlas 是上皮 subtype / program / GRN 分析的基础，不要在没有用户需求时扩展到完整 immune/stromal 子项目。

---

## 当前分析状态（2025-06）

| 阶段 | 状态 |
|------|------|
| QC + filtered Seurat | ✅ 完成 |
| 逐样本 auto screen | ✅ 9/9 |
| 全细胞 Harmony | ✅ `results/integration/harmony/seurat_object.qs` |
| **轨 A** 上皮定稿 | ✅ level2 Secretory + level3 Club/Goblet；Cycling cluster 16 |
| **轨 B** 上皮注释 + Harmony | ✅ 23,906 cells；Unknown=0；Exclude 已剔除 |
| 04-grn | Track B 上皮 pySCENIC + 二分组/三分组下游 |
| 05-from-pathway-to-program | Track B 上皮 cNMF + PROGENy |
| 06-epithelial-da | ✅ 组成 / miloR / Augur-like / pseudobulk |
| **NP_fastq_01 从头复现** | ✅ course→0725 main5；miloR/Augur/pseudobulk 与 01 同向 |

### 定稿对象路径（优先使用）

**轨 A（批次校正后统一 cluster）：**

```text
results/annotation/harmony_epithelial/cluster_annotation/np_harmony_epithelial_seurat_with_final_annotation.qs
results/annotation/harmony_epithelial/cluster_annotation/np_harmony_epithelial_seurat_epithelial_keep.qs
results/annotation/harmony_epithelial/cluster_annotation/np_harmony_epithelial_cluster_annotation_final.tsv
```

Metadata 列：`epithelial_level2_final`, `epithelial_level3_final`

下游 GRN / cNMF / DA 优先使用 `np_harmony_epithelial_seurat_epithelial_keep.qs`（35,728 epithelial_keep cells），不要用含 Suspect 污染 cluster 的对象直接做机制分析。

**轨 B（逐样本注释映射）：**

```text
results/epi_integration/NP_epithelial_integrated/harmony/seurat_object.qs
```

Metadata 列：`epithelial_subtype`

**NP_fastq_01 复现（0725 main5，独立目录，勿覆盖以上定稿）：**

```text
results/repro_np_fastq_01/epi_integration/NP_epithelial_integrated/harmony/marker_naming_0725/seurat_object_0725_marker_named.qs
results/repro_np_fastq_01/.../ecrs_downstream/{proportion,miloR_DA_results,Augur_results,pseudo_bulk_by_celltype}/
results/repro_np_fastq_01/repro_vs_np_fastq_01_proportion.tsv
results/repro_np_fastq_01/mapping_trackB_vs_0725.tsv
```

Metadata 列：`epithelial_subtype_0725`（Squamous→Suprabasal、Club+Goblet→Secretory）。
编排：`scripts/run_repro_np_fastq_01_from_scratch.sh`；依赖修复：`epi_integration/scripts/bootstrap_milo_augur_deps.sh`。
环境变量：`NP_EPI_ANN_ROOT` / `NP_EPI_INT_ROOT` / `ECRS_INPUT_MODE=0725`。

---

## 禁止操作

1. **不要**删除或覆盖 `results/` 中已有定稿，除非用户明确要求；修订结果写入新子目录或带版本后缀的文件名。
2. **不要**在项目根目录运行 `pixi install`（各模块独立 workspace）。
3. **不要**假设输入是 FASTQ；本项目从 **已有 10x 矩阵** 开始。
4. **不要**在未确认时 `git commit` / `git push`（用户规则：仅在被要求时提交）。
5. **不要**编辑 `.cursor/plans/` 下的计划文件。
6. **不要**把 PTPRC+ / 内皮 / 成纤维 cluster 强行标为上皮 subtype；轨 B 用 `Exclude` 并在整合时剔除。

---

## 环境规则

```bash
export PATH="$HOME/.pixi/bin:$PATH"
cd /home/zsc/projects/NP_fastq_03/<module>
pixi install --frozen
pixi run init                    # 写 VS Code R 路径（首次）
pixi run Rscript scripts/....R
```

| 模块 | 用途 |
|------|------|
| `01-scrna-qc` | QC、filtered Seurat |
| `02-annotation` | 全细胞 auto screen、level1 |
| `03-integration` | 全细胞整合 + **轨 A** 08–11 |
| `epi_annotation` | **轨 B** 逐样本上皮 |
| `epi_integration` | **轨 B** 上皮整合 |
| `04-grn` | pySCENIC |
| `05-from-pathway-to-program` | cNMF / pathway |
| `06-epithelial-da` | epithelial composition / miloR / Augur-like / pseudobulk |

Python 整合 notebooks：`03-integration` / `epi_integration` 的 feature `scvi`。

---

## 数据规则

```text
metadata/samples.tsv                              # 9 样本 central sheet
data/raw_matrix/NP_fastq/                           # 软链接 → /mnt/j/...
01-scrna-qc/data/processed/<sample_id>/             # 轨 B raw counts
results/                                            # 全部输出（gitignore）
```

样本 ID：`Control1`, `Control2`, `Control3`, `NP1`–`NP6`

Velocity 特例：`Control1` → velocity 目录名 `Control`

检查 processed 矩阵：

```bash
find -L 01-scrna-qc/data/processed -maxdepth 2 -name counts.mtx.gz | sort
```

---

## 命名规则

### 轨 A level2（定稿）

`Basal`, `Suprabasal`, `Secretory`, `Glandular_Serous`, `Ciliated`, `Ionocyte`, `Tuft`, `Cycling`

### 轨 A level3（定稿）

- `Squamous_metaplastic`：仅 level3，挂在 Suprabasal 下（NP 富集）
- `Club` / `Goblet`：Secretory 的 level3 拆分
- `Cycling_Basal`：MKI67+ 增殖 basal

**禁止**用 `Secretory_Goblet` 作为 level2 定稿名（legacy 仅出现在 proposed/aliases）。

### 轨 B epithelial_subtype

见 `epi_annotation/data/NP_epithelial_markers.tsv` 与 `fill_epithelial_annotation_from_markers.py`。

常用：`Basal`, `Suprabasal`, `Squamous_metaplastic`, `Secretory_Club`, `Goblet`, `Glandular`, `Ciliated`, `Cycling_Basal`, `Ionocyte`, `Brush_Tuft`, `Inflammatory_Epithelial`, `Exclude`

双轨映射：`epi_annotation/data/epithelial_subtype_aliases.tsv`

### 污染 marker（标 Exclude）

```text
免疫:  PTPRC, CD3D/E/G, CD2, TRBC2, CCL5
内皮:  PECAM1, EMCN, CD93, ECSCR
成纤维: COL1A2, PDGFRB, DCN, LUM
Mast:  TPSAB1, TPSB2, CPA3, MS4A2
Plasma: MZB1, CD79A, IGHG1, JCHAIN
```

---

## 代码修改原则

1. **最小 diff**：只改与任务相关的文件；匹配现有命名、路径、`setwd("scripts")` 模式。
2. **复用 helper**：`03-integration/R/integration_helpers.R`、`02-annotation/R/auto_resolution.R` 等。
3. **手动注释模式**：生成 `annotation.txt` 模板 → 用户/脚本填写 → pass2 重跑；不要跳过 pass2。
4. **长任务**：在正确 module 下运行；完成后验证输出文件存在并报告细胞数/路径。
5. **文档**：用户未要求时不主动新建 markdown；本文件的更新除外。

---

## 常见任务路由

| 用户请求 | 优先动作 |
|----------|----------|
| 继续上皮分析 | 确认轨 A/B 定稿对象 → 组成分 / DEG / 可视化 |
| 重跑整合 | `03-integration/01,03` 或 `epi_integration/01,03,08` |
| 修改上皮命名 | 编辑 `np_harmony_epithelial_cluster_annotation_final.tsv` → script 11；或轨 B `annotation.txt` → pass2 |
| 轨 B 批量注释 | `epi_annotation/scripts/run_epithelial_batch.sh` |
| GRN / cNMF | 默认使用轨 A `epi_main`；历史标签需先查 `metadata/historical_epithelial_label_map.tsv` |
| 旧分析对照 | 读 `docs/analysis_version_audit.md`；旧对象只作假说来源，不覆盖当前定稿 |
| 复现 NP_fastq_01 | `bash scripts/run_repro_np_fastq_01_from_scratch.sh`；设 `NP_EPI_*_ROOT` 指向 `results/repro_np_fastq_01/` |
| miloR/Augur 缺依赖 | `bash epi_integration/scripts/bootstrap_milo_augur_deps.sh`（从 01 同版本库拷贝）|
| 大 qs 读取卡死 | 单次只加载一个对象、取 meta 后 `rm+gc`；参考 `map_trackb_vs_0725.R` |
| 仅解释流程 | 读 `workflow.md`，**不修改文件** |

---

## 推荐下游步骤

1. 在当前轨 A `epi_main` 上复验旧分析的 KLF5 / Hypoxia / CD44 机制线索。
2. 用 `results/evidence_synthesis/` 汇总 DA、GRN、cNMF 与历史分析证据。
3. 类内 DEG（Suprabasal / Squamous_metaplastic / Secretory Club vs Goblet）。
4. 轨 B 仅在需要 per-sample 细粒度时作为互补，不替代轨 A 主线。

---

## 参考文档

- [README.md](README.md) — 项目入口
- [workflow.md](workflow.md) — 全流程与检查点
- [README_NP_start.md](README_NP_start.md) — QC 首批命令
- 各模块 `README.md` — sc06 对照
- Cursor skill：`ngs-master` → `references/np-fastq-scrna-project.md`
