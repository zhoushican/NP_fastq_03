# AGENTS.md

本文件为在 `/home/zsc/projects/NP_fastq_03` 中工作的 AI Agent（Cursor / Codex 等）提供操作约定。

**发表主线对齐 `/home/zsc/projects/NP_fastq`：`course_consistent_82409_v3_ccreg`**（ScaleData 回归细胞周期）。旧 Track A / Track B / 0725 / snapseed 快捷脚本仅作历史或敏感性对照，不覆盖 `NP_fastq*` 的 `results/`。

---

## 项目意图

课程式、可复现的 **NP vs Control 鼻息肉 scRNA-seq** 分析。结构对齐 SC00 `sc06` 与 `NP_fastq`：

```text
01-scrna-qc → 02-annotation/04 → 03-integration/13–15
                    ↓
         epi_annotation/03–04 → epi_integration/11–13 (v3_ccreg)
                    ↓
         04-grn / 05-from-pathway-to-program / 06-epithelial-da
```

**生物焦点**：上皮亚群重塑。全细胞 atlas 是上皮 subtype / program / GRN 分析的基础，不要在没有用户需求时扩展到完整 immune/stromal 子项目。

---

## 当前分析状态（2026-07）

| 阶段 | 状态 |
|------|------|
| QC + filtered Seurat | ✅ 82,409（`np_filtered_qc_seurat.rds`）|
| course v3 脚本同步自 NP_fastq | ✅ `04` / `13–15` / epi `03–04` / epi-int `11–13` + `R/np_course_helpers.R` |
| v3_ccreg 命名表（种子） | ✅ 已从 NP_fastq 拷入 `.../v3_ccreg/harmony/annotation_integrated_epithelial.tsv` |
| v3_ccreg 全链重跑 + 19/19 审计 | ⏳ 用 `scripts/run_course_consistent_82409_v3_ccreg.sh` |
| 旧 Track A / Track B / 0725 复现 | 历史对照（勿作最终统计）|

### 定稿对象路径（优先使用）

**正式下游入口（v3-main5，对齐 NP_fastq 审计 v3）：**

```text
# 来源：NP_fastq course_consistent_82409_v3 clean（35,340）→ main5 快照
results/epi_integration/course_consistent_82409_v3/harmony/seurat_object_clean_main5_v1.qs
results/epi_integration/course_consistent_82409_v3/main5_v1/AUDIT_SUMMARY.md
results/epithelial_da_v3_main5_v1/          # 06 DA（优先）
results/epithelial_program_v3_main5_v1/     # 05（下一步）
results/grn/np_epi_main_v3_main5_v1_*/      # 04（再下一步）
results/trajectory_v3_lineage_v1/           # 08 轨迹分支（与 DA 并行规划）
```

main5 筛选：`is_epithelial_clean` + parent ∈ Basal/Suprabasal/Secretory/Ciliated/Glandular → **32,997**。  
编排：`bash scripts/run_v3_main5_da.sh`（先快照再 06）。  
勿与 `v3_ccreg` / 本地未对齐 Level1 的 v3 命名结果混用。

**敏感性 / 历史（勿作最终统计）：** `v3_ccreg`、Track A/B、0725 main5。  
`epi_integration/12 --no-ccreg` → `course_consistent_82409_v3`（本仓本地重跑，命名可能与 NP_fastq 审计 v3 不同）。

**历史对照（勿默认引用）：** Track A `harmony_epithelial`、Track B `NP_epithelial_integrated`、`repro_np_fastq_01` 0725 main5。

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
