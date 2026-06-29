# 05-from-pathway-to-program（NP 上皮）

轨 A 定稿对象上的 **cNMF 基因程序**、**PROGENy 通路活性**（decoupleR）与可选 **代谢签名**（VISION）。

分组：`np_endotype` = `control` / `nECRSwNP` / `ECRSwNP`  
细胞类型：`epithelial_level2_final`

## 环境

```bash
cd 05-from-pathway-to-program
pixi install --all
```

## 运行

```bash
bash scripts/run_np_program.sh              # 全流程（cNMF 耗时数小时）
bash scripts/run_np_program.sh 04           # 仅 PROGENy（推荐先跑）
bash scripts/run_np_program.sh 00 04        # 导出 + 通路活性
bash scripts/run_np_program.sh 01           # 仅 cNMF（需先 00）
```

cNMF 可调环境变量：`CNMF_K=16`、`CNMF_WORKERS=8`、`CNMF_COMPONENTS=8,10,12,14,16,18,20`

PROGENy 默认 `PATHWAY_METHOD=wmean`（3 万细胞规模）；课程原版 `mlm` 可用 `PATHWAY_METHOD=mlm`（很慢）。  
可选：`PATHWAY_MAX_GENES=3000`、`PATHWAY_UMAP_MAX_CELLS=8000`、`PATHWAY_FORCE=1` 强制重算。

## 输入

```text
results/annotation/harmony_epithelial/cluster_annotation/np_harmony_epithelial_seurat_epithelial_keep.qs
metadata/samples.tsv
```

## 输出

```text
results/epithelial_program/
  cnmf_input/          # counts.mtx.gz, metadata, seurat_reference.qs
  cnmf/                # usage, spectra, GO 富集, 方差分解
  pathway/             # PROGENy UMAP + group×celltype 热图
  metabolism/          # 需 data/signatures/KEGG_metabolism_nc.gmt
```

## 脚本对照（课程 PBMC 示例）

| 课程脚本 | NP 适配 |
|----------|---------|
| `01-run_cNMF.py` | `01-run_cNMF_np.py` |
| `02-interpret_cNMF_results_part1.R` | `02-interpret_cNMF_part1.R` |
| `02-interpret_cNMF_results_part2.R` | `02-interpret_cNMF_part2.R` |
| `03-pathway_activity.R` | `03-pathway_activity_np.R` |
| `04-metabolisum_activity.R` | `04-metabolism_activity_np.R` |

配置：`R/np_epi_program_config.R`

## 与 04-grn / 06-epithelial-da 的衔接

- **06**：表型层（组成、miloR、pseudobulk）— Suprabasal 在 ECRSwNP 扩增
- **04**：机制层（regulon、Hallmark GSEA）— Suprabasal EMT 下调
- **05**：程序层 — cNMF 方差分解看 program 由 `group` vs `celltype` 谁主导；PROGENy 独立验证通路活性模式

重点细胞类型默认：`Suprabasal`、`Glandular_Serous`、`Secretory`（见 config `focus_celltypes`）。
