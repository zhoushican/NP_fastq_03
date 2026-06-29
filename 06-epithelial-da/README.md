# 06-epithelial-da

NP 轨 A 上皮定稿对象（`epithelial_keep`，35,728 cells）的**三分组**差异分析：

- 细胞类型组成（proportion）
- miloR 邻域差异丰度（DA）
- Augur-like 细胞类型扰动敏感性（`R/np_epi_augur_like.R`；官方 Augur 与当前 R 栈不兼容）
- Pseudobulk edgeR 逐 cell type 差异表达

分组：`np_endotype` = `control` / `nECRSwNP` / `ECRSwNP`（见 `metadata/samples.tsv`）。  
细胞类型：`epithelial_level2_final`。

## 环境

```bash
cd 06-epithelial-da
pixi install
```

## 运行

```bash
bash scripts/run_epi_da.sh              # 全流程
bash scripts/run_epi_da.sh 01           # 仅组成分析
bash scripts/run_epi_da.sh 02           # 仅 miloR
bash scripts/run_epi_da.sh 03 04        # Augur + pseudobulk
```

## 输入

```text
results/annotation/harmony_epithelial/cluster_annotation/np_harmony_epithelial_seurat_epithelial_keep.qs
metadata/samples.tsv
```

## 输出

```text
results/epithelial_da/
  proportion/          # 组成比例、log2FC、卡方/Fisher
  miloR/               # 三组两两 DA、beeswarm、UMAP
  augur/               # AUC 排名、热图
  pseudobulk/          # 每 level2 的 edgeR 结果与汇总
```

## 脚本对照（参考 epithelial_basic）

| 参考脚本 | NP_fastq |
|----------|----------|
| `03_propotion.R` | `01-proportion.R` |
| `03_miloR_DA_analysis.R` | `02-miloR_DA.R` |
| `04_Augur_analysis.R` | `03-Augur.R` |
| `05_Pseudobulk_DE_V3.R` | `04-pseudobulk_DE.R` |

配置：`R/np_epi_da_config.R`。
