# 上皮细胞亚群整合（epi_integration）

epithelial-only 多样本整合模块，结构对齐 [`sc06/03-integration`](file:///home/zsc/projects/sc06/03-integration)。

## 输入

```text
results/epi_annotation/<sample_id>/seurat_object.qs
```

## sc06 对照

| sc06 | epi_integration |
|------|-----------------|
| `01-check-batch-effect.R` | `01-check-batch-effect.R` |
| `02-inter-rpca.R` | `02-inter-rpca.R` |
| `03-inter-harmony.R` | `03-inter-harmony.R` |
| `04-save-data.R` | `04-save-data.R` |
| `05–07` notebooks | `05–07` notebooks |
| — | `08-map-labels-to-integrated.R`（NP 扩展） |

## 双轨上皮分析对照

| 维度 | 轨 A：`03-integration/08–11` | 轨 B：本模块 |
|------|---------------------------|-------------|
| 起点 | 已整合 Harmony 全对象 | 逐样本上皮重分析对象 |
| 整合 | 上皮 subset 内重跑 Harmony | 上皮对象 01–07 整合 |
| 注释 | cluster → final_level2 TSV | `annotation.txt` 手动 + auto pred |
| 当前进度 | **已定稿** | 待补跑 9 样本 |

Marker 命名映射：`../epi_annotation/data/epithelial_subtype_aliases.tsv`

## 运行

```bash
cd epi_integration
pixi install --all
pixi run init

pixi run Rscript scripts/01-check-batch-effect.R
pixi run Rscript scripts/03-inter-harmony.R
pixi run Rscript scripts/08-map-labels-to-integrated.R

# 可选
pixi run Rscript scripts/02-inter-rpca.R
pixi run Rscript scripts/04-save-data.R
pixi run -e scvi jupyter notebook scripts/05-inter-scvi.ipynb
```

## 输出

`results/epi_integration/NP_epithelial_integrated/`

- `no_correction/`、`harmony/`、`rpca/`、`scvi/`、`scanvi/`、`bbknn/`、`data/`

优先看 `harmony/check-batch-effect.png`、`harmony/umap_epithelial_subtype.png`。
