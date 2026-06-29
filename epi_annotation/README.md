# 上皮细胞亚群注释（epi_annotation）

课程式上皮 subset 重分析模块，结构对齐 [`sc06/02-annotation`](file:///home/zsc/projects/sc06/02-annotation)。

## 输入

- 全细胞 auto screen：`results/annotation/NP_all_samples_auto_screen/<sample_id>/metadata_with_marker_pred.tsv`
- 上皮 seed 标签：`data/epithelial_seed_labels.tsv`
- 原始 processed counts：`01-scrna-qc/data/processed/<sample_id>/`
- 样本表：`metadata/samples.tsv`

## 运行

```bash
cd epi_annotation
pixi install
pixi run init

# 单样本：pass1 生成 annotation.txt 模板
pixi run Rscript scripts/01-NP_epithelial_manual_annotation.R Control2

# 按 marker 自动填充 epithelial_subtype
python3 scripts/fill_epithelial_annotation_from_markers.py \
  ../results/epi_annotation/Control2

# pass2 写入 epithelial_subtype
pixi run Rscript scripts/01-NP_epithelial_manual_annotation.R Control2

# 可选：snapseed 自动预测
pixi run Rscript scripts/02-NP_epithelial_auto_annotation.R Control2

# 全 9 样本批量
bash scripts/run_epithelial_batch.sh
```

## sc06 对照

| sc06 | epi_annotation |
|------|----------------|
| `01-HS_BM_manual_annotation.R` | `01-NP_epithelial_manual_annotation.R` |
| `02-HS_BM_auto_annotation-part1.R` | `02-NP_epithelial_auto_annotation.R` |

## 输出

`results/epi_annotation/<sample_id>/`

- `annotation.txt`：每个上皮 cluster 的 `epithelial_subtype`
- `seurat_object.qs` / `seurat_object.rds`
- `metadata.tsv`
- `umap_epithelial_subtype.png`
- `umap_epithelial_subtype_pred.png`（02 脚本）

## 下游

整合见 `epi_integration/`。与 Harmony 上皮定稿轨（`03-integration/08–11`）的对照见各模块 README。

Marker 命名映射：`data/epithelial_subtype_aliases.tsv`

## 手工注释（轨 B 定稿）

`fill_epithelial_annotation_from_markers.py` 提供 marker 启发式 + `MANUAL_OVERRIDES`；**仍需看图复核**。定稿要求：

1. 打开 `umap_epithelial_subtype.png` + marker DotPlot（`data/NP_epithelial_markers.tsv`）
2. 逐 cluster 填写或修正 `annotation.txt`；命名与轨 A 对齐见 `data/epithelial_subtype_aliases.tsv`
3. **剔除 PTPRC+ 污染**：标 `Exclude`（整合时在 `epi_integration/01` 自动剔除）
4. **Cycling**：MKI67+ cluster → `Cycling_Basal`
5. Secretory 在轨 B 用 `Secretory_Club` / `Goblet`；轨 A level2 为 `Secretory`

批量：`bash scripts/run_epithelial_batch.sh`（auto-fill 带 `--overwrite`）
