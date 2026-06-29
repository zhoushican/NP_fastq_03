# Analysis Version Audit

This note records which NP epithelial analyses should be treated as the current
analysis backbone and which ones should only be used as historical evidence or
hypothesis sources.

## Reliability Ranking

| Rank | Analysis root | Recommended use |
|---|---|---|
| 1 | `/home/zsc/projects/NP_fastq` | Current finalized backbone for cell counts, labels, DA, GRN, cNMF, pathway results, and manuscript statistics. |
| 2 | `/home/zsc/projects/NP_fastq_02` | Historical storyboarding and figure/evidence-synthesis reference only; remap labels before reuse. |
| 3 | `/mnt/d/bioinformatics/scRNA/mydata_nasal/subcelltype/epithelial_GRN` + `epithelial_basic` | Mechanism hypothesis source, especially KLF5/Hypoxia/CD44 and fine epithelial state names. |
| 4 | `/mnt/j/BioinformaticsAnalysis/scRNA/mydata/0723_basic/epi` | Early GRN and five-class epithelial reference; useful for TF comparison only after current-object validation. |
| 5 | `/home/zsc/projects/NP_fastq_01` | Early course-style branch; do not use as the main analysis backbone. |
| 6 | `/mnt/j/BioinformaticsAnalysis/scRNA/mydata/0723_basic/all_new0311` | Historical CellChat snapshot; not sufficient as atlas-level evidence. |

## Current Backbone

Use the current repository as the source of truth:

```text
/home/zsc/projects/NP_fastq
```

The main epithelial object for downstream analysis is:

```text
results/annotation/harmony_epithelial/cluster_annotation/np_harmony_epithelial_seurat_epithelial_keep.qs
```

It contains the Track A `epi_main` cells after removing Suspect
immune/mast/fibroblast/endothelial clusters. Downstream GRN, cNMF/PROGENy, and
epithelial DA modules are wired to this object and to `metadata/samples.tsv`.

## Why This Version Is Primary

- It has a closed workflow from counted 10x matrices to QC, annotation,
  integration, epithelial finalization, GRN, cNMF/pathway, and DA.
- It uses a central sample sheet with `condition` and `np_endotype`.
- It has finalized Track A labels:
  `Basal`, `Suprabasal`, `Secretory`, `Glandular_Serous`, `Ciliated`,
  `Ionocyte`, `Tuft`, and `Cycling`.
- It keeps `Secretory` as the level2 label and uses `Club` / `Goblet` only at
  level3.
- It keeps `Squamous_metaplastic` as a level3 state under `Suprabasal`.

## Historical Results To Preserve

### `epithelial_GRN`

Preserve as a hypothesis source:

```text
Basal_Activated_FN1 -> KLF5 -> CD44 -> KRT13 / SERPINB3 remodeling
```

Do not directly reuse its objects as final evidence without revalidating on the
current `epi_main` object. Its useful evidence includes KLF5/Hypoxia correlation,
KLF5 pathway overlaps, and fine-grained epithelial remodeling labels.

### `NP_fastq_02`

Preserve as a figure and evidence-synthesis reference. It contains useful
storyboarding and older GRN/DA/program outputs, but uses legacy or older labels
such as `Secretory_Goblet`, main5 mappings, and 0725-derived marker naming.

### `0723_basic/epi`

Preserve for early GRN comparison only. TFs such as `SMAD1`, `NFIL3`, `KLF5`,
and AP-1/KLF-family regulons are useful comparison candidates, but its five-class
epithelial labels and reproducibility chain are weaker than the current project.

## Rules For Reuse

1. Do not replace current Track A labels with historical labels.
2. Do not use historical RDS/QS objects for final cell counts or statistics.
3. Remap historical labels through `metadata/historical_epithelial_label_map.tsv`
   before comparing figures or conclusions.
4. Revalidate major historical mechanisms on the current `epi_main` object.
5. Write new validation outputs to new subdirectories, for example:

```text
results/grn/np_epi_main_historical_validation/
results/evidence_synthesis/
```

## Priority Validation Questions

1. Does `KLF5(+)` regulon activity increase along control -> nECRSwNP ->
   ECRSwNP in current Basal/Suprabasal compartments?
2. Does Hypoxia score correlate with `KLF5(+)` in current `epi_main`?
3. Does `CD44` expression support the old KLF5/CD44 hypothesis in Basal or
   Suprabasal cells?
4. Are `SMAD1`, `NFIL3`, `TP63`, and `TCF7L1` consistent across current and
   historical GRN outputs?
