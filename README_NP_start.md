# NP_fastq single-cell analysis start

This project reuses the SC00 `sc06` code scaffold for the NP dataset.

## Data status

The input paths are linked, not copied:

- Count matrix: `/home/zsc/projects/NP_fastq/data/raw_matrix/NP_fastq` -> `/mnt/j/scRNA_matrix/NP_fastq`
- Velocyto matrix: `/home/zsc/projects/NP_fastq/data/velocyto/NP_fastq` -> `/mnt/j/scRNA_Velocyto/NP_fastq`

The current inputs are not raw FASTQ files. They are already-counted 10x-style matrices plus spliced/unspliced matrices, so the first practical step is matrix QC, not `cellranger count` or `STARsolo`.

One naming adjustment is recorded in `metadata/samples.tsv`: count sample `Control1` maps to velocity sample `Control`.

## First commands

```bash
cd /home/zsc/projects/NP_fastq

# Optional: make pixi visible in this shell.
export PATH="$HOME/.pixi/bin:$PATH"

# Validate sample sheet, file presence, matrix dimensions, and barcode counts.
Rscript 01-scrna-qc/scripts/04-np_qc_from_matrix.R --dry-run

# Trial one sample before processing all samples. This computes the full QC
# metric set, including decontX, doublet score, and cell-cycle scores.
Rscript 01-scrna-qc/scripts/04-np_qc_from_matrix.R --sample Control1

# Process all samples.
Rscript 01-scrna-qc/scripts/04-np_qc_from_matrix.R

# Optional quick mode: skip decontX, doublet score, and cell-cycle scoring.
Rscript 01-scrna-qc/scripts/04-np_qc_from_matrix.R --sample Control1 --skip-advanced-qc
```

Outputs are written to:

```text
results/qc/input_validation.tsv
results/qc/sample_qc_summary.tsv
results/qc/all_cell_qc_metadata.tsv.gz
results/qc/<sample_id>/cell_qc_metadata.tsv.gz
results/qc/qc_nUMI_nGene_by_sample.png
results/qc/qc_mito_by_sample.png
```

When `--sample` is used, combined outputs get a sample suffix, for example
`sample_qc_summary_Control1.tsv`, so trial runs do not overwrite the full-run
summary.

The NP-specific QC script now computes the metric set from the course
`03-calculate_metrics.R` workflow while keeping the NP sample-sheet and matrix
layout:

```text
n_genes
n_UMIs
mito_frac
chrY_frac
nuclear_frac
ambient_frac_decontx
doublet_score
phase
s_score
g2m_score
hbb_score
```

Use `03-calculate_metrics.R` only for the original course layout after running
Cell Ranger and STARsolo into `01-scrna-qc/data/cellranger` and
`01-scrna-qc/data/starsolo`. For this NP matrix project, use
`04-np_qc_from_matrix.R`.

## Module handoff

- `01-scrna-qc`: start here; current NP-specific script begins from existing matrices.
- `02-annotation`: use after QC thresholds and cell filtering are decided.
- `03-integration`: use after per-sample objects are built with stable metadata.
- `04-grn` and `05-from-pathway-to-program`: use only after annotation/integration define credible cell types and contrasts.

Do not treat the default thresholds in `04-np_qc_from_matrix.R` as final biological filtering. They are only initial gates for first-pass inspection:

```text
min_genes = 200
min_umis = 500
max_mito = 0.25
```

## Full documentation

- [README.md](README.md) — project overview
- [workflow.md](workflow.md) — complete analysis workflow
- [AGENTS.md](AGENTS.md) — AI agent operating rules
