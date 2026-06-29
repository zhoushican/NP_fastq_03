## work dir: ./scripts

## parameters
cores=10

## inputs
f_loom_grn="../data/ifnb_pbmc_pyscenic/metacell_counts.csv"
f_seurat="../data/ifnb_pbmc_pyscenic/seurat_object.qs"

## outputs
grn_output=../data/ifnb_pbmc_pyscenic/01-step1_adj.tsv
ctx_output=../data/ifnb_pbmc_pyscenic/01-step2_reg.tsv
ctx_output_gmt=../data/ifnb_pbmc_pyscenic/02-step2_regulons.gmt
ctx_output_txt=../data/ifnb_pbmc_pyscenic/02-step2_regulons.txt
ras_mat_output=../data/ifnb_pbmc_pyscenic/03-step3_regulon_activity_score.qs
aucell_out_dir=../data/ifnb_pbmc_pyscenic/

## reference
f_tfs="../data/cistarget/hsa_hgnc_tfs.motifs-v10.txt"
f_motif_path="../data/cistarget/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl"
f_db_500bp="../data/cistarget/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"
f_db_10kb="../data/cistarget/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"


#### 1. build GRN
## ~10 min
# pixi run -e pyscenic \
# time arboreto_with_multiprocessing.py \
# $f_loom_grn \
# $f_tfs \
# --method grnboost2 \
# --output $grn_output \
# --num_workers $cores \
# --seed 777


# #### 2. cisTarget
# ## ~10 min
# pixi run -e pyscenic \
# time pyscenic ctx \
# $grn_output \
# $f_db_500bp $f_db_10kb \
# --annotations_fname $f_motif_path \
# --expression_mtx_fname $f_loom_grn \
# --output $ctx_output \
# --num_workers $cores

# pixi run -e pyscenic \
# python 02-regulon2gmt.py $ctx_output $ctx_output_gmt $ctx_output_txt

#### 3. AUCell
pixi run Rscript 02-regulon_activity_score.R \
$f_seurat $ctx_output_txt $cores $aucell_out_dir
