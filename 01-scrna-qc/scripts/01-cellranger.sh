## work dir: 01-scrna-qc/scripts
## export PATH=/path/to/cellranger-10.0.0/bin:$PATH

## global variables
STARIndex="../../resources/refdata-gex-GRCh38-2024-A/"
THREADS=16
MEMORY=64

## sample variables
sample="HS_BM_P1_cells_1"
fastq_dir="../data/fastq/HS_BM_P1_cells_1/"
output_dir="../data/cellranger/HS_BM_P1_cells_1/"
mkdir -p ${output_dir}
cellranger count --id=${sample} \
--create-bam true \
--transcriptome=${STARIndex} \
--fastqs=${fastq_dir} \
--output-dir=${output_dir} \
--localcores=${THREADS} \
--localmem=${MEMORY} \
--nosecondary \
--include-introns true

## sample variables
sample="HS_BM_P1_cells_2"
fastq_dir="../data/fastq/HS_BM_P1_cells_2/"
output_dir="../data/cellranger/HS_BM_P1_cells_2/"
mkdir -p ${output_dir}
cellranger count --id=${sample} \
--create-bam true \
--transcriptome=${STARIndex} \
--fastqs=${fastq_dir} \
--output-dir=${output_dir} \
--localcores=${THREADS} \
--localmem=${MEMORY} \
--nosecondary \
--include-introns true
