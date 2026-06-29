## work dir: 01-scrna-qc/scripts
## export PATH=/path/to/cellranger-10.0.0/lib/bin:$PATH
## for example:
## export PATH=/mnt/d/project2026/sc06/softwares/cellranger-10.0.0/lib/bin:$PATH

## build index (run just once)
# gunzip ../../resources/refdata-gex-GRCh38-2024-A/genes/genes.gtf.gz
# pixi run -e star STAR \
#   --runThreadN 16 \
#   --runMode genomeGenerate \
#   --genomeDir ../../resources/refdata-gex-GRCh38-2024-A/star-2.7.9a \
#   --genomeFastaFiles ../../resources/refdata-gex-GRCh38-2024-A/fasta/genome.fa \
#   --sjdbGTFfile ../../resources/refdata-gex-GRCh38-2024-A/genes/genes.gtf \
#   --sjdbOverhang 100
# gzip ../../resources/refdata-gex-GRCh38-2024-A/genes/genes.gtf


## global variables
STARIndex="../../resources/refdata-gex-GRCh38-2024-A/star-2.7.9a"
THREADS=16
MEMORY=64
## barcode config (10x 3'v2)
whiteList="../../softwares/cellranger-10.0.0/lib/python/cellranger/barcodes/737K-august-2016.txt"
## 10x 3'v2 CB+UMI=16+10
barcode_setting="--soloCBstart 1 --soloCBlen 16 --soloUMIstart 17 --soloUMIlen 10 --soloBarcodeReadLength 0"
## output settings
outSAMSettings="--outSAMtype None"

## sample variables
sample="HS_BM_P1_cells_1"
fastq_dir="../data/fastq/${sample}/"
output_dir="../data/starsolo/${sample}/"
mkdir -p ${output_dir}
inFASTQ_cDNA="$fastq_dir/${sample}_S1_L001_R2_001.fastq.gz"     ## 插入片段
inFASTQ_barcode="$fastq_dir/${sample}_S1_L001_R1_001.fastq.gz"  ## CB+UMI

##==== cmds ====
[ -d ~/solotmp ] && rm -rf ~/solotmp
pixi run -e star \
STAR --genomeDir $STARIndex \
--runThreadN $THREADS \
$outSAMSettings \
--outFileNamePrefix $output_dir \
--readFilesIn $inFASTQ_cDNA $inFASTQ_barcode \
--readFilesCommand zcat \
--soloType CB_UMI_Simple \
$barcode_setting \
--soloCBwhitelist $whiteList \
--soloCellFilter EmptyDrops_CR \
--soloFeatures Gene Velocyto \
--outTmpDir ~/solotmp

find $output_dir -name "barcodes.tsv" | xargs gzip
find $output_dir -name "features.tsv" | xargs gzip
find $output_dir -name "*.mtx" | xargs gzip

## --outTmpDir ~/solotmp is for WSL users, see https://github.com/alexdobin/STAR/issues/1776
## The Linux users do not need this option.

## sample variables
sample="HS_BM_P1_cells_2"
fastq_dir="../data/fastq/${sample}/"
output_dir="../data/starsolo/${sample}/"
mkdir -p ${output_dir}
inFASTQ_cDNA="$fastq_dir/${sample}_S1_L001_R2_001.fastq.gz"     ## 插入片段
inFASTQ_barcode="$fastq_dir/${sample}_S1_L001_R1_001.fastq.gz"  ## CB+UMI

##==== cmds ====
[ -d ~/solotmp ] && rm -rf ~/solotmp
pixi run -e star \
STAR --genomeDir $STARIndex \
--runThreadN $THREADS \
$outSAMSettings \
--outFileNamePrefix $output_dir \
--readFilesIn $inFASTQ_cDNA $inFASTQ_barcode \
--readFilesCommand zcat \
--soloType CB_UMI_Simple \
$barcode_setting \
--soloCBwhitelist $whiteList \
--soloCellFilter EmptyDrops_CR \
--soloFeatures Gene Velocyto \
--outTmpDir ~/solotmp

find $output_dir -name "barcodes.tsv" | xargs gzip
find $output_dir -name "features.tsv" | xargs gzip
find $output_dir -name "*.mtx" | xargs gzip
