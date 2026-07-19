# NP_fastq_01-compatible GRN paths on Track B pySCENIC output.
PROJECT_ID <- "NP_epithelial"

IN_DIR <- file.path("../data", PROJECT_ID)
OUT_PYSCENIC <- file.path("..", "..", "results", "grn", "np_epi_trackb_pyscenic")
OUT_AFTER <- file.path("..", "..", "results", "grn", "np_epi_ecrs_repro_after_pyscenic")

GROUP_COL <- "group"
CELLTYPE_COL <- "celltype"

GROUP_LEVELS <- c("control", "nECRSwNP", "ECRSwNP")
GROUP_REF <- "control"
GROUP_MID <- "nECRSwNP"
GROUP_STIM <- "ECRSwNP"

FOCUS_CELLTYPE <- "Basal"
FOCUS_PATHWAY <- "Hypoxia"
SECOND_FOCUS_PATHWAY <- "Epithelial_mesenchymal_transition"
DEMO_CELLTYPE <- "Basal"
DEMO_REGULON <- "KLF5(+)"

TF_SHOW_PRIMARY <- "EPAS1"
TF_SHOW_SECONDARY <- "HIF1A"
TF_SHOW_IFNG_1 <- "TWIST1"
TF_SHOW_IFNG_2 <- "SNAI1"
