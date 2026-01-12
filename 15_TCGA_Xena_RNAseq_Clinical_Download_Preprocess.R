############################################################
## TCGA data acquisition & preprocessing (UCSC Xena)
##
## Data source:
##  - UCSC Xena
##
## Data types:
##  - RNA-seq (HTSeq-FPKM)
##  - Clinical metadata
##
## Outputs:
##  - Expression matrix (TPM + log2(TPM+1))
##  - Cleaned clinical table
##  - Aligned sample-level expression + clinical dataset
############################################################

suppressPackageStartupMessages({
  library(UCSCXenaTools)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(readr)
})

## ----------------------------
## 0) Project paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)
out_dir <- file.path(project_dir, "results", "TCGA", "Xena")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ----------------------------
## 1) Helper functions
## ----------------------------

## Convert TCGA aliquot/barcode to patient barcode
## e.g., TCGA-AB-1234-01A-... -> TCGA-AB-1234
tcga_patient_barcode <- function(x) {
  x <- as.character(x)
  sapply(strsplit(x, "-"), function(v) paste(v[1:3], collapse = "-")) %>% unname()
}

## Convert TCGA aliquot/barcode to sample type code (two digits)
## e.g., TCGA-AB-1234-01A -> 01 (Primary Tumor), 11 (Solid Tissue Normal)
tcga_sample_type_code <- function(x) {
  x <- as.character(x)
  parts <- strsplit(x, "-")
  sapply(parts, function(v) {
    if (length(v) < 4) return(NA_character_)
    st <- v[4]
    substr(st, 1, 2)
  }) %>% unname()
}

## FPKM -> TPM per sample
## TPM = FPKM / sum(FPKM) * 1e6
fpkm_to_tpm <- function(fpkm_mat) {
  stopifnot(is.matrix(fpkm_mat))
  cs <- colSums(fpkm_mat, na.rm = TRUE)
  cs[cs == 0] <- NA_real_
  tpm <- sweep(fpkm_mat, 2, cs, FUN = "/") * 1e6
  tpm[!is.finite(tpm)] <- 0
  tpm
}

## Clean Ensembl IDs (remove version)
clean_ensembl <- function(x) sub("\\..*$", "", x)

## ----------------------------
## 2) Select TCGA cohort
## ----------------------------
## Typical bladder cancer cohort: TCGA-BLCA
## If your paper targets a different cohort, change it here.
cohort <- "TCGA-BLCA"

## UCSC Xena hubs used:
##  - Toil recompute: uniform RNA-seq pipeline across cohorts
##  - TCGA phenotype: curated phenotype/clinical table
xena_hub_toil <- "https://toil.xenahubs.net"
xena_hub_tcga <- "https://tcga.xenahubs.net"

## ----------------------------
## 3) Discover datasets
## ----------------------------
toil_sets <- XenaDatasets(xena_hub_toil) %>% as.data.frame()
tcga_sets <- XenaDatasets(xena_hub_tcga) %>% as.data.frame()

## Expression dataset: search for HTSeq-FPKM in Toil hub
expr_candidates <- toil_sets %>%
  filter(str_detect(dataset, regex("htseq", ignore_case = TRUE))) %>%
  filter(str_detect(dataset, regex("fpkm", ignore_case = TRUE))) %>%
  pull(dataset)

if (length(expr_candidates) == 0) {
  stop("No HTSeq-FPKM dataset found on Toil hub. Please inspect XenaDatasets(toil hub).")
}

## Prefer the commonly used Toil TCGA TARGET GTEx expression matrix (HTSeq-FPKM)
## This dataset typically contains multiple cohorts; we will subset by cohort later.
expr_dataset <- expr_candidates[1]

## Clinical/phenotype dataset: search in TCGA hub
clin_candidates <- tcga_sets %>%
  filter(str_detect(dataset, regex("phenotype|clinical", ignore_case = TRUE))) %>%
  pull(dataset)

if (length(clin_candidates) == 0) {
  stop("No phenotype/clinical dataset found on TCGA hub. Please inspect XenaDatasets(tcga hub).")
}

## Prefer a phenotype dataset that contains cohort-wide clinical information
clin_dataset <- clin_candidates[1]

message("Selected expression dataset: ", expr_dataset)
message("Selected clinical dataset: ", clin_dataset)

## ----------------------------
## 4) Download expression (HTSeq-FPKM) and clinical data
## ----------------------------
## Expression
expr_obj <- XenaGenerate(subset = XenaDatasets(xena_hub_toil) == expr_dataset) %>%
  XenaQuery()

expr_path <- XenaDownload(expr_obj, destdir = out_dir)

## Clinical / phenotype
clin_obj <- XenaGenerate(subset = XenaDatasets(xena_hub_tcga) == clin_dataset) %>%
  XenaQuery()

clin_path <- XenaDownload(clin_obj, destdir = out_dir)

## ----------------------------
## 5) Load expression matrix & subset cohort
## ----------------------------
## The expression matrix is typically a tsv with:
##  - first column: gene identifiers (often Ensembl IDs)
##  - remaining columns: samples (TCGA, TARGET, GTEx)
##
## To handle very large files, use fread.
expr_file <- expr_path$destfiles[1]
stopifnot(file.exists(expr_file))

expr_dt <- fread(expr_file)
stopifnot(ncol(expr_dt) > 10)

gene_id_col <- colnames(expr_dt)[1]
genes_raw <- expr_dt[[gene_id_col]] %>% as.character()

expr_dt[[gene_id_col]] <- NULL
samples_all <- colnames(expr_dt)

## Subset samples belonging to the selected cohort.
## Xena Toil sample identifiers often include cohort prefix in a separate mapping,
## but many use standard TCGA barcodes (TCGA-XX-XXXX-..).
## We keep those that start with "TCGA-" and later filter by project if needed.
tcga_samples <- samples_all[str_detect(samples_all, "^TCGA-")]

if (length(tcga_samples) == 0) {
  stop("No TCGA-formatted sample barcodes found in expression matrix.")
}

## Reduce to TCGA samples first
expr_tcga <- expr_dt[, ..tcga_samples] %>% as.data.frame()
rownames(expr_tcga) <- clean_ensembl(genes_raw)

## If multiple rows map to same Ensembl after removing versions, aggregate by mean
expr_tcga <- expr_tcga %>%
  as.data.frame() %>%
  rownames_to_column("ensembl") %>%
  group_by(ensembl) %>%
  summarise(across(everything(), ~ mean(as.numeric(.x), na.rm = TRUE)), .groups = "drop") %>%
  column_to_rownames("ensembl") %>%
  as.matrix()

storage.mode(expr_tcga) <- "numeric"
expr_tcga[!is.finite(expr_tcga)] <- 0

## ----------------------------
## 6) Load clinical / phenotype and filter cohort
## ----------------------------
clin_file <- clin_path$destfiles[1]
stopifnot(file.exists(clin_file))

clin_dt <- fread(clin_file) %>% as.data.frame()
stopifnot(any(str_detect(colnames(clin_dt), regex("sample|submitter|barcode", ignore_case = TRUE))))

## Common Xena phenotype table has "sample" as the identifier column.
## If not present, try to infer.
id_col <- NULL
for (cand in c("sample", "Sample", "sampleID", "sample_id", "submitter_id", "bcr_patient_barcode")) {
  if (cand %in% colnames(clin_dt)) { id_col <- cand; break }
}
if (is.null(id_col)) {
  ## pick first column that looks like barcode
  idx <- which(sapply(clin_dt, function(v) any(str_detect(as.character(v)[1:50], "^TCGA-"))))
  if (length(idx) == 0) stop("Could not identify a TCGA sample identifier column in clinical table.")
  id_col <- colnames(clin_dt)[idx[1]]
}

clin_dt[[id_col]] <- as.character(clin_dt[[id_col]])
clin_dt <- clin_dt %>% rename(SampleID = all_of(id_col))

## Many phenotype tables include a "cohort" or "_cohort" column.
cohort_col <- NULL
for (cand in c("cohort", "_cohort", "study", "project", "cancer type abbreviation")) {
  if (cand %in% colnames(clin_dt)) { cohort_col <- cand; break }
}

if (!is.null(cohort_col)) {
  clin_tcga <- clin_dt %>% filter(.data[[cohort_col]] == cohort)
} else {
  ## If no explicit cohort column, filter by TCGA barcode presence.
  clin_tcga <- clin_dt %>% filter(str_detect(SampleID, "^TCGA-"))
}

if (nrow(clin_tcga) == 0) {
  stop("No rows found for selected cohort in clinical table. Please inspect clinical dataset fields.")
}

## ----------------------------
## 7) Align sample level (expression + clinical)
## ----------------------------
## Expression is typically at aliquot level; clinical may be at sample or patient level.
## We create patient IDs to enable patient-level join.
expr_samples <- colnames(expr_tcga)
expr_sample_type <- tcga_sample_type_code(expr_samples)
expr_patient <- tcga_patient_barcode(expr_samples)

expr_meta <- tibble(
  ExprSampleID = expr_samples,
  PatientID = expr_patient,
  SampleTypeCode = expr_sample_type
) %>%
  mutate(
    SampleClass = case_when(
      SampleTypeCode == "01" ~ "PrimaryTumor",
      SampleTypeCode == "11" ~ "SolidTissueNormal",
      TRUE ~ "Other"
    )
  )

## Clinical: derive patient ID when possible
clin_tcga <- clin_tcga %>%
  mutate(
    PatientID = ifelse(str_detect(SampleID, "^TCGA-"), tcga_patient_barcode(SampleID), NA_character_)
  )

## Prefer tumor samples for downstream analyses (01)
tumor_expr_samples <- expr_meta %>% filter(SampleTypeCode == "01") %>% pull(ExprSampleID)
expr_tumor <- expr_tcga[, tumor_expr_samples, drop = FALSE]

## If multiple tumor samples per patient, keep the first (deterministic)
expr_meta_tumor <- expr_meta %>% filter(ExprSampleID %in% tumor_expr_samples) %>%
  arrange(PatientID, ExprSampleID)

keep_one <- expr_meta_tumor %>%
  group_by(PatientID) %>%
  slice(1) %>%
  ungroup()

expr_tumor <- expr_tumor[, keep_one$ExprSampleID, drop = FALSE]
expr_meta_tumor <- keep_one

## Join clinical at patient level
clin_patient <- clin_tcga %>%
  filter(!is.na(PatientID)) %>%
  group_by(PatientID) %>%
  slice(1) %>%
  ungroup()

aligned <- expr_meta_tumor %>%
  left_join(clin_patient, by = "PatientID")

## Drop samples with missing clinical after join (optional, but keeps strict alignment)
aligned <- aligned %>% filter(!is.na(PatientID))
stopifnot(nrow(aligned) == ncol(expr_tumor))

## Reorder expression columns to match aligned rows
expr_tumor <- expr_tumor[, aligned$ExprSampleID, drop = FALSE]

## ----------------------------
## 8) Expression transformation
## ----------------------------
## FPKM -> TPM, then log2(TPM + 1)
tpm_tumor <- fpkm_to_tpm(expr_tumor)
log2tpm_tumor <- log2(tpm_tumor + 1)

## Basic filters: remove genes with extremely low expression across tumor samples
## Keep genes with TPM >= 1 in at least 20% of samples
keep_gene <- rowMeans(tpm_tumor >= 1) >= 0.20
tpm_tumor_f <- tpm_tumor[keep_gene, , drop = FALSE]
log2tpm_tumor_f <- log2tpm_tumor[keep_gene, , drop = FALSE]

## ----------------------------
## 9) Save outputs
## ----------------------------
## Save sample alignment table
fwrite(as.data.table(aligned),
       file.path(out_dir, paste0(cohort, "_TumorSample_Clinical_Aligned.tsv")),
       sep = "\t")

## Save TPM and log2(TPM+1)
fwrite(as.data.table(tpm_tumor_f, keep.rownames = "Ensembl"),
       file.path(out_dir, paste0(cohort, "_RNAseq_HTSeqFPKM_to_TPM_Tumor.tsv")),
       sep = "\t")

fwrite(as.data.table(log2tpm_tumor_f, keep.rownames = "Ensembl"),
       file.path(out_dir, paste0(cohort, "_RNAseq_log2TPMplus1_Tumor.tsv")),
       sep = "\t")

## Also save a compact RDS bundle for fast downstream loading
saveRDS(
  list(
    cohort = cohort,
    expr_fpkm_tumor = expr_tumor,
    expr_tpm_tumor = tpm_tumor_f,
    expr_log2tpm_tumor = log2tpm_tumor_f,
    sample_map = aligned
  ),
  file = file.path(out_dir, paste0(cohort, "_Xena_RNAseq_Clinical_Preprocessed.rds"))
)

message("\n=== TCGA/Xena acquisition & preprocessing completed ===")
message("Cohort: ", cohort)
message("Tumor samples aligned: ", nrow(aligned))
message("Genes retained (TPM filter): ", nrow(tpm_tumor_f))
message("Output directory: ", out_dir)
message("Key outputs:")
message("  - ", paste0(cohort, "_TumorSample_Clinical_Aligned.tsv"))
message("  - ", paste0(cohort, "_RNAseq_HTSeqFPKM_to_TPM_Tumor.tsv"))
message("  - ", paste0(cohort, "_RNAseq_log2TPMplus1_Tumor.tsv"))
message("  - ", paste0(cohort, "_Xena_RNAseq_Clinical_Preprocessed.rds"))
