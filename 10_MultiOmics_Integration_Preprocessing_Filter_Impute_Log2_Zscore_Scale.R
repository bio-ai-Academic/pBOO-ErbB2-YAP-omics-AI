############################################################
## Multi-omics integration preprocessing
## Data sources:
##  - RNA-seq expression matrix
##  - Proteomics intensity matrix
##  - Phospho-proteomics intensity matrix
##
## Processing steps:
##  1) Missingness filter (remove features with <70% valid values)
##  2) Missing value imputation (down-shifted normal distribution; Perseus-style)
##  3) Log2 transform (for omics requiring it)
##  4) Z-score standardization
##  5) Feature scale unification (StandardScaler-like)
##
## Outputs:
##  - Cleaned & standardized matrices per omics
##  - Integrated feature matrix for AI modeling
##  - Sample metadata aligned to matrices
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
  library(tibble)
  library(matrixStats)
})

## ----------------------------
## 0) Paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

in_dir  <- file.path(project_dir, "results", "MultiOmics", "InputTables")
out_dir <- file.path(project_dir, "results", "MultiOmics", "Preprocessed")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ----------------------------
## 1) Inputs
## ----------------------------
## Required files
##  - sample metadata: SampleID, Group (e.g., Sham, pBOO_primary, pBOO_distance)
##  - matrices: first column = feature ID, remaining columns = SampleIDs
##
## RNA-seq matrix is expected to be numeric expression values already comparable across samples.
## If RNA-seq is raw counts, perform normalization upstream (e.g., DESeq2 / edgeR) and export.
meta_file    <- file.path(in_dir, "SampleMetadata.tsv")
rnaseq_file  <- file.path(in_dir, "RNAseq_ExpressionMatrix.tsv")
prot_file    <- file.path(in_dir, "Proteomics_IntensityMatrix.tsv")
phospho_file <- file.path(in_dir, "PhosphoProteomics_IntensityMatrix.tsv")

stopifnot(file.exists(meta_file))
stopifnot(file.exists(rnaseq_file))
stopifnot(file.exists(prot_file))
stopifnot(file.exists(phospho_file))

meta <- fread(meta_file) %>% as.data.frame()
stopifnot(all(c("SampleID", "Group") %in% colnames(meta)))

meta$SampleID <- as.character(meta$SampleID)
meta$Group <- as.character(meta$Group)

## Enforce unique sample IDs
stopifnot(!anyDuplicated(meta$SampleID))

## ----------------------------
## 2) Helpers
## ----------------------------
read_matrix_tsv <- function(path, feature_col = 1) {
  df <- fread(path) %>% as.data.frame()
  stopifnot(ncol(df) >= 3)
  feat <- df[[feature_col]] %>% as.character()
  df[[feature_col]] <- NULL
  mat <- as.matrix(df)
  storage.mode(mat) <- "numeric"
  rownames(mat) <- feat
  return(mat)
}

## Ensure column order matches metadata
align_to_meta <- function(mat, meta) {
  common <- intersect(colnames(mat), meta$SampleID)
  stopifnot(length(common) >= 3)
  meta2 <- meta %>% filter(SampleID %in% common)
  mat2  <- mat[, meta2$SampleID, drop = FALSE]
  stopifnot(identical(colnames(mat2), meta2$SampleID))
  return(list(mat = mat2, meta = meta2))
}

## Missingness filter:
## remove features with <70% valid values within ANY group
filter_by_valid_rate_per_group <- function(mat, meta, min_valid = 0.70) {
  groups <- unique(meta$Group)
  keep <- rep(TRUE, nrow(mat))
  for (g in groups) {
    idx <- which(meta$Group == g)
    sub <- mat[, idx, drop = FALSE]
    valid_rate <- rowMeans(is.finite(sub) & !is.na(sub))
    keep <- keep & (valid_rate >= min_valid)
  }
  mat[keep, , drop = FALSE]
}

## Perseus-like imputation:
## - assumes missing values are low abundance
## - per sample: draw from N(mean - downshift*sd, (width*sd)^2)
impute_downshift_normal <- function(mat, width = 0.3, downshift = 1.8, seed = 20260109) {
  set.seed(seed)
  mat_imp <- mat

  for (j in seq_len(ncol(mat_imp))) {
    x <- mat_imp[, j]
    ok <- is.finite(x) & !is.na(x)
    if (sum(ok) < 5) next

    mu <- mean(x[ok])
    sdv <- sd(x[ok])
    if (!is.finite(sdv) || sdv == 0) next

    miss <- which(!ok)
    if (length(miss) == 0) next

    fill_mu <- mu - downshift * sdv
    fill_sd <- width * sdv

    mat_imp[miss, j] <- rnorm(length(miss), mean = fill_mu, sd = fill_sd)
  }
  mat_imp
}

## Log2 transform with safe offset for non-positive values
log2_transform_safe <- function(mat, offset = 1e-6) {
  mat2 <- mat
  minv <- suppressWarnings(min(mat2, na.rm = TRUE))
  if (!is.finite(minv)) stop("Matrix contains no finite values.")
  if (minv <= 0) {
    mat2 <- mat2 + abs(minv) + offset
  }
  log2(mat2)
}

## Z-score across samples for each feature (row-wise)
zscore_rows <- function(mat) {
  m <- rowMeans(mat, na.rm = TRUE)
  s <- rowSds(mat, na.rm = TRUE)
  s[s == 0 | !is.finite(s)] <- 1
  (mat - m) / s
}

## StandardScaler-like:
## center and scale each feature across samples (same as row-wise z-score)
standard_scaler_rows <- function(mat) {
  zscore_rows(mat)
}

## Prefix feature IDs to avoid collisions between omics
prefix_rownames <- function(mat, prefix) {
  rownames(mat) <- paste0(prefix, rownames(mat))
  mat
}

## ----------------------------
## 3) Load matrices and align samples
## ----------------------------
rnaseq  <- read_matrix_tsv(rnaseq_file)
prot    <- read_matrix_tsv(prot_file)
phospho <- read_matrix_tsv(phospho_file)

a1 <- align_to_meta(rnaseq, meta); rnaseq  <- a1$mat; meta2 <- a1$meta
a2 <- align_to_meta(prot, meta2);  prot    <- a2$mat; meta2 <- a2$meta
a3 <- align_to_meta(phospho, meta2); phospho <- a3$mat; meta2 <- a3$meta

## Confirm all matrices share identical sample order
stopifnot(identical(colnames(rnaseq), colnames(prot)))
stopifnot(identical(colnames(rnaseq), colnames(phospho)))

## ----------------------------
## 4) Missingness filtering (<70% valid values per group removed)
## ----------------------------
min_valid <- 0.70

rnaseq_f  <- filter_by_valid_rate_per_group(rnaseq, meta2, min_valid = min_valid)
prot_f    <- filter_by_valid_rate_per_group(prot, meta2, min_valid = min_valid)
phospho_f <- filter_by_valid_rate_per_group(phospho, meta2, min_valid = min_valid)

## ----------------------------
## 5) Log2 transform
## ----------------------------
## Proteomics and phospho-proteomics intensities are log2-transformed here.
## RNA-seq matrix may already be log-scale (e.g., log2(TPM+1), VST, rlog).
## If RNA-seq is not log-scale, enable log2_transform_safe.
prot_log    <- log2_transform_safe(prot_f)
phospho_log <- log2_transform_safe(phospho_f)

## RNA-seq path: keep as-is, but enforce numeric finite values
rnaseq_log <- rnaseq_f
storage.mode(rnaseq_log) <- "numeric"

## ----------------------------
## 6) Missing value imputation (down-shift normal)
## ----------------------------
## RNA-seq typically has few missing values; imputation is applied for completeness.
## For proteomics/phospho, this is a critical step.
seed <- 20260109

rnaseq_imp  <- impute_downshift_normal(rnaseq_log,  width = 0.3, downshift = 1.8, seed = seed)
prot_imp    <- impute_downshift_normal(prot_log,    width = 0.3, downshift = 1.8, seed = seed)
phospho_imp <- impute_downshift_normal(phospho_log, width = 0.3, downshift = 1.8, seed = seed)

## ----------------------------
## 7) Z-score standardization and scale unification
## ----------------------------
rnaseq_z  <- standard_scaler_rows(rnaseq_imp)
prot_z    <- standard_scaler_rows(prot_imp)
phospho_z <- standard_scaler_rows(phospho_imp)

## ----------------------------
## 8) Build integrated feature matrix
## ----------------------------
rnaseq_z  <- prefix_rownames(rnaseq_z,  "RNA_")
prot_z    <- prefix_rownames(prot_z,    "PROT_")
phospho_z <- prefix_rownames(phospho_z, "PHOS_")

## Stack features (rows) and keep samples as columns
X <- rbind(rnaseq_z, prot_z, phospho_z)

## Final cleanup: remove any remaining non-finite
ok_rows <- rowMeans(is.finite(X) & !is.na(X)) == 1
X <- X[ok_rows, , drop = FALSE]

stopifnot(nrow(X) > 50)
stopifnot(ncol(X) == nrow(meta2))

## ----------------------------
## 9) Export outputs
## ----------------------------
## Per-omics outputs
fwrite(as.data.table(cbind(feature = rownames(rnaseq_z),  rnaseq_z)),
       file.path(out_dir, "RNAseq_Preprocessed_Zscore.tsv"), sep = "\t")
fwrite(as.data.table(cbind(feature = rownames(prot_z),    prot_z)),
       file.path(out_dir, "Proteomics_Preprocessed_Zscore.tsv"), sep = "\t")
fwrite(as.data.table(cbind(feature = rownames(phospho_z), phospho_z)),
       file.path(out_dir, "PhosphoProteomics_Preprocessed_Zscore.tsv"), sep = "\t")

## Integrated matrix for AI modeling
fwrite(as.data.table(cbind(feature = rownames(X), X)),
       file.path(out_dir, "MultiOmics_Integrated_FeatureMatrix_Zscore.tsv"),
       sep = "\t")

## Metadata aligned to matrix columns
fwrite(as.data.table(meta2),
       file.path(out_dir, "SampleMetadata_Aligned.tsv"),
       sep = "\t")

## Quick QC summary
qc <- data.frame(
  Omics = c("RNAseq", "Proteomics", "PhosphoProteomics", "Integrated"),
  Features = c(nrow(rnaseq_z), nrow(prot_z), nrow(phospho_z), nrow(X)),
  Samples = c(ncol(rnaseq_z), ncol(prot_z), ncol(phospho_z), ncol(X)),
  stringsAsFactors = FALSE
)
fwrite(as.data.table(qc), file.path(out_dir, "Preprocessing_QC_Summary.tsv"), sep = "\t")

message("\n=== Multi-omics preprocessing completed ===")
message("Output directory: ", out_dir)
message("Key output: MultiOmics_Integrated_FeatureMatrix_Zscore.tsv")
