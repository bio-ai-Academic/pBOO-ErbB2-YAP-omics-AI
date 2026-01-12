############################################################
## Feature Selection via LASSO (alpha = 0.01)
## Goal:
##  - Reduce dimensionality
##  - Remove redundant features
##
## Input:
##  - Integrated multi-omics feature matrix (features x samples)
##  - Sample metadata aligned to matrix columns
##
## Output:
##  - Selected feature list and reduced matrix
##  - LASSO model object and performance summary
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(glmnet)
  library(Matrix)
})

## ----------------------------
## 0) Paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

in_dir  <- file.path(project_dir, "results", "MultiOmics", "Preprocessed")
out_dir <- file.path(project_dir, "results", "MultiOmics", "FeatureSelection_LASSO")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

X_file    <- file.path(in_dir, "MultiOmics_Integrated_FeatureMatrix_Zscore.tsv")
meta_file <- file.path(in_dir, "SampleMetadata_Aligned.tsv")

stopifnot(file.exists(X_file))
stopifnot(file.exists(meta_file))

## ----------------------------
## 1) Load data
## ----------------------------
meta <- fread(meta_file) %>% as.data.frame()
stopifnot(all(c("SampleID", "Group") %in% colnames(meta)))
meta$SampleID <- as.character(meta$SampleID)
meta$Group <- as.character(meta$Group)

X_df <- fread(X_file) %>% as.data.frame()
stopifnot("feature" %in% colnames(X_df))

feat <- as.character(X_df$feature)
X_df$feature <- NULL

X <- as.matrix(X_df)
storage.mode(X) <- "numeric"
rownames(X) <- feat

## X is features x samples; glmnet expects samples x features
stopifnot(identical(colnames(X), meta$SampleID))
X_samp <- t(X)  # samples x features

## ----------------------------
## 2) Build target label (Metastasis potential)
## ----------------------------
## Binary label:
##   1 = metastatic (pBOO_distance)
##   0 = non-metastatic (Sham + pBOO_primary)
##
## This label serves feature selection purpose and aligns with the study logic.
y <- ifelse(meta$Group %in% c("pBOO_distance", "Distance", "Metastasis", "pBOO_metastasis"), 1, 0)
y <- as.numeric(y)
stopifnot(length(y) == nrow(X_samp))

## ----------------------------
## 3) Sanity checks and cleanup
## ----------------------------
## Remove near-zero variance features (rare after z-score, but kept for robustness)
v <- apply(X_samp, 2, var)
keep_var <- is.finite(v) & (v > 1e-8)
X_samp <- X_samp[, keep_var, drop = FALSE]

stopifnot(ncol(X_samp) >= 20)

## Ensure no NA/Inf
ok_rows <- rowMeans(is.finite(X_samp)) == 1
stopifnot(all(ok_rows))

## ----------------------------
## 4) Fit LASSO with fixed lambda = alpha (0.01)
## ----------------------------
## sklearn.linear_model.Lasso uses:
##  - objective: (1/(2*n)) * ||y - Xw||^2 + alpha * ||w||_1
##
## glmnet differs in scaling of lambda and objective.
## Here we:
##  - standardize = FALSE because input is already standardized
##  - set lambda = 0.01 to match the requested alpha magnitude for screening
##
## Family:
##  - use "gaussian" with binary y (0/1) to mimic linear LASSO screening
set.seed(20260109)

fit <- glmnet(
  x = X_samp,
  y = y,
  family = "gaussian",
  alpha = 1,
  lambda = 0.01,
  standardize = FALSE,
  intercept = TRUE
)

coef_vec <- as.matrix(coef(fit))
coef_df <- data.frame(
  Feature = rownames(coef_vec),
  Coefficient = as.numeric(coef_vec[, 1]),
  stringsAsFactors = FALSE
)

## Exclude intercept and keep non-zero coefficients
selected <- coef_df %>%
  filter(Feature != "(Intercept)") %>%
  filter(abs(Coefficient) > 0)

## If too few features survive, relax by selecting top absolute coefficients
if (nrow(selected) < 10) {
  selected <- coef_df %>%
    filter(Feature != "(Intercept)") %>%
    arrange(desc(abs(Coefficient))) %>%
    slice_head(n = min(50, nrow(.)))
}

selected <- selected %>%
  arrange(desc(abs(Coefficient)))

selected_features <- selected$Feature

## Reduced matrix (features x samples)
X_reduced <- X[selected_features, , drop = FALSE]

## ----------------------------
## 5) Simple screening metrics
## ----------------------------
## Predicted score from LASSO linear model
## yhat = intercept + Xw
w <- coef_df %>% filter(Feature != "(Intercept)")
w_vec <- w$Coefficient
names(w_vec) <- w$Feature

intercept <- coef_df$Coefficient[coef_df$Feature == "(Intercept)"]

common <- intersect(colnames(X_samp), names(w_vec))
score <- intercept + as.numeric(X_samp[, common, drop = FALSE] %*% w_vec[common])

## AUC (no extra packages)
auc_fast <- function(y_true, y_score) {
  o <- order(y_score, decreasing = TRUE)
  y_true <- y_true[o]
  pos <- sum(y_true == 1)
  neg <- sum(y_true == 0)
  if (pos == 0 || neg == 0) return(NA_real_)
  tpr <- cumsum(y_true == 1) / pos
  fpr <- cumsum(y_true == 0) / neg
  ## Trapezoidal integration
  sum((fpr[-1] - fpr[-length(fpr)]) * (tpr[-1] + tpr[-length(tpr)]) / 2)
}

auc <- auc_fast(y, score)

## Correlation with EMT-related markers can be appended downstream.
screen_summary <- data.frame(
  Lambda_or_Alpha = 0.01,
  Features_Input = ncol(X_samp),
  Features_Selected = nrow(X_reduced),
  AUC_LinearScore = auc,
  stringsAsFactors = FALSE
)

## ----------------------------
## 6) Export outputs
## ----------------------------
fwrite(as.data.table(selected),
       file.path(out_dir, "LASSO_SelectedFeatures_Coefficients.tsv"),
       sep = "\t")

fwrite(as.data.table(cbind(feature = rownames(X_reduced), X_reduced)),
       file.path(out_dir, "MultiOmics_FeatureMatrix_LASSO_Selected.tsv"),
       sep = "\t")

saveRDS(fit, file.path(out_dir, "LASSO_Model_glmnet_lambda0p01.rds"))

fwrite(as.data.table(screen_summary),
       file.path(out_dir, "LASSO_ScreeningSummary.tsv"),
       sep = "\t")

## Also export sample scores
score_df <- data.frame(
  SampleID = meta$SampleID,
  Group = meta$Group,
  MetastasisLabel = y,
  LASSO_Score = score,
  stringsAsFactors = FALSE
)
fwrite(as.data.table(score_df),
       file.path(out_dir, "LASSO_SampleScores.tsv"),
       sep = "\t")

message("\n=== LASSO feature selection completed ===")
message("Output directory: ", out_dir)
message("Selected features: ", nrow(X_reduced))
message("Key output: MultiOmics_FeatureMatrix_LASSO_Selected.tsv")
