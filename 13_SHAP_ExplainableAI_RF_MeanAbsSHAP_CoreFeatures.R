############################################################
## Explainable AI (SHAP) for the RF decision layer
##
## Goals:
##  - Compute SHAP values (fastshap) for RF probability output
##  - Rank features by mean(|SHAP|)
##  - Identify core features: ErbB2, p-ERK, p-YAP, N-cadherin
##  - Use as mechanism-oriented feature screening
##
## Inputs:
##  - Multi-omics feature matrix (z-scored), features x samples
##  - Sample metadata aligned to matrix columns
##
## Outputs:
##  - SHAP matrix (samples x features)
##  - Feature importance table: mean(|SHAP|)
##  - Ranked core feature list (cutoff > 0.2)
##  - Plots: long-tail curve + top feature barplot
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(ranger)
  library(fastshap)
  library(keras)
  library(tensorflow)
})

## ----------------------------
## 0) Paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

in_dir  <- file.path(project_dir, "results", "MultiOmics", "Preprocessed")
out_dir <- file.path(project_dir, "results", "MultiOmics", "AI_SHAP")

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

stopifnot(identical(colnames(X), meta$SampleID))

## ----------------------------
## 2) Define label
## ----------------------------
## 1 = metastatic (pBOO_distance)
## 0 = non-metastatic (Sham + pBOO_primary)
y <- ifelse(meta$Group %in% c("pBOO_distance", "Distance", "Metastasis", "pBOO_metastasis"), 1, 0)
y <- as.integer(y)
stopifnot(length(y) == ncol(X))
stopifnot(all(y %in% c(0L, 1L)))

## ----------------------------
## 3) Feature set: enforce 346 features for the omics block
## ----------------------------
p_target <- 346L
if (nrow(X) > p_target) {
  v <- apply(X, 1, var)
  v[!is.finite(v)] <- 0
  keep <- names(sort(v, decreasing = TRUE))[seq_len(p_target)]
  X <- X[keep, , drop = FALSE]
} else if (nrow(X) < p_target) {
  stop("Input feature matrix has fewer than 346 features.")
}
stopifnot(nrow(X) == p_target)

## samples x features (omics)
X_omics <- t(X)
storage.mode(X_omics) <- "numeric"
stopifnot(all(is.finite(X_omics)))

## ----------------------------
## 4) Build and train CNN to extract embeddings (full cohort)
## ----------------------------
set.seed(20260109)
tensorflow::set_random_seed(20260109)

build_cnn1d <- function(p, l2 = 1e-4, lr = 1e-3, dropout = 0.5) {
  k_clear_session()

  inp <- layer_input(shape = c(p, 1), name = "input_signal")

  x <- inp %>%
    layer_conv_1d(filters = 32, kernel_size = 3, padding = "same",
                  kernel_regularizer = regularizer_l2(l2)) %>%
    layer_activation("relu") %>%
    layer_max_pooling_1d(pool_size = 2)

  x <- x %>%
    layer_conv_1d(filters = 64, kernel_size = 3, padding = "same",
                  kernel_regularizer = regularizer_l2(l2)) %>%
    layer_activation("relu") %>%
    layer_max_pooling_1d(pool_size = 2)

  x <- x %>%
    layer_conv_1d(filters = 128, kernel_size = 3, padding = "same",
                  kernel_regularizer = regularizer_l2(l2)) %>%
    layer_activation("relu") %>%
    layer_global_average_pooling_1d()

  emb <- x %>%
    layer_dense(units = 512, activation = "relu",
                kernel_regularizer = regularizer_l2(l2),
                name = "embedding") %>%
    layer_dropout(rate = dropout)

  out <- emb %>%
    layer_dense(units = 1, activation = "sigmoid", name = "prob")

  model <- keras_model(inputs = inp, outputs = out)

  model %>% compile(
    optimizer = optimizer_adam(learning_rate = lr),
    loss = "binary_crossentropy",
    metrics = c("accuracy")
  )
  model
}

extract_embedding_model <- function(trained_model) {
  keras_model(
    inputs = trained_model$input,
    outputs = get_layer(trained_model, "embedding")$output
  )
}

to_cnn_array <- function(x_mat) {
  array(as.numeric(x_mat), dim = c(nrow(x_mat), ncol(x_mat), 1))
}

p <- ncol(X_omics)
x_all <- to_cnn_array(X_omics)

cnn <- build_cnn1d(p = p, l2 = 1e-4, lr = 1e-3, dropout = 0.5)

callbacks_list <- list(
  callback_early_stopping(
    monitor = "val_loss",
    patience = 15,
    restore_best_weights = TRUE
  )
)

history <- cnn %>% fit(
  x = x_all,
  y = as.numeric(y),
  epochs = 300,
  batch_size = 8,
  validation_split = 0.2,
  callbacks = callbacks_list,
  verbose = 0
)

emb_model <- extract_embedding_model(cnn)
emb_all <- predict(emb_model, x_all, verbose = 0)
emb_all <- as.matrix(emb_all)
stopifnot(nrow(emb_all) == nrow(X_omics))
stopifnot(ncol(emb_all) == 512)

## ----------------------------
## 5) Train RF decision layer on (embeddings + omics)
## ----------------------------
X_rf <- cbind(emb_all, X_omics)

## Create stable feature names
colnames(X_rf) <- c(
  paste0("CNN_", sprintf("%03d", seq_len(ncol(emb_all)))),
  colnames(X_omics)
)

rf_df <- as.data.frame(X_rf)
rf_df$Label <- factor(y, levels = c(0, 1))

rf_fit <- ranger(
  Label ~ .,
  data = rf_df,
  num.trees = 100,
  max.depth = 10,
  probability = TRUE,
  importance = "impurity",
  seed = 20260109
)

## ----------------------------
## 6) SHAP (fastshap) for RF
## ----------------------------
## Predict function for fastshap: return P(Label==1)
pred_fun <- function(object, newdata) {
  pr <- predict(object, data = newdata)$predictions
  as.numeric(pr[, "1"])
}

## Explanatory data (without label column)
X_explain <- rf_df %>% dplyr::select(-Label)

## SHAP on the full cohort (mechanism-oriented importance)
## nsim controls Monte Carlo accuracy; increase if needed.
nsim <- 600

set.seed(20260109)
shap_mat <- fastshap::explain(
  object = rf_fit,
  X = X_explain,
  pred_wrapper = pred_fun,
  nsim = nsim,
  adjust = TRUE,
  .parallel = FALSE
)

## shap_mat: n_samples x n_features
stopifnot(nrow(shap_mat) == nrow(X_explain))
stopifnot(ncol(shap_mat) == ncol(X_explain))

## ----------------------------
## 7) Mean(|SHAP|) importance and core features
## ----------------------------
mean_abs_shap <- apply(shap_mat, 2, function(z) mean(abs(z), na.rm = TRUE))
imp_tbl <- tibble(
  Feature = names(mean_abs_shap),
  MeanAbsSHAP = as.numeric(mean_abs_shap)
) %>%
  arrange(desc(MeanAbsSHAP)) %>%
  mutate(Rank = row_number())

## Core-feature check (case-insensitive matching to support naming variants)
core_patterns <- c("^Erbb2$", "^ErbB2$", "Erbb2", "ErbB2",
                   "p-ERK", "pERK", "Mapk1", "ERK",
                   "p-YAP", "pYAP", "Yap1", "YAP",
                   "N-cadherin", "Cdh2", "CDH2")

imp_tbl <- imp_tbl %>%
  mutate(CoreFlag = ifelse(str_detect(Feature, regex(paste(core_patterns, collapse = "|"), ignore_case = TRUE)),
                           "Core", "Other"))

## Cutoff selection (as described): MeanAbsSHAP > 0.2
cutoff <- 0.2
core_set_tbl <- imp_tbl %>% filter(MeanAbsSHAP > cutoff)

## ----------------------------
## 8) Exports
## ----------------------------
## SHAP matrix (large): write as tsv with sample IDs
shap_out <- as.data.frame(shap_mat)
shap_out <- cbind(SampleID = meta$SampleID, Group = meta$Group, Label = y, shap_out)

fwrite(as.data.table(shap_out),
       file.path(out_dir, "SHAP_Matrix_RF_Probability.tsv"),
       sep = "\t")

fwrite(as.data.table(imp_tbl),
       file.path(out_dir, "SHAP_FeatureImportance_MeanAbs.tsv"),
       sep = "\t")

fwrite(as.data.table(core_set_tbl),
       file.path(out_dir, "SHAP_CoreFeatureSet_Cutoff_0p2.tsv"),
       sep = "\t")

## ----------------------------
## 9) Plots
## ----------------------------
## 9.1 Long-tail curve of mean(|SHAP|)
p1 <- ggplot(imp_tbl, aes(x = Rank, y = MeanAbsSHAP)) +
  geom_line() +
  geom_hline(yintercept = cutoff, linetype = "dashed") +
  labs(
    title = "Feature importance long-tail (mean absolute SHAP)",
    x = "Rank (descending)",
    y = "Mean(|SHAP|)"
  ) +
  theme_bw(base_size = 12)

ggsave(
  filename = file.path(out_dir, "SHAP_LongTailCurve_MeanAbs.png"),
  plot = p1,
  width = 7.5, height = 5.0, dpi = 300
)

## 9.2 Top features barplot
top_k <- 30
top_tbl <- imp_tbl %>% slice_head(n = top_k) %>%
  mutate(Feature = factor(Feature, levels = rev(Feature)))

p2 <- ggplot(top_tbl, aes(x = Feature, y = MeanAbsSHAP)) +
  geom_col() +
  coord_flip() +
  labs(
    title = paste0("Top ", top_k, " features by mean(|SHAP|)"),
    x = NULL,
    y = "Mean(|SHAP|)"
  ) +
  theme_bw(base_size = 12)

ggsave(
  filename = file.path(out_dir, paste0("SHAP_Top", top_k, "_MeanAbs.png")),
  plot = p2,
  width = 8.5, height = 7.0, dpi = 300
)

## 9.3 Core feature highlighting (if present)
core_view <- imp_tbl %>%
  filter(CoreFlag == "Core") %>%
  slice_head(n = 50)

fwrite(as.data.table(core_view),
       file.path(out_dir, "SHAP_CoreFeature_Checklist.tsv"),
       sep = "\t")

message("\n=== SHAP Explainable AI completed ===")
message("Output directory: ", out_dir)
message("Main tables:")
message("  - SHAP_FeatureImportance_MeanAbs.tsv")
message("  - SHAP_CoreFeatureSet_Cutoff_0p2.tsv")
message("Main plots:")
message("  - SHAP_LongTailCurve_MeanAbs.png")
message("  - SHAP_Top30_MeanAbs.png")

## optional: clear session
k_clear_session()
