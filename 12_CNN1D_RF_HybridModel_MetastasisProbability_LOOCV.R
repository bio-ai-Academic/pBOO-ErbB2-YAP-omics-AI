############################################################
## Hybrid Modeling: 1D-CNN feature extractor + Random Forest
##
## CNN:
##  - 1D-CNN with 3 convolution blocks (32/64/128 filters, kernel=3)
##  - ReLU activations
##  - Dense(512) with Dropout(0.5)
##  - L2 weight decay (1e-4)
##  - Early stopping (patience=15)
##
## RF:
##  - 100 trees
##  - max_depth = 10
##  - probability output
##
## Input:
##  - Multi-omics feature matrix (features x samples), z-scored
##  - Sample metadata aligned to matrix columns
##
## Output:
##  - Metastasis potential probability score (per sample)
##  - LOOCV predictions and performance metrics
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(stringr)
  library(Matrix)
  library(ranger)
  library(keras)
  library(tensorflow)
})

## ----------------------------
## 0) Paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

in_dir  <- file.path(project_dir, "results", "MultiOmics", "Preprocessed")
out_dir <- file.path(project_dir, "results", "MultiOmics", "AI_CNN_RF")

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
## 3) Feature set: enforce 346 features
## ----------------------------
## If the matrix has >346 features, keep the 346 most variable features across samples.
## If it has exactly 346, it is used as-is.
## If it has fewer than 346, stop to avoid silent mismatch.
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

## Transpose to samples x features
X_samp <- t(X)  # n x p
storage.mode(X_samp) <- "numeric"

## No NA/Inf
stopifnot(all(is.finite(X_samp)))

## ----------------------------
## 4) Utilities
## ----------------------------
auc_fast <- function(y_true, y_score) {
  o <- order(y_score, decreasing = TRUE)
  y_true <- y_true[o]
  pos <- sum(y_true == 1)
  neg <- sum(y_true == 0)
  if (pos == 0 || neg == 0) return(NA_real_)
  tpr <- cumsum(y_true == 1) / pos
  fpr <- cumsum(y_true == 0) / neg
  sum((fpr[-1] - fpr[-length(fpr)]) * (tpr[-1] + tpr[-length(tpr)]) / 2)
}

metrics_from_probs <- function(y_true, prob, thr = 0.5) {
  pred <- ifelse(prob >= thr, 1L, 0L)
  tp <- sum(pred == 1L & y_true == 1L)
  tn <- sum(pred == 0L & y_true == 0L)
  fp <- sum(pred == 1L & y_true == 0L)
  fn <- sum(pred == 0L & y_true == 1L)

  acc <- (tp + tn) / max(1, (tp + tn + fp + fn))
  rec <- tp / max(1, (tp + fn))
  prec <- tp / max(1, (tp + fp))
  f1 <- if ((prec + rec) == 0) 0 else (2 * prec * rec) / (prec + rec)

  list(accuracy = acc, recall = rec, precision = prec, f1 = f1)
}

## Isotonic regression calibration
## Fit on training set, apply to test probabilities.
calibrate_isotonic <- function(p_train, y_train, p_test) {
  ord <- order(p_train)
  x <- p_train[ord]
  yy <- y_train[ord]
  iso <- isoreg(x, yy)
  yhat <- iso$yf
  ## map p_test to calibrated by linear interpolation
  approx(x = x, y = yhat, xout = p_test, rule = 2)$y
}

## Create 1D-CNN model (feature vector treated as 1D signal)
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

  ## Penultimate embedding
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

  list(model = model)
}

extract_embedding_model <- function(trained_model) {
  keras_model(
    inputs = trained_model$input,
    outputs = get_layer(trained_model, "embedding")$output
  )
}

to_cnn_array <- function(x_mat) {
  ## x_mat: n x p
  array(as.numeric(x_mat), dim = c(nrow(x_mat), ncol(x_mat), 1))
}

## ----------------------------
## 5) LOOCV: CNN embeddings + RF probability
## ----------------------------
set.seed(20260109)

n <- nrow(X_samp)
p <- ncol(X_samp)

pred_prob_raw <- rep(NA_real_, n)
pred_prob_cal <- rep(NA_real_, n)

## Store per-fold RF feature importance optionally
fold_info <- vector("list", n)

for (i in seq_len(n)) {
  test_idx <- i
  train_idx <- setdiff(seq_len(n), test_idx)

  X_train <- X_samp[train_idx, , drop = FALSE]
  y_train <- y[train_idx]
  X_test  <- X_samp[test_idx, , drop = FALSE]
  y_test  <- y[test_idx]

  ## CNN inputs
  xtr <- to_cnn_array(X_train)
  xte <- to_cnn_array(X_test)

  ## Build + train CNN
  cnn_obj <- build_cnn1d(p = p, l2 = 1e-4, lr = 1e-3, dropout = 0.5)
  cnn <- cnn_obj$model

  callbacks_list <- list(
    callback_early_stopping(
      monitor = "val_loss",
      patience = 15,
      restore_best_weights = TRUE
    )
  )

  history <- cnn %>% fit(
    x = xtr,
    y = as.numeric(y_train),
    epochs = 200,
    batch_size = 8,
    validation_split = 0.2,
    callbacks = callbacks_list,
    verbose = 0
  )

  ## Extract embeddings
  emb_model <- extract_embedding_model(cnn)
  emb_train <- predict(emb_model, xtr, verbose = 0)
  emb_test  <- predict(emb_model, xte, verbose = 0)

  emb_train <- as.matrix(emb_train)
  emb_test  <- as.matrix(emb_test)

  ## Combine CNN embeddings with original features for RF decision layer
  ## (RF uses both non-linear representation and direct molecular signals)
  rf_train <- cbind(emb_train, X_train)
  rf_test  <- cbind(emb_test,  X_test)

  rf_train_df <- as.data.frame(rf_train)
  rf_train_df$Label <- factor(y_train, levels = c(0, 1))

  rf_test_df <- as.data.frame(rf_test)

  ## RF classifier
  rf_fit <- ranger(
    Label ~ .,
    data = rf_train_df,
    num.trees = 100,
    max.depth = 10,
    probability = TRUE,
    importance = "impurity",
    seed = 20260109
  )

  ## Predict probability of class "1"
  pr <- predict(rf_fit, rf_test_df)$predictions
  prob1 <- as.numeric(pr[, "1"])
  pred_prob_raw[test_idx] <- prob1

  ## Calibrate with isotonic regression using training predictions
  pr_train <- predict(rf_fit, rf_train_df)$predictions
  p_train_1 <- as.numeric(pr_train[, "1"])
  prob1_cal <- calibrate_isotonic(p_train_1, y_train, prob1)
  pred_prob_cal[test_idx] <- prob1_cal

  fold_info[[i]] <- list(
    fold = i,
    test_sample = meta$SampleID[test_idx],
    test_group = meta$Group[test_idx],
    test_label = y_test,
    raw_prob = prob1,
    calibrated_prob = prob1_cal
  )

  ## release session objects aggressively to avoid GPU/TF memory bloat
  k_clear_session()
}

## ----------------------------
## 6) Performance
## ----------------------------
auc_raw <- auc_fast(y, pred_prob_raw)
auc_cal <- auc_fast(y, pred_prob_cal)

m_raw <- metrics_from_probs(y, pred_prob_raw, thr = 0.5)
m_cal <- metrics_from_probs(y, pred_prob_cal, thr = 0.5)

perf <- data.frame(
  Metric = c("AUC", "Accuracy", "Recall", "Precision", "F1"),
  Raw = c(auc_raw, m_raw$accuracy, m_raw$recall, m_raw$precision, m_raw$f1),
  Calibrated = c(auc_cal, m_cal$accuracy, m_cal$recall, m_cal$precision, m_cal$f1),
  stringsAsFactors = FALSE
)

## Metastasis probability score:
## use calibrated probabilities as the final score
score_df <- data.frame(
  SampleID = meta$SampleID,
  Group = meta$Group,
  MetastasisLabel = y,
  MetastasisProbability_Raw = pred_prob_raw,
  MetastasisProbability = pred_prob_cal,
  stringsAsFactors = FALSE
)

## ----------------------------
## 7) Export
## ----------------------------
fwrite(as.data.table(score_df),
       file.path(out_dir, "MetastasisPotential_ProbabilityScores_LOOCV.tsv"),
       sep = "\t")

fwrite(as.data.table(perf),
       file.path(out_dir, "HybridModel_Performance_LOOCV.tsv"),
       sep = "\t")

## Save fold details
fold_tbl <- rbindlist(lapply(fold_info, as.data.frame), fill = TRUE)
fwrite(fold_tbl,
       file.path(out_dir, "LOOCV_FoldDetails.tsv"),
       sep = "\t")

message("\n=== CNN + RF hybrid modeling (LOOCV) completed ===")
message("Output directory: ", out_dir)
message("Key output: MetastasisPotential_ProbabilityScores_LOOCV.tsv")
message("AUC (calibrated): ", signif(auc_cal, 4))
