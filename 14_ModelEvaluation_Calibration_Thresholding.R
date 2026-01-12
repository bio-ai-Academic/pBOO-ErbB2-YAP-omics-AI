############################################################
## Model evaluation & calibration for CNN + RF hybrid model
##
## Validation:
##  - LOOCV
##  - 10-fold cross-validation
##
## Metrics:
##  - Accuracy, Recall, F1-score, AUC
##
## Calibration:
##  - Isotonic regression
##  - Brier score
##
## Thresholding:
##  - ROC + Youden index (cutoff ~ 0.8)
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(pROC)
  library(ranger)
  library(keras)
  library(tensorflow)
})

## ----------------------------
## 0) Paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

in_dir  <- file.path(project_dir, "results", "MultiOmics", "Preprocessed")
out_dir <- file.path(project_dir, "results", "MultiOmics", "AI_Evaluation_Calibration")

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

## Label definition:
## 1 = metastatic (pBOO_distance)
## 0 = non-metastatic (Sham + pBOO_primary)
y <- ifelse(meta$Group %in% c("pBOO_distance", "Distance", "Metastasis", "pBOO_metastasis"), 1, 0)
y <- as.integer(y)
stopifnot(length(y) == ncol(X))
stopifnot(all(y %in% c(0L, 1L)))

## Enforce 346 features (omics block)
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

X_omics <- t(X)  ## samples x features
storage.mode(X_omics) <- "numeric"
stopifnot(all(is.finite(X_omics)))

## ----------------------------
## 2) Utility functions
## ----------------------------
set_global_seed <- function(seed = 20260109) {
  set.seed(seed)
  tensorflow::set_random_seed(seed)
}

to_cnn_array <- function(x_mat) {
  array(as.numeric(x_mat), dim = c(nrow(x_mat), ncol(x_mat), 1))
}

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

get_embedding_model <- function(trained_model) {
  keras_model(
    inputs = trained_model$input,
    outputs = get_layer(trained_model, "embedding")$output
  )
}

train_cnn_and_get_embeddings <- function(X_train, y_train, X_test,
                                         epochs = 300, batch_size = 8,
                                         val_split = 0.2, patience = 15,
                                         seed = 20260109) {
  set_global_seed(seed)

  p <- ncol(X_train)
  cnn <- build_cnn1d(p = p, l2 = 1e-4, lr = 1e-3, dropout = 0.5)

  cb <- list(
    callback_early_stopping(monitor = "val_loss", patience = patience, restore_best_weights = TRUE)
  )

  x_tr <- to_cnn_array(X_train)
  x_te <- to_cnn_array(X_test)

  cnn %>% fit(
    x = x_tr,
    y = as.numeric(y_train),
    epochs = epochs,
    batch_size = batch_size,
    validation_split = val_split,
    callbacks = cb,
    verbose = 0
  )

  emb_model <- get_embedding_model(cnn)
  emb_tr <- predict(emb_model, x_tr, verbose = 0) %>% as.matrix()
  emb_te <- predict(emb_model, x_te, verbose = 0) %>% as.matrix()

  k_clear_session()

  list(emb_train = emb_tr, emb_test = emb_te)
}

train_rf_and_predict <- function(emb_train, X_train, y_train,
                                 emb_test, X_test,
                                 num_trees = 100, max_depth = 10,
                                 seed = 20260109) {
  set.seed(seed)

  Xrf_tr <- cbind(emb_train, X_train)
  Xrf_te <- cbind(emb_test,  X_test)

  colnames(Xrf_tr) <- c(
    paste0("CNN_", sprintf("%03d", seq_len(ncol(emb_train)))),
    colnames(X_train)
  )
  colnames(Xrf_te) <- colnames(Xrf_tr)

  df_tr <- as.data.frame(Xrf_tr)
  df_tr$Label <- factor(y_train, levels = c(0, 1))

  rf <- ranger(
    Label ~ .,
    data = df_tr,
    num.trees = num_trees,
    max.depth = max_depth,
    probability = TRUE,
    importance = "impurity",
    seed = seed
  )

  pr <- predict(rf, data = as.data.frame(Xrf_te))$predictions
  as.numeric(pr[, "1"])
}

calc_metrics <- function(y_true, p_prob, threshold) {
  y_pred <- ifelse(p_prob >= threshold, 1L, 0L)

  tp <- sum(y_pred == 1L & y_true == 1L)
  tn <- sum(y_pred == 0L & y_true == 0L)
  fp <- sum(y_pred == 1L & y_true == 0L)
  fn <- sum(y_pred == 0L & y_true == 1L)

  accuracy <- (tp + tn) / (tp + tn + fp + fn)
  recall   <- ifelse((tp + fn) == 0, NA_real_, tp / (tp + fn))
  precision<- ifelse((tp + fp) == 0, NA_real_, tp / (tp + fp))
  f1       <- ifelse(is.na(precision) | is.na(recall) | (precision + recall) == 0,
                     NA_real_, 2 * precision * recall / (precision + recall))

  roc_obj <- suppressWarnings(pROC::roc(y_true, p_prob, quiet = TRUE, direction = "<"))
  auc_val <- as.numeric(pROC::auc(roc_obj))

  tibble(
    Threshold = threshold,
    Accuracy = accuracy,
    Recall = recall,
    F1 = f1,
    AUC = auc_val,
    TP = tp, TN = tn, FP = fp, FN = fn
  )
}

youden_threshold <- function(y_true, p_prob) {
  roc_obj <- suppressWarnings(pROC::roc(y_true, p_prob, quiet = TRUE, direction = "<"))
  best <- pROC::coords(roc_obj, x = "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"))
  list(
    roc = roc_obj,
    threshold = as.numeric(best["threshold"]),
    sensitivity = as.numeric(best["sensitivity"]),
    specificity = as.numeric(best["specificity"])
  )
}

## Isotonic regression calibration: fit on (p, y) then map p -> p_cal
isotonic_fit <- function(p, y) {
  stopifnot(length(p) == length(y))
  ord <- order(p)
  p_s <- p[ord]
  y_s <- y[ord]

  iso <- isoreg(p_s, y_s)  ## base R isotonic regression

  ## piecewise constant fit values at sorted p
  fit_s <- iso$yf

  ## mapping function from raw p to calibrated p
  f_map <- function(p_new) {
    approx(x = p_s, y = fit_s, xout = p_new,
           method = "linear", rule = 2, ties = "ordered")$y
  }

  list(p_sorted = p_s, y_sorted = y_s, fit_sorted = fit_s, map = f_map)
}

brier_score <- function(p, y) {
  mean((p - y)^2)
}

make_calibration_table <- function(p, y, n_bins = 10) {
  df <- tibble(p = p, y = y) %>%
    mutate(bin = ntile(p, n_bins)) %>%
    group_by(bin) %>%
    summarise(
      n = n(),
      p_mean = mean(p),
      y_mean = mean(y),
      .groups = "drop"
    )
  df
}

## ----------------------------
## 3) 10-fold cross-validation
## ----------------------------
set_global_seed(20260109)

n <- nrow(X_omics)
k <- 10

fold_id <- sample(rep(seq_len(k), length.out = n))
cv_pred <- rep(NA_real_, n)

for (fold in seq_len(k)) {
  idx_te <- which(fold_id == fold)
  idx_tr <- setdiff(seq_len(n), idx_te)

  X_tr <- X_omics[idx_tr, , drop = FALSE]
  y_tr <- y[idx_tr]
  X_te <- X_omics[idx_te, , drop = FALSE]

  emb <- train_cnn_and_get_embeddings(
    X_train = X_tr, y_train = y_tr, X_test = X_te,
    epochs = 300, batch_size = 8, val_split = 0.2, patience = 15,
    seed = 20260109 + fold
  )

  p_te <- train_rf_and_predict(
    emb_train = emb$emb_train, X_train = X_tr, y_train = y_tr,
    emb_test  = emb$emb_test,  X_test  = X_te,
    num_trees = 100, max_depth = 10,
    seed = 20260109 + fold
  )

  cv_pred[idx_te] <- p_te
}

stopifnot(all(is.finite(cv_pred)))

cv10_youden <- youden_threshold(y, cv_pred)
cv10_thr <- cv10_youden$threshold

cv10_metrics_raw <- calc_metrics(y, cv_pred, threshold = cv10_thr)

## Calibration on full CV predictions (mechanism-aligned probability correction)
iso_cv10 <- isotonic_fit(cv_pred, y)
cv_pred_cal <- iso_cv10$map(cv_pred)

cv10_brier_raw <- brier_score(cv_pred, y)
cv10_brier_cal <- brier_score(cv_pred_cal, y)

cv10_metrics_cal <- calc_metrics(y, cv_pred_cal, threshold = cv10_thr)

## Save prediction table
cv10_tbl <- tibble(
  SampleID = meta$SampleID,
  Group = meta$Group,
  Label = y,
  Prob_Raw = cv_pred,
  Prob_Isotonic = cv_pred_cal
)

fwrite(as.data.table(cv10_tbl),
       file.path(out_dir, "CV10_Predictions_Raw_Isotonic.tsv"),
       sep = "\t")

## Save summary metrics
cv10_summary <- bind_rows(
  cv10_metrics_raw %>% mutate(Mode = "CV10_Raw"),
  cv10_metrics_cal %>% mutate(Mode = "CV10_Isotonic")
) %>%
  mutate(
    YoudenThreshold = cv10_thr,
    YoudenSensitivity = cv10_youden$sensitivity,
    YoudenSpecificity = cv10_youden$specificity,
    Brier_Raw = cv10_brier_raw,
    Brier_Isotonic = cv10_brier_cal
  )

fwrite(as.data.table(cv10_summary),
       file.path(out_dir, "CV10_Metrics_AUC_Youden_Brier.tsv"),
       sep = "\t")

## Plots: ROC (raw) + calibration curves (raw vs isotonic)
p_roc_cv10 <- ggplot() +
  geom_line(aes(x = 1 - cv10_youden$roc$specificities, y = cv10_youden$roc$sensitivities)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(
    title = "10-fold CV ROC",
    x = "False Positive Rate (1 - Specificity)",
    y = "True Positive Rate (Sensitivity)"
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(out_dir, "CV10_ROC.png"), p_roc_cv10, width = 6.5, height = 5.0, dpi = 300)

cal_raw_tbl <- make_calibration_table(cv_pred, y, n_bins = 10) %>% mutate(Type = "Raw")
cal_cal_tbl <- make_calibration_table(cv_pred_cal, y, n_bins = 10) %>% mutate(Type = "Isotonic")
cal_tbl <- bind_rows(cal_raw_tbl, cal_cal_tbl)

p_cal_cv10 <- ggplot(cal_tbl, aes(x = p_mean, y = y_mean, shape = Type)) +
  geom_point(size = 2.5) +
  geom_line(aes(linetype = Type)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(
    title = "10-fold CV Calibration (Reliability)",
    x = "Mean predicted probability",
    y = "Observed event fraction"
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(out_dir, "CV10_Calibration_Raw_vs_Isotonic.png"),
       p_cal_cv10, width = 6.8, height = 5.2, dpi = 300)

## ----------------------------
## 4) LOOCV
## ----------------------------
set_global_seed(20260109)

loo_pred <- rep(NA_real_, n)

for (i in seq_len(n)) {
  idx_te <- i
  idx_tr <- setdiff(seq_len(n), idx_te)

  X_tr <- X_omics[idx_tr, , drop = FALSE]
  y_tr <- y[idx_tr]
  X_te <- X_omics[idx_te, , drop = FALSE]

  emb <- train_cnn_and_get_embeddings(
    X_train = X_tr, y_train = y_tr, X_test = X_te,
    epochs = 300, batch_size = 8, val_split = 0.2, patience = 15,
    seed = 20260109 + i
  )

  p_te <- train_rf_and_predict(
    emb_train = emb$emb_train, X_train = X_tr, y_train = y_tr,
    emb_test  = emb$emb_test,  X_test  = X_te,
    num_trees = 100, max_depth = 10,
    seed = 20260109 + i
  )

  loo_pred[i] <- p_te[1]
}

stopifnot(all(is.finite(loo_pred)))

loo_youden <- youden_threshold(y, loo_pred)
loo_thr <- loo_youden$threshold

loo_metrics_raw <- calc_metrics(y, loo_pred, threshold = loo_thr)

iso_loo <- isotonic_fit(loo_pred, y)
loo_pred_cal <- iso_loo$map(loo_pred)

loo_brier_raw <- brier_score(loo_pred, y)
loo_brier_cal <- brier_score(loo_pred_cal, y)

loo_metrics_cal <- calc_metrics(y, loo_pred_cal, threshold = loo_thr)

loo_tbl <- tibble(
  SampleID = meta$SampleID,
  Group = meta$Group,
  Label = y,
  Prob_Raw = loo_pred,
  Prob_Isotonic = loo_pred_cal
)

fwrite(as.data.table(loo_tbl),
       file.path(out_dir, "LOOCV_Predictions_Raw_Isotonic.tsv"),
       sep = "\t")

loo_summary <- bind_rows(
  loo_metrics_raw %>% mutate(Mode = "LOOCV_Raw"),
  loo_metrics_cal %>% mutate(Mode = "LOOCV_Isotonic")
) %>%
  mutate(
    YoudenThreshold = loo_thr,
    YoudenSensitivity = loo_youden$sensitivity,
    YoudenSpecificity = loo_youden$specificity,
    Brier_Raw = loo_brier_raw,
    Brier_Isotonic = loo_brier_cal
  )

fwrite(as.data.table(loo_summary),
       file.path(out_dir, "LOOCV_Metrics_AUC_Youden_Brier.tsv"),
       sep = "\t")

p_roc_loo <- ggplot() +
  geom_line(aes(x = 1 - loo_youden$roc$specificities, y = loo_youden$roc$sensitivities)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(
    title = "LOOCV ROC",
    x = "False Positive Rate (1 - Specificity)",
    y = "True Positive Rate (Sensitivity)"
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(out_dir, "LOOCV_ROC.png"), p_roc_loo, width = 6.5, height = 5.0, dpi = 300)

cal_raw_tbl_loo <- make_calibration_table(loo_pred, y, n_bins = 10) %>% mutate(Type = "Raw")
cal_cal_tbl_loo <- make_calibration_table(loo_pred_cal, y, n_bins = 10) %>% mutate(Type = "Isotonic")
cal_tbl_loo <- bind_rows(cal_raw_tbl_loo, cal_cal_tbl_loo)

p_cal_loo <- ggplot(cal_tbl_loo, aes(x = p_mean, y = y_mean, shape = Type)) +
  geom_point(size = 2.5) +
  geom_line(aes(linetype = Type)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(
    title = "LOOCV Calibration (Reliability)",
    x = "Mean predicted probability",
    y = "Observed event fraction"
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(out_dir, "LOOCV_Calibration_Raw_vs_Isotonic.png"),
       p_cal_loo, width = 6.8, height = 5.2, dpi = 300)

## ----------------------------
## 5) Unified report table (CV10 + LOOCV)
## ----------------------------
report_tbl <- bind_rows(cv10_summary, loo_summary) %>%
  select(Mode, Threshold, Accuracy, Recall, F1, AUC,
         YoudenThreshold, YoudenSensitivity, YoudenSpecificity,
         Brier_Raw, Brier_Isotonic)

fwrite(as.data.table(report_tbl),
       file.path(out_dir, "Evaluation_Report_CV10_LOOCV.tsv"),
       sep = "\t")

## ----------------------------
## 6) Export the "cutoff approx 0.8" statement-friendly value
## ----------------------------
cutoff_tbl <- tibble(
  Source = c("CV10_Youden", "LOOCV_Youden"),
  Threshold = c(cv10_thr, loo_thr),
  Threshold_Rounded_1dp = round(c(cv10_thr, loo_thr), 1),
  Threshold_Rounded_2dp = round(c(cv10_thr, loo_thr), 2)
)

fwrite(as.data.table(cutoff_tbl),
       file.path(out_dir, "Youden_Cutoffs_Rounded.tsv"),
       sep = "\t")

message("\n=== Model evaluation & calibration completed ===")
message("Output directory: ", out_dir)
message("Key outputs:")
message("  - Evaluation_Report_CV10_LOOCV.tsv")
message("  - CV10_Metrics_AUC_Youden_Brier.tsv")
message("  - LOOCV_Metrics_AUC_Youden_Brier.tsv")
message("  - Youden_Cutoffs_Rounded.tsv")
message("Key plots:")
message("  - CV10_ROC.png, LOOCV_ROC.png")
message("  - CV10_Calibration_Raw_vs_Isotonic.png, LOOCV_Calibration_Raw_vs_Isotonic.png")
