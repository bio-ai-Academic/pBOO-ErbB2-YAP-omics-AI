############################################################
## TCGA-BLCA survival analysis (Kaplan–Meier + log-rank)
##
## Grouping:
##  - ErbB2-YAP axis score (High vs Low)
##
## Input:
##  - results/TCGA/Scores/TCGA-BLCA_PathwayScores_Subtype.tsv   (from script 16)
##  - results/TCGA/Xena/TCGA-BLCA_Xena_RNAseq_Clinical_Preprocessed.rds (from script 15)
##
## Output:
##  - KM plot (PDF)
##  - Log-rank test table (TSV)
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(data.table)
  library(survival)
  library(survminer)
  library(ggplot2)
})

## ----------------------------
## 0) Project paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

score_dir <- file.path(project_dir, "results", "TCGA", "Scores")
xena_dir  <- file.path(project_dir, "results", "TCGA", "Xena")
out_dir   <- file.path(project_dir, "results", "TCGA", "Survival")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cohort <- "TCGA-BLCA"

score_tsv <- file.path(score_dir, paste0(cohort, "_PathwayScores_Subtype.tsv"))
rds_in    <- file.path(xena_dir,  paste0(cohort, "_Xena_RNAseq_Clinical_Preprocessed.rds"))

stopifnot(file.exists(score_tsv))
stopifnot(file.exists(rds_in))

scores <- read_tsv(score_tsv, show_col_types = FALSE) %>%
  mutate(PatientID = as.character(PatientID))

obj <- readRDS(rds_in)
clin <- obj$clinical %>% mutate(PatientID = as.character(PatientID))

## ----------------------------
## 1) Build survival table
## ----------------------------
## Expect clinical includes OS time and OS event indicators.
## In script 15, these typically were standardized to:
##   - OS_time_days
##   - OS_event (1=death, 0=censored)
required_cols <- c("PatientID", "OS_time_days", "OS_event")
missing_cols <- setdiff(required_cols, colnames(clin))
if (length(missing_cols) > 0) {
  stop(
    "Clinical table is missing required columns: ",
    paste(missing_cols, collapse = ", "),
    "\nEnsure script 15 exports OS_time_days and OS_event."
  )
}

surv_df <- scores %>%
  select(PatientID, ErbB2_YAP_Axis_Score, Subtype) %>%
  left_join(clin %>% select(PatientID, OS_time_days, OS_event), by = "PatientID") %>%
  distinct(PatientID, .keep_all = TRUE) %>%
  filter(!is.na(OS_time_days), !is.na(OS_event), !is.na(ErbB2_YAP_Axis_Score)) %>%
  mutate(
    OS_time_months = OS_time_days / 30.4375,
    OS_event = as.integer(OS_event)
  )

if (nrow(surv_df) < 80) {
  warning("The merged survival table has <80 patients after filtering; verify clinical mapping and IDs.")
}

## ----------------------------
## 2) Define High vs Low group by ErbB2-YAP axis score
## ----------------------------
## Default cut: median split (robust and standard for exploratory KM in manuscripts)
cutoff <- median(surv_df$ErbB2_YAP_Axis_Score, na.rm = TRUE)

surv_df <- surv_df %>%
  mutate(
    AxisGroup = ifelse(ErbB2_YAP_Axis_Score >= cutoff, "High", "Low"),
    AxisGroup = factor(AxisGroup, levels = c("Low", "High"))
  )

## ----------------------------
## 3) Kaplan–Meier & log-rank test
## ----------------------------
surv_obj <- Surv(time = surv_df$OS_time_months, event = surv_df$OS_event)

fit <- survfit(surv_obj ~ AxisGroup, data = surv_df)

logrank <- survdiff(surv_obj ~ AxisGroup, data = surv_df)
logrank_p <- 1 - pchisq(logrank$chisq, df = length(logrank$n) - 1)

## HR from Cox (for annotation; still consistent with KM/log-rank)
cox_fit <- coxph(surv_obj ~ AxisGroup, data = surv_df)
cox_sum <- summary(cox_fit)
hr <- unname(cox_sum$coefficients[,"exp(coef)"])[1]
hr_l <- unname(cox_sum$conf.int[,"lower .95"])[1]
hr_u <- unname(cox_sum$conf.int[,"upper .95"])[1]
cox_p <- unname(cox_sum$coefficients[,"Pr(>|z|)"])[1]

res_tbl <- tibble(
  Cohort = cohort,
  Grouping = "ErbB2-YAP axis score (median split)",
  Cutoff = cutoff,
  N_total = nrow(surv_df),
  N_low = sum(surv_df$AxisGroup == "Low"),
  N_high = sum(surv_df$AxisGroup == "High"),
  Logrank_chisq = unname(logrank$chisq),
  Logrank_df = length(logrank$n) - 1,
  Logrank_P = logrank_p,
  Cox_HR_high_vs_low = hr,
  Cox_HR_95CI_low = hr_l,
  Cox_HR_95CI_high = hr_u,
  Cox_P = cox_p
)

fwrite(as.data.table(res_tbl),
       file.path(out_dir, paste0(cohort, "_KM_LogRank_ErbB2YAP_AxisScore.tsv")),
       sep = "\t")

## ----------------------------
## 4) Plot KM curve
## ----------------------------
plot_title <- paste0(cohort, " Overall Survival by ErbB2–YAP Axis Score")
subtitle_txt <- paste0(
  "Cutoff (median) = ", signif(cutoff, 4),
  " | Log-rank P = ", format.pval(logrank_p, digits = 3, eps = 1e-3),
  " | HR = ", sprintf("%.2f", hr), " (", sprintf("%.2f", hr_l), "–", sprintf("%.2f", hr_u), ")"
)

p_km <- ggsurvplot(
  fit,
  data = surv_df,
  risk.table = TRUE,
  pval = FALSE,
  conf.int = FALSE,
  xlab = "Time (months)",
  ylab = "Overall survival probability",
  legend.title = "ErbB2–YAP axis",
  legend.labs = c("Low", "High"),
  surv.median.line = "hv",
  ggtheme = theme_classic(base_size = 13)
)

p_km$plot <- p_km$plot +
  labs(title = plot_title, subtitle = subtitle_txt) +
  theme(
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(size = 11)
  )

## Harmonize risk table style
p_km$table <- p_km$table + theme_classic(base_size = 11)

ggsave(
  filename = file.path(out_dir, paste0(cohort, "_KM_ErbB2YAP_AxisScore_HighLow.pdf")),
  plot = print(p_km),
  width = 7.4, height = 7.2
)

## ----------------------------
## 5) Save analysis-ready table
## ----------------------------
fwrite(as.data.table(surv_df),
       file.path(out_dir, paste0(cohort, "_SurvivalTable_ErbB2YAP_AxisScore.tsv")),
       sep = "\t")

message("\n=== TCGA survival analysis completed ===")
message("Outputs written to: ", out_dir)
message("Key outputs:")
message("  - ", paste0(cohort, "_KM_LogRank_ErbB2YAP_AxisScore.tsv"))
message("  - ", paste0(cohort, "_KM_ErbB2YAP_AxisScore_HighLow.pdf"))
message("  - ", paste0(cohort, "_SurvivalTable_ErbB2YAP_AxisScore.tsv"))
