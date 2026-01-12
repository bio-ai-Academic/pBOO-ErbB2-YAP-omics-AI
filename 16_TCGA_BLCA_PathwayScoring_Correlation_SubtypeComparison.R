############################################################
## TCGA-BLCA pathway scoring & correlation analysis
##
## Method:
##  - GSVA / ssGSEA
##
## Scores:
##  - ErbB2-YAP axis score
##  - EMT score
##
## Statistics:
##  - Pearson correlation
##  - Subtype comparison (Basal vs Luminal)
##
## Inputs (from script 15):
##  - results/TCGA/Xena/TCGA-BLCA_Xena_RNAseq_Clinical_Preprocessed.rds
##
## Outputs:
##  - Score table, correlation results
##  - Boxplots, scatter plot
############################################################

suppressPackageStartupMessages({
  library(GSVA)
  library(GSEABase)
  library(msigdbr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(data.table)
  library(ggplot2)
  library(ggpubr)
  library(matrixStats)
})

## ----------------------------
## 0) Project paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)
in_dir <- file.path(project_dir, "results", "TCGA", "Xena")
out_dir <- file.path(project_dir, "results", "TCGA", "Scores")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cohort <- "TCGA-BLCA"
rds_in <- file.path(in_dir, paste0(cohort, "_Xena_RNAseq_Clinical_Preprocessed.rds"))
stopifnot(file.exists(rds_in))

obj <- readRDS(rds_in)
expr_log2tpm <- obj$expr_log2tpm_tumor
sample_map <- obj$sample_map

stopifnot(is.matrix(expr_log2tpm))
stopifnot(ncol(expr_log2tpm) == nrow(sample_map))

## ----------------------------
## 1) Map Ensembl -> gene symbols using msigdbr reference
##    (keeps only genes that can be mapped)
## ----------------------------
## msigdbr provides SYMBOL-level gene sets; for TCGA expression we map to SYMBOL
msig_h <- msigdbr(species = "Homo sapiens", category = "H") %>%
  select(gs_name, gene_symbol) %>%
  distinct()

## Build a conservative Ensembl->Symbol map using MSigDB gene universe + common symbol list
## If your expression matrix is Ensembl IDs, you should provide an external mapping.
## Here we use a robust fallback: convert rownames already being Ensembl to a SYMBOL-like table is not possible
## without mapping; therefore we require that expression rownames are gene symbols or provide a mapping file.
is_ensembl <- mean(grepl("^ENSG", rownames(expr_log2tpm))) > 0.5
if (is_ensembl) {
  stop(
    "Expression rownames look like Ensembl IDs. Provide an Ensembl-to-SYMBOL mapping table and merge it here.\n",
    "Recommended: use biomaRt/AnnotationDbi mapping in a separate script and save a SYMBOL-level matrix."
  )
}

expr_sym <- expr_log2tpm
expr_sym <- expr_sym[!duplicated(rownames(expr_sym)), , drop = FALSE]

## Keep only genes present in MSigDB hallmark universe to stabilize scoring
hallmark_universe <- unique(msig_h$gene_symbol)
keep_rows <- rownames(expr_sym) %in% hallmark_universe
expr_sym <- expr_sym[keep_rows, , drop = FALSE]

## ----------------------------
## 2) Define gene signatures
## ----------------------------

## EMT: MSigDB Hallmark EMT
emt_genes <- msigdbr(species = "Homo sapiens", category = "H") %>%
  filter(gs_name == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION") %>%
  pull(gene_symbol) %>% unique()

## YAP/TAZ conserved signature: use MSigDB (if available) by keyword search
## Common naming patterns: "CORDENONSI_YAP_CONSERVED_SIGNATURE" etc.
yap_candidates <- msigdbr(species = "Homo sapiens") %>%
  filter(str_detect(gs_name, regex("YAP", ignore_case = TRUE))) %>%
  distinct(gs_name) %>%
  arrange(gs_name) %>%
  pull(gs_name)

if (length(yap_candidates) == 0) {
  stop("No YAP-related gene sets were found in msigdbr. Please update msigdbr package or provide a custom GMT.")
}

## Prefer the conserved signature if present
yap_set_name <- yap_candidates[str_detect(yap_candidates, regex("CONSERV", ignore_case = TRUE))][1]
if (is.na(yap_set_name) || is.null(yap_set_name)) {
  yap_set_name <- yap_candidates[1]
}

yap_genes <- msigdbr(species = "Homo sapiens") %>%
  filter(gs_name == yap_set_name) %>%
  pull(gene_symbol) %>% unique()

## ErbB2 signaling: construct a focused ErbB2-YAP axis gene set
## (Mechanism-driven set: ERBB2/MAPK + YAP-TEAD targets and core EMT drivers)
erbB2_yap_axis_genes <- c(
  ## receptor / adaptor
  "ERBB2","EGFR","GRB2","SHC1","ERBB3",
  ## MAPK cascade
  "MAPK1","MAPK3","RAF1","BRAF","MAP2K1","MAP2K2","SOS1","SOS2",
  ## YAP/TEAD core
  "YAP1","WWTR1","TEAD1","TEAD2","TEAD3","TEAD4",
  ## canonical YAP/TEAD targets
  "CTGF","CYR61","ANKRD1","AMOTL2","AREG","BIRC5",
  ## EMT-associated effectors frequently co-activated with this axis
  "VIM","SNAI1","SNAI2","TWIST1","ZEB1","ZEB2","CDH2","FN1"
) %>% unique()

## Keep genes present in the expression matrix
emt_genes <- intersect(emt_genes, rownames(expr_sym))
yap_genes <- intersect(yap_genes, rownames(expr_sym))
erbB2_yap_axis_genes <- intersect(erbB2_yap_axis_genes, rownames(expr_sym))

if (length(emt_genes) < 20) stop("EMT gene set overlap is too small for stable scoring.")
if (length(yap_genes) < 15) stop("YAP/TAZ gene set overlap is too small for stable scoring.")
if (length(erbB2_yap_axis_genes) < 15) stop("ErbB2-YAP axis gene set overlap is too small for stable scoring.")

gene_sets <- list(
  EMT_SCORE = emt_genes,
  YAP_TAZ_CONSERVED = yap_genes,
  ERBB2_YAP_AXIS = erbB2_yap_axis_genes
)

## ----------------------------
## 3) ssGSEA scoring (GSVA framework)
## ----------------------------
## GSVA expects expression matrix: genes x samples
set.seed(123)

ssgsea_scores <- gsva(
  expr = expr_sym,
  gset.idx.list = gene_sets,
  method = "ssgsea",
  ssgsea.norm = TRUE,
  kcdf = "Gaussian",
  mx.diff = TRUE,
  parallel.sz = 1,
  verbose = FALSE
)

stopifnot(all(colnames(ssgsea_scores) == sample_map$ExprSampleID))

score_df <- as.data.frame(t(ssgsea_scores)) %>%
  rownames_to_column("ExprSampleID") %>%
  left_join(sample_map, by = "ExprSampleID") %>%
  mutate(
    EMT_Score = EMT_SCORE,
    ErbB2_YAP_Axis_Score = ERBB2_YAP_AXIS,
    YAP_TAZ_Score = YAP_TAZ_CONSERVED
  )

## ----------------------------
## 4) Molecular subtype (Basal vs Luminal)
##    Simple subtype assignment using marker-based scoring:
##    - Basal markers: KRT5, KRT6A, KRT14, TP63
##    - Luminal markers: GATA3, FOXA1, KRT20, PPARG
## ----------------------------
basal_markers <- intersect(c("KRT5","KRT6A","KRT14","TP63"), rownames(expr_sym))
luminal_markers <- intersect(c("GATA3","FOXA1","KRT20","PPARG"), rownames(expr_sym))

if (length(basal_markers) < 2 || length(luminal_markers) < 2) {
  stop("Subtype marker overlap is insufficient. Please ensure SYMBOL-level expression includes marker genes.")
}

basal_score <- colMeans(expr_sym[basal_markers, , drop = FALSE], na.rm = TRUE)
luminal_score <- colMeans(expr_sym[luminal_markers, , drop = FALSE], na.rm = TRUE)

subtype_df <- tibble(
  ExprSampleID = colnames(expr_sym),
  BasalMarkerScore = as.numeric(basal_score),
  LuminalMarkerScore = as.numeric(luminal_score)
) %>%
  mutate(
    Subtype = ifelse(BasalMarkerScore > LuminalMarkerScore, "Basal", "Luminal")
  )

score_df <- score_df %>%
  left_join(subtype_df, by = "ExprSampleID")

## ----------------------------
## 5) Correlation analysis (Pearson)
## ----------------------------
cor_res1 <- cor.test(score_df$ErbB2_YAP_Axis_Score, score_df$EMT_Score, method = "pearson")
cor_res2 <- cor.test(score_df$YAP_TAZ_Score, score_df$EMT_Score, method = "pearson")
cor_res3 <- cor.test(score_df$ErbB2_YAP_Axis_Score, score_df$YAP_TAZ_Score, method = "pearson")

cor_table <- tibble(
  Pair = c("ErbB2-YAP axis vs EMT", "YAP/TAZ vs EMT", "ErbB2-YAP axis vs YAP/TAZ"),
  Pearson_r = c(unname(cor_res1$estimate), unname(cor_res2$estimate), unname(cor_res3$estimate)),
  P_value = c(cor_res1$p.value, cor_res2$p.value, cor_res3$p.value),
  N = c(cor_res1$parameter + 2, cor_res2$parameter + 2, cor_res3$parameter + 2)
)

fwrite(as.data.table(cor_table),
       file.path(out_dir, paste0(cohort, "_PathwayScore_PearsonCorrelation.tsv")),
       sep = "\t")

## ----------------------------
## 6) Subtype comparison (Basal vs Luminal)
## ----------------------------
## Use Wilcoxon rank-sum by default (robust); also provide t-test results.
subtype_stats <- score_df %>%
  filter(Subtype %in% c("Basal","Luminal")) %>%
  group_by(Subtype) %>%
  summarise(
    n = n(),
    EMT_mean = mean(EMT_Score, na.rm = TRUE),
    EMT_sd = sd(EMT_Score, na.rm = TRUE),
    Axis_mean = mean(ErbB2_YAP_Axis_Score, na.rm = TRUE),
    Axis_sd = sd(ErbB2_YAP_Axis_Score, na.rm = TRUE),
    .groups = "drop"
  )

wil_emt <- wilcox.test(EMT_Score ~ Subtype, data = score_df)
wil_axis <- wilcox.test(ErbB2_YAP_Axis_Score ~ Subtype, data = score_df)
wil_yap <- wilcox.test(YAP_TAZ_Score ~ Subtype, data = score_df)

tt_emt <- t.test(EMT_Score ~ Subtype, data = score_df)
tt_axis <- t.test(ErbB2_YAP_Axis_Score ~ Subtype, data = score_df)
tt_yap <- t.test(YAP_TAZ_Score ~ Subtype, data = score_df)

subtype_test_table <- tibble(
  Score = c("EMT_Score", "ErbB2_YAP_Axis_Score", "YAP_TAZ_Score"),
  Wilcoxon_P = c(wil_emt$p.value, wil_axis$p.value, wil_yap$p.value),
  Ttest_P = c(tt_emt$p.value, tt_axis$p.value, tt_yap$p.value),
  Basal_n = sum(score_df$Subtype == "Basal", na.rm = TRUE),
  Luminal_n = sum(score_df$Subtype == "Luminal", na.rm = TRUE)
)

fwrite(as.data.table(subtype_stats),
       file.path(out_dir, paste0(cohort, "_Subtype_SummaryStats.tsv")),
       sep = "\t")

fwrite(as.data.table(subtype_test_table),
       file.path(out_dir, paste0(cohort, "_Subtype_Comparison_Pvalues.tsv")),
       sep = "\t")

## ----------------------------
## 7) Visualization
## ----------------------------

## Scatter: ErbB2-YAP axis vs EMT
p_scatter <- ggplot(score_df, aes(x = ErbB2_YAP_Axis_Score, y = EMT_Score)) +
  geom_point(size = 1.6, alpha = 0.75) +
  geom_smooth(method = "lm", se = TRUE) +
  stat_cor(method = "pearson", label.x.npc = "left", label.y.npc = "top") +
  theme_classic(base_size = 13) +
  labs(
    x = "ErbB2-YAP axis score (ssGSEA)",
    y = "EMT score (ssGSEA)",
    title = paste0(cohort, ": ErbB2-YAP axis vs EMT")
  )

ggsave(
  filename = file.path(out_dir, paste0(cohort, "_Scatter_ErbB2YAP_vs_EMT.pdf")),
  plot = p_scatter, width = 6.2, height = 5.2
)

## Boxplots: Basal vs Luminal
score_long <- score_df %>%
  filter(Subtype %in% c("Basal","Luminal")) %>%
  select(ExprSampleID, Subtype, EMT_Score, ErbB2_YAP_Axis_Score, YAP_TAZ_Score) %>%
  pivot_longer(cols = c(EMT_Score, ErbB2_YAP_Axis_Score, YAP_TAZ_Score),
               names_to = "ScoreName", values_to = "ScoreValue")

p_box <- ggplot(score_long, aes(x = Subtype, y = ScoreValue)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.18, size = 1.1, alpha = 0.55) +
  facet_wrap(~ ScoreName, scales = "free_y", ncol = 1) +
  stat_compare_means(method = "wilcox.test", label = "p.format") +
  theme_classic(base_size = 13) +
  labs(
    x = "Molecular subtype",
    y = "Score (ssGSEA)",
    title = paste0(cohort, ": Basal vs Luminal comparison")
  )

ggsave(
  filename = file.path(out_dir, paste0(cohort, "_Boxplot_Subtype_Scores.pdf")),
  plot = p_box, width = 6.8, height = 8.2
)

## Save final score table
score_out <- score_df %>%
  select(
    ExprSampleID, PatientID, Subtype,
    EMT_Score, ErbB2_YAP_Axis_Score, YAP_TAZ_Score,
    BasalMarkerScore, LuminalMarkerScore
  )

fwrite(as.data.table(score_out),
       file.path(out_dir, paste0(cohort, "_PathwayScores_Subtype.tsv")),
       sep = "\t")

message("\n=== TCGA-BLCA pathway scoring & association analysis completed ===")
message("Outputs written to: ", out_dir)
message("Key outputs:")
message("  - ", paste0(cohort, "_PathwayScores_Subtype.tsv"))
message("  - ", paste0(cohort, "_PathwayScore_PearsonCorrelation.tsv"))
message("  - ", paste0(cohort, "_Subtype_Comparison_Pvalues.tsv"))
message("  - ", paste0(cohort, "_Scatter_ErbB2YAP_vs_EMT.pdf"))
message("  - ", paste0(cohort, "_Boxplot_Subtype_Scores.pdf"))
message("YAP gene set used: ", yap_set_name)
