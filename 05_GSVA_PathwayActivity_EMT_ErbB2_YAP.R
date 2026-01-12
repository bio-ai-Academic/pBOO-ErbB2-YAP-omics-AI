############################################################
## GSVA / ssGSEA pathway activity quantification
## Outputs:
##   - EMT Score
##   - ErbB2/YAP Target Score
##   - Sample-level pathway activity matrix
##   - Group comparisons and correlation analyses
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(GSVA)
  library(ggplot2)
  library(pheatmap)
  library(stringr)
  library(org.Mm.eg.db)
  library(clusterProfiler)
  library(msigdbr)
  library(KEGGREST)
})

## ----------------------------
## 0) Paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

expr_dir   <- file.path(project_dir, "data", "expression")
out_dir    <- file.path(project_dir, "results", "GSVA_PathwayActivity")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

expr_file  <- file.path(expr_dir, "gene_log2cpm_matrix.tsv")
meta_file  <- file.path(expr_dir, "sample_metadata.tsv")

stopifnot(file.exists(expr_file), file.exists(meta_file))

## ----------------------------
## 1) Load expression matrix and metadata
## ----------------------------
## Expression matrix:
##   rows   = gene symbols (mouse)
##   cols   = samples
##   values = log2 CPM (or other log-scale normalized expression)
expr <- fread(expr_file)
expr <- as.data.frame(expr)
rownames(expr) <- expr[, 1]
expr <- expr[, -1, drop = FALSE]

meta <- fread(meta_file)
meta <- as.data.frame(meta)

expr <- expr[, meta$sample_id, drop = FALSE]
stopifnot(all(colnames(expr) == meta$sample_id))

## Ensure numeric matrix
expr_mat <- as.matrix(expr)
mode(expr_mat) <- "numeric"

## ----------------------------
## 2) Build gene sets
## ----------------------------

## 2.1 EMT gene signatures
## (A) Hallmark EMT from MSigDB (mouse)
msig_h <- msigdbr(species = "Mus musculus", category = "H")
emt_hallmark <- msig_h[msig_h$gs_name == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "gene_symbol", drop = TRUE]
emt_hallmark <- unique(emt_hallmark)

## (B) Byers et al. EMT signature (commonly used EMT scoring framework)
## Mouse symbols (core EMT program genes used for continuous EMT scoring)
emt_byers_core <- unique(c(
  "Cdh1","Epcam","Ocln","Krt8","Krt18","Krt19",
  "Vim","Fn1","Zeb1","Zeb2","Snai1","Snai2","Twist1","Twist2",
  "Cdh2","Vcan","Itga5","Itgb1","Mmp2","Mmp9","Col1a1","Col1a2",
  "Col3a1","Sparc","Tgfb1","Tgfb2","Tgfb3","Smad2","Smad3",
  "Cxcl12","Cxcr4","Pten","Klf4","Klf10"
))

emt_gene_set <- unique(c(emt_hallmark, emt_byers_core))

## 2.2 YAP/TAZ conserved signature (Cordenonsi et al.)
msig_c2 <- msigdbr(species = "Mus musculus", category = "C2")
yap_conserved <- msig_c2[msig_c2$gs_name == "CORDENONSI_YAP_CONSERVED_SIGNATURE", "gene_symbol", drop = TRUE]
yap_conserved <- unique(yap_conserved)

## 2.3 ErbB signaling gene set (KEGG REST API, mouse: mmu04012)
## KEGG pathway: ErbB signaling pathway (mmu04012)
kegg_erb <- keggGet("mmu04012")[[1]]
kegg_erb_genes <- kegg_erb$GENE
kegg_erb_symbols <- kegg_erb_genes[seq(1, length(kegg_erb_genes), by = 2)]
kegg_erb_symbols <- sub(";.*$", "", kegg_erb_symbols)
kegg_erb_symbols <- unique(kegg_erb_symbols)

## 2.4 Mechanism-oriented ErbB2–ERK–YAP axis targets (transcriptional outputs)
## These are canonical YAP/TEAD targets frequently used as readouts,
## and are consistent with the manuscript narrative (e.g., Ctgf, Cyr61, Ankrd1)
erb_yap_targets <- unique(c(
  "Erbb2","Mapk1","Mapk3","Yap1","Wwtr1","Tead1","Tead2","Tead3","Tead4",
  "Ctgf","Cyr61","Ankrd1",
  "Amotl2","Birc5","Axl","Itgb2","Vim","Fn1"
))

## 2.5 Final gene set list for GSVA
gene_sets <- list(
  EMT_Signature = emt_gene_set,
  YAP_TAZ_Conserved = yap_conserved,
  ErbB_Signaling_KEGG = kegg_erb_symbols,
  ErbB2_YAP_Targets = erb_yap_targets
)

## Keep only genes present in expression matrix
gene_sets <- lapply(gene_sets, function(gs) intersect(gs, rownames(expr_mat)))

## Drop empty sets
gene_sets <- gene_sets[lengths(gene_sets) >= 10]
stopifnot(length(gene_sets) >= 3)

fwrite(
  data.table(
    gene_set = rep(names(gene_sets), times = lengths(gene_sets)),
    gene = unlist(gene_sets, use.names = FALSE)
  ),
  file.path(out_dir, "GSVA_GeneSets_Used.tsv"),
  sep = "\t"
)

## ----------------------------
## 3) Run ssGSEA and GSVA
## ----------------------------

## ssGSEA scores
ssgsea_scores <- gsva(
  expr = expr_mat,
  gset.idx.list = gene_sets,
  method = "ssgsea",
  kcdf = "Gaussian",
  abs.ranking = TRUE,
  ssgsea.norm = TRUE
)

## GSVA scores
gsva_scores <- gsva(
  expr = expr_mat,
  gset.idx.list = gene_sets,
  method = "gsva",
  kcdf = "Gaussian"
)

## Save matrices
fwrite(
  data.table(feature = rownames(ssgsea_scores), ssgsea_scores, check.names = FALSE),
  file.path(out_dir, "PathwayActivity_ssGSEA.tsv"),
  sep = "\t"
)

fwrite(
  data.table(feature = rownames(gsva_scores), gsva_scores, check.names = FALSE),
  file.path(out_dir, "PathwayActivity_GSVA.tsv"),
  sep = "\t"
)

## ----------------------------
## 4) Define manuscript outputs: EMT Score & ErbB2/YAP Target Score
## ----------------------------
## Use ssGSEA as the primary sample-level activity metric
emt_score <- as.numeric(ssgsea_scores["EMT_Signature", ])
names(emt_score) <- colnames(ssgsea_scores)

erb_yap_score <- as.numeric(ssgsea_scores["ErbB2_YAP_Targets", ])
names(erb_yap_score) <- colnames(ssgsea_scores)

## Also export a compact table
score_tbl <- data.table(
  sample_id = meta$sample_id,
  group = meta$group,
  tissue = meta$tissue,
  EMT_Score = emt_score[meta$sample_id],
  ErbB2_YAP_Target_Score = erb_yap_score[meta$sample_id],
  YAP_TAZ_Conserved = as.numeric(ssgsea_scores["YAP_TAZ_Conserved", meta$sample_id]),
  ErbB_Signaling_KEGG = as.numeric(ssgsea_scores["ErbB_Signaling_KEGG", meta$sample_id])
)

fwrite(score_tbl, file.path(out_dir, "PathwayScores_Compact.tsv"), sep = "\t")

## ----------------------------
## 5) Visualization: heatmap of pathway activity
## ----------------------------
ann_col <- meta[, c("group", "tissue")]
rownames(ann_col) <- meta$sample_id

pheatmap(
  ssgsea_scores[, meta$sample_id, drop = FALSE],
  annotation_col = ann_col,
  fontsize_col = 9,
  main = "Pathway activity (ssGSEA)",
  filename = file.path(out_dir, "Heatmap_PathwayActivity_ssGSEA.png"),
  width = 7.5,
  height = 4.8
)

## ----------------------------
## 6) Group comparisons: boxplots
## ----------------------------
plot_box <- function(df, y, title, out_file) {
  p <- ggplot(df, aes(x = interaction(group, tissue, sep = "_"), y = .data[[y]])) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, alpha = 0.8, size = 2) +
    labs(title = title, x = "Group_Tissue", y = y) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(out_file, p, width = 7.2, height = 4.6, dpi = 300)
}

plot_box(score_tbl, "EMT_Score",
         "EMT Score across groups and tissues (ssGSEA)",
         file.path(out_dir, "Boxplot_EMT_Score.png"))

plot_box(score_tbl, "ErbB2_YAP_Target_Score",
         "ErbB2/YAP Target Score across groups and tissues (ssGSEA)",
         file.path(out_dir, "Boxplot_ErbB2YAP_Target_Score.png"))

## ----------------------------
## 7) Correlation analyses (RNA-level)
## ----------------------------
## Key genes used in the manuscript narrative
key_genes <- c("Erbb2","Mapk1","Yap1","Tead1","Ctgf","Cyr61","Ankrd1")
key_genes <- intersect(key_genes, rownames(expr_mat))
stopifnot(length(key_genes) >= 4)

expr_key <- t(expr_mat[key_genes, meta$sample_id, drop = FALSE])
expr_key <- as.data.frame(expr_key)
expr_key$sample_id <- rownames(expr_key)

corr_df <- merge(score_tbl, expr_key, by = "sample_id", all.x = TRUE)

## EMT score vs ErbB2/YAP target score
p_corr1 <- ggplot(corr_df, aes(x = ErbB2_YAP_Target_Score, y = EMT_Score, color = interaction(group, tissue))) +
  geom_point(size = 2.5, alpha = 0.85) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(title = "Correlation: EMT Score vs ErbB2/YAP Target Score",
       x = "ErbB2/YAP Target Score (ssGSEA)",
       y = "EMT Score (ssGSEA)") +
  theme_classic()

ggsave(file.path(out_dir, "Correlation_EMT_vs_ErbB2YAP.png"),
       p_corr1, width = 6.6, height = 5.2, dpi = 300)

## EMT score vs Erbb2 expression
if ("Erbb2" %in% colnames(corr_df)) {
  p_corr2 <- ggplot(corr_df, aes(x = Erbb2, y = EMT_Score, color = interaction(group, tissue))) +
    geom_point(size = 2.5, alpha = 0.85) +
    geom_smooth(method = "lm", se = FALSE) +
    labs(title = "Correlation: EMT Score vs Erbb2 expression (RNA)",
         x = "Erbb2 expression (log-scale)",
         y = "EMT Score (ssGSEA)") +
    theme_classic()

  ggsave(file.path(out_dir, "Correlation_EMT_vs_Erbb2RNA.png"),
         p_corr2, width = 6.6, height = 5.2, dpi = 300)
}

## Export correlation coefficients
get_cor <- function(x, y) {
  ct <- suppressWarnings(cor.test(x, y, method = "pearson"))
  data.table(
    r = unname(ct$estimate),
    p = ct$p.value
  )
}

corr_out <- rbindlist(list(
  cbind(data.table(pair = "EMT_vs_ErbB2YAP_Target"),
        get_cor(corr_df$ErbB2_YAP_Target_Score, corr_df$EMT_Score)),
  if ("Erbb2" %in% colnames(corr_df)) {
    cbind(data.table(pair = "EMT_vs_Erbb2_RNA"),
          get_cor(corr_df$Erbb2, corr_df$EMT_Score))
  } else NULL
), use.names = TRUE, fill = TRUE)

fwrite(corr_out, file.path(out_dir, "Correlation_Summary.tsv"), sep = "\t")

## ----------------------------
## 8) Export ready-to-merge table for proteomics / AI features
## ----------------------------
## This table can be merged by sample_id with:
##   - protein intensity matrices
##   - phospho-site matrices
##   - AI feature tables
fwrite(score_tbl, file.path(out_dir, "PathwayScores_ForIntegration.tsv"), sep = "\t")

message("\n=== GSVA/ssGSEA pathway activity analysis completed ===")
message("Output directory: ", out_dir)
message("Key outputs: PathwayScores_Compact.tsv, Heatmap_PathwayActivity_ssGSEA.png")
