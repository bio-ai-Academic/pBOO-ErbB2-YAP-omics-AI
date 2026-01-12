############################################################
## Differential Expression Analysis (RNA-seq, limma)
## Comparisons:
##   1) Sham vs pBOO (Primary tumor)
##   2) Sham vs pBOO (Distance / Lung metastasis)
############################################################

suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
  library(data.table)
  library(ggplot2)
  library(pheatmap)
})

## ----------------------------
## 0) Project paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

expr_dir   <- file.path(project_dir, "data", "expression")
output_dir <- file.path(project_dir, "results", "DEG_limma")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

## ----------------------------
## 1) Load expression matrix and sample metadata
## ----------------------------
## Expression matrix:
##   rows   = genes
##   columns= samples
##   values = raw counts or normalized counts (gene-level)
expr_mat <- fread(file.path(expr_dir, "gene_expression_matrix.tsv"))
expr_mat <- as.data.frame(expr_mat)
rownames(expr_mat) <- expr_mat[, 1]
expr_mat <- expr_mat[, -1]

## Sample metadata
## Required columns:
##   sample_id | group | tissue
##   group  : Sham / pBOO
##   tissue : Primary / Distance
meta <- fread(file.path(expr_dir, "sample_metadata.tsv"))
meta <- as.data.frame(meta)

## Ensure correct order
expr_mat <- expr_mat[, meta$sample_id]

stopifnot(
  all(colnames(expr_mat) == meta$sample_id),
  "Sample order mismatch between expression matrix and metadata."
)

## ----------------------------
## 2) Expression filtering (low-count genes)
## ----------------------------
dge <- DGEList(counts = expr_mat)
keep <- filterByExpr(dge, group = interaction(meta$group, meta$tissue))
dge <- dge[keep, , keep.lib.sizes = FALSE]

## ----------------------------
## 3) Normalization and voom transformation
## ----------------------------
dge <- calcNormFactors(dge, method = "TMM")

design <- model.matrix(~ 0 + group + tissue, data = meta)
colnames(design) <- make.names(colnames(design))

v <- voom(dge, design, plot = TRUE)

## ----------------------------
## 4) Linear modeling and contrasts
## ----------------------------
fit <- lmFit(v, design)

## Define contrasts
contrast_matrix <- makeContrasts(
  Primary_pBOO_vs_Sham  = grouppBOO,
  Distance_pBOO_vs_Sham = grouppBOO,
  levels = design
)

## Apply contrasts by tissue stratification
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

## ----------------------------
## 5) Extract DEG results
## ----------------------------
get_deg <- function(fit, coef_name) {
  res <- topTable(
    fit,
    coef = coef_name,
    number = Inf,
    adjust.method = "BH",
    sort.by = "P"
  )
  res$gene <- rownames(res)
  res
}

deg_primary  <- get_deg(fit2, "Primary_pBOO_vs_Sham")
deg_distance <- get_deg(fit2, "Distance_pBOO_vs_Sham")

## Apply thresholds (as in manuscript)
deg_primary_sig <- deg_primary[
  abs(deg_primary$logFC) > 1 & deg_primary$P.Value < 0.05,
]

deg_distance_sig <- deg_distance[
  abs(deg_distance$logFC) > 1 & deg_distance$P.Value < 0.05,
]

## Save DEG tables
fwrite(deg_primary,      file.path(output_dir, "DEG_Primary_all.tsv"),  sep = "\t")
fwrite(deg_primary_sig,  file.path(output_dir, "DEG_Primary_sig.tsv"),  sep = "\t")
fwrite(deg_distance,     file.path(output_dir, "DEG_Distance_all.tsv"), sep = "\t")
fwrite(deg_distance_sig, file.path(output_dir, "DEG_Distance_sig.tsv"), sep = "\t")

## ----------------------------
## 6) Volcano plots
## ----------------------------
plot_volcano <- function(df, title, out_file) {
  df$significance <- "Not significant"
  df$significance[df$logFC > 1 & df$P.Value < 0.05]  <- "Upregulated"
  df$significance[df$logFC < -1 & df$P.Value < 0.05] <- "Downregulated"

  p <- ggplot(df, aes(x = logFC, y = -log10(P.Value))) +
    geom_point(aes(color = significance), alpha = 0.6, size = 1.2) +
    scale_color_manual(values = c(
      "Upregulated" = "#D73027",
      "Downregulated" = "#4575B4",
      "Not significant" = "grey70"
    )) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    labs(title = title, x = "log2 Fold Change", y = "-log10(P value)") +
    theme_classic()

  ggsave(out_file, p, width = 6, height = 5, dpi = 300)
}

plot_volcano(
  deg_primary,
  "Sham vs pBOO (Primary tumor)",
  file.path(output_dir, "Volcano_Primary.png")
)

plot_volcano(
  deg_distance,
  "Sham vs pBOO (Distance / Lung)",
  file.path(output_dir, "Volcano_Distance.png")
)

## ----------------------------
## 7) Heatmap of top DEGs
## ----------------------------
plot_heatmap <- function(expr, deg_df, meta, title, out_file, n_genes = 50) {
  top_genes <- head(deg_df$gene, n_genes)
  mat <- expr[top_genes, ]

  mat <- t(scale(t(mat)))

  annotation_col <- meta[, c("group", "tissue")]
  rownames(annotation_col) <- meta$sample_id

  pheatmap(
    mat,
    annotation_col = annotation_col,
    show_rownames = FALSE,
    fontsize_col = 9,
    main = title,
    filename = out_file,
    width = 8,
    height = 10
  )
}

plot_heatmap(
  v$E,
  deg_primary,
  meta,
  "Top DEGs: Primary tumor",
  file.path(output_dir, "Heatmap_Primary_Top50.png")
)

plot_heatmap(
  v$E,
  deg_distance,
  meta,
  "Top DEGs: Distance (lung metastasis)",
  file.path(output_dir, "Heatmap_Distance_Top50.png")
)

## ----------------------------
## 8) Intersection of Primary and Distance DEGs
## ----------------------------
common_up <- intersect(
  deg_primary_sig$gene[deg_primary_sig$logFC > 1],
  deg_distance_sig$gene[deg_distance_sig$logFC > 1]
)

common_down <- intersect(
  deg_primary_sig$gene[deg_primary_sig$logFC < -1],
  deg_distance_sig$gene[deg_distance_sig$logFC < -1]
)

common_deg <- data.table(
  gene = c(common_up, common_down),
  direction = c(
    rep("Upregulated", length(common_up)),
    rep("Downregulated", length(common_down))
  )
)

fwrite(
  common_deg,
  file.path(output_dir, "DEG_Common_Primary_Distance.tsv"),
  sep = "\t"
)

## ----------------------------
## 9) Summary for downstream enrichment
## ----------------------------
deg_for_enrichment <- common_deg$gene
fwrite(
  data.table(gene = deg_for_enrichment),
  file.path(output_dir, "DEG_for_GO_KEGG.tsv"),
  sep = "\t"
)

message("\n=== DEG analysis completed ===")
message("Results saved in: ", output_dir)
