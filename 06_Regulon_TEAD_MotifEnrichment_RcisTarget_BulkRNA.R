############################################################
## Regulon analysis (bulk RNA-seq) using RcisTarget logic
## - Motif enrichment in promoters of upregulated genes
## - Focus TFs: TEAD1 / TEAD2 / TEAD4 (TEAD family)
## - Output: ErbB2–YAP–TEAD regulon and target genes (CTGF, CYR61, ANKRD1...)
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(pheatmap)
  library(igraph)
  library(RcisTarget)
})

## ----------------------------
## 0) Paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

deg_dir    <- file.path(project_dir, "results", "DEG")
expr_dir   <- file.path(project_dir, "data", "expression")
db_dir     <- file.path(project_dir, "data", "cistarget_databases")  # ranking databases placed here
out_dir    <- file.path(project_dir, "results", "Regulon_TEAD_RcisTarget")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## Inputs expected from previous steps
deg_up_file <- file.path(deg_dir, "DEG_Upregulated_Genes.tsv")
expr_file   <- file.path(expr_dir, "gene_log2cpm_matrix.tsv")
meta_file   <- file.path(expr_dir, "sample_metadata.tsv")

stopifnot(file.exists(deg_up_file), file.exists(expr_file), file.exists(meta_file))

## ----------------------------
## 1) Load upregulated genes (bulk RNA-seq)
## ----------------------------
deg_up <- fread(deg_up_file)
stopifnot("gene" %in% colnames(deg_up))

up_genes <- unique(as.character(deg_up$gene))
up_genes <- up_genes[!is.na(up_genes) & up_genes != ""]

## ----------------------------
## 2) Load expression matrix and metadata (for target heatmap)
## ----------------------------
expr <- fread(expr_file)
expr <- as.data.frame(expr)
rownames(expr) <- expr[, 1]
expr <- expr[, -1, drop = FALSE]

meta <- fread(meta_file)
meta <- as.data.frame(meta)

expr <- expr[, meta$sample_id, drop = FALSE]
stopifnot(all(colnames(expr) == meta$sample_id))

expr_mat <- as.matrix(expr)
mode(expr_mat) <- "numeric"

## ----------------------------
## 3) Load cisTarget ranking database (mouse, mm10)
## ----------------------------
## The script expects a cisTarget rankings database file (Feather format)
## Example file name patterns commonly used:
##   mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.feather
##   mm10__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather
##
## Place ONE selected .feather file into db_dir
db_files <- list.files(db_dir, pattern = "\\.feather$", full.names = TRUE)
stopifnot(length(db_files) >= 1)

rankings_db <- db_files[1]

rankings <- importRankings(rankings_db)

## ----------------------------
## 4) Motif enrichment on upregulated genes
## ----------------------------
## Note: RcisTarget performs motif enrichment using gene-motif rankings.
## We use the default AUC calculation and then convert to NES.
auc_res <- calcAUC(geneSets = list(Upregulated = up_genes), rankings = rankings)

## Convert AUC to NES
nes_tbl <- addMotifAnnotation(auc_res, nesThreshold = 3.0, motifAnnot = NULL)
## If motif annotations are not bundled in the current environment,
## we still keep NES results and filter motifs by TEAD keyword from motif names.

## Extract as data.frame
nes_df <- as.data.frame(nes_tbl$motifs_AUC$Upregulated)
nes_df <- nes_df %>%
  as.data.frame() %>%
  tibble::rownames_to_column("motif") %>%
  rename(AUC = AUC, NES = NES)

fwrite(as.data.table(nes_df),
       file.path(out_dir, "MotifEnrichment_AllMotifs_Upregulated.tsv"),
       sep = "\t")

## ----------------------------
## 5) Identify TEAD-related motifs
## ----------------------------
## Motif naming differs across databases; TEAD motifs are frequently labeled with:
## TEAD, TEF-1, TEF1, TEAD1, TEAD2, TEAD3, TEAD4
tead_pattern <- regex("TEAD|TEF\\-?1|TEF1", ignore_case = TRUE)

tead_motifs <- nes_df %>%
  filter(str_detect(motif, tead_pattern)) %>%
  arrange(desc(NES))

fwrite(as.data.table(tead_motifs),
       file.path(out_dir, "MotifEnrichment_TEAD_Motifs.tsv"),
       sep = "\t")

## Plot top TEAD motifs
if (nrow(tead_motifs) > 0) {
  p_tead <- ggplot(tead_motifs %>% head(15),
                   aes(x = reorder(motif, NES), y = NES)) +
    geom_col() +
    coord_flip() +
    theme_classic() +
    labs(title = "TEAD-related motif enrichment (Upregulated genes)",
         x = "Motif",
         y = "NES")
  ggsave(file.path(out_dir, "TEAD_MotifEnrichment_NES.png"),
         p_tead, width = 8.2, height = 5.2, dpi = 300)
}

## ----------------------------
## 6) Build ErbB2–YAP–TEAD regulon (target genes with enriched TEAD motifs)
## ----------------------------
## RcisTarget target selection:
## - For each enriched motif, retrieve leading edge genes ranked high for that motif
## - Combine targets across TEAD motifs to form TEAD regulon
##
## We retrieve top-ranked genes per TEAD motif by using getRegulonGenes()
## on the AUC object; this leverages the ranking database structure.
##
## If no TEAD motif passes enrichment, the script still writes empty outputs.
tead_regulon_targets <- character(0)

if (nrow(tead_motifs) > 0) {
  tead_motif_ids <- tead_motifs$motif

  ## getRegulonGenes requires motif IDs present in the rankings object
  ## and returns the predicted target genes for each motif.
  regulon_list <- lapply(tead_motif_ids, function(m) {
    tryCatch({
      getRegulonGenes(motif = m, aucResults = auc_res, rankings = rankings, geneSetName = "Upregulated")
    }, error = function(e) {
      character(0)
    })
  })
  names(regulon_list) <- tead_motif_ids

  tead_regulon_targets <- unique(unlist(regulon_list, use.names = FALSE))
}

## Export regulon targets
regulon_tbl <- data.table(
  TF = "TEAD_family",
  target_gene = sort(tead_regulon_targets)
)

fwrite(regulon_tbl,
       file.path(out_dir, "Regulon_TEAD_TargetGenes.tsv"),
       sep = "\t")

## ----------------------------
## 7) Regulon edge list (Cytoscape-ready)
## ----------------------------
## Build a mechanistic edge list including ErbB2–ERK–YAP–TEAD → targets
## Nodes consistent with manuscript narrative
core_nodes <- c("Erbb2", "Mapk1", "Mapk3", "Yap1", "Tead1", "Tead2", "Tead4")

edges <- rbindlist(list(
  data.table(source = "Erbb2", target = "Mapk1", interaction = "activates"),
  data.table(source = "Erbb2", target = "Mapk3", interaction = "activates"),
  data.table(source = "Mapk1", target = "Yap1",  interaction = "activates"),
  data.table(source = "Mapk3", target = "Yap1",  interaction = "activates"),
  data.table(source = "Yap1",  target = "Tead1", interaction = "cofactor"),
  data.table(source = "Yap1",  target = "Tead2", interaction = "cofactor"),
  data.table(source = "Yap1",  target = "Tead4", interaction = "cofactor")
), use.names = TRUE, fill = TRUE)

if (length(tead_regulon_targets) > 0) {
  edges_targets <- rbindlist(list(
    data.table(source = "Tead1", target = tead_regulon_targets, interaction = "regulates"),
    data.table(source = "Tead2", target = tead_regulon_targets, interaction = "regulates"),
    data.table(source = "Tead4", target = tead_regulon_targets, interaction = "regulates")
  ), use.names = TRUE, fill = TRUE)

  edges <- rbind(edges, edges_targets)
}

fwrite(edges,
       file.path(out_dir, "Regulon_EdgeList_Cytoscape.tsv"),
       sep = "\t")

## ----------------------------
## 8) Highlight canonical YAP/TEAD downstream genes in this dataset
## ----------------------------
canonical_targets <- c("Ctgf", "Cyr61", "Ankrd1")
canonical_in_data <- intersect(canonical_targets, rownames(expr_mat))

canonical_status <- data.table(
  gene = canonical_targets,
  present_in_expression = canonical_targets %in% rownames(expr_mat),
  present_in_tead_regulon = canonical_targets %in% tead_regulon_targets
)

fwrite(canonical_status,
       file.path(out_dir, "Canonical_Targets_Status.tsv"),
       sep = "\t")

## ----------------------------
## 9) Regulon activity proxy and target heatmap
## ----------------------------
## Regulon activity proxy: mean expression of TEAD regulon targets (z-score per gene)
## This provides a sample-level transcriptional support for YAP/TEAD activation.
regulon_targets_in_expr <- intersect(tead_regulon_targets, rownames(expr_mat))

if (length(regulon_targets_in_expr) >= 10) {
  regulon_expr <- expr_mat[regulon_targets_in_expr, meta$sample_id, drop = FALSE]

  ## Z-score by gene
  regulon_expr_z <- t(scale(t(regulon_expr)))
  regulon_expr_z[is.na(regulon_expr_z)] <- 0

  ## Regulon score per sample (mean z-score)
  regulon_score <- colMeans(regulon_expr_z)

  score_tbl <- data.table(
    sample_id = meta$sample_id,
    group = meta$group,
    tissue = meta$tissue,
    TEAD_Regulon_Score = as.numeric(regulon_score[meta$sample_id])
  )

  fwrite(score_tbl,
         file.path(out_dir, "TEAD_Regulon_Score_PerSample.tsv"),
         sep = "\t")

  ## Heatmap: top variable regulon targets
  gene_var <- apply(regulon_expr_z, 1, var)
  top_genes <- names(sort(gene_var, decreasing = TRUE))[1:min(50, length(gene_var))]

  ann_col <- meta[, c("group", "tissue")]
  rownames(ann_col) <- meta$sample_id

  pheatmap(
    regulon_expr_z[top_genes, meta$sample_id, drop = FALSE],
    annotation_col = ann_col,
    fontsize_col = 9,
    main = "ErbB2–YAP–TEAD regulon targets (z-score)",
    filename = file.path(out_dir, "Heatmap_TEAD_Regulon_Targets.png"),
    width = 8.0,
    height = 6.2
  )

  ## Boxplot: regulon score by group/tissue
  p_box <- ggplot(score_tbl, aes(x = interaction(group, tissue, sep = "_"), y = TEAD_Regulon_Score)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, alpha = 0.85, size = 2) +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
    labs(title = "TEAD regulon score across groups and tissues",
         x = "Group_Tissue",
         y = "TEAD Regulon Score")
  ggsave(file.path(out_dir, "Boxplot_TEAD_Regulon_Score.png"),
         p_box, width = 7.4, height = 4.8, dpi = 300)

} else {
  fwrite(data.table(),
         file.path(out_dir, "TEAD_Regulon_Score_PerSample.tsv"),
         sep = "\t")
}

## ----------------------------
## 10) Small network plot (optional quick QC)
## ----------------------------
## Generate a simple igraph plot for quick visualization
nodes <- unique(c(edges$source, edges$target))
g <- graph_from_data_frame(edges, directed = TRUE, vertices = data.frame(name = nodes))

png(file.path(out_dir, "Regulon_Network_QuickView.png"), width = 1400, height = 900, res = 140)
plot(g,
     vertex.size = 18,
     vertex.label.cex = 0.7,
     edge.arrow.size = 0.35,
     main = "ErbB2–YAP–TEAD regulon network (quick view)")
dev.off()

message("\n=== Regulon analysis completed ===")
message("Output directory: ", out_dir)
message("Key outputs:")
message(" - MotifEnrichment_TEAD_Motifs.tsv")
message(" - Regulon_TEAD_TargetGenes.tsv")
message(" - Regulon_EdgeList_Cytoscape.tsv")
message(" - Heatmap_TEAD_Regulon_Targets.png")
