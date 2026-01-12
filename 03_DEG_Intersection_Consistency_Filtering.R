############################################################
## DEG intersection & consistency filtering
## Goal:
##   - Identify consistent DEGs across Primary and Distance
##   - Split into consistently upregulated and downregulated sets
##   - Export final consistent DEG list for downstream analyses
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
  library(ggplot2)
})

## ----------------------------
## 0) Paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

deg_dir    <- file.path(project_dir, "results", "DEG_limma")
output_dir <- file.path(project_dir, "results", "DEG_consistency")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

primary_sig_file  <- file.path(deg_dir, "DEG_Primary_sig.tsv")
distance_sig_file <- file.path(deg_dir, "DEG_Distance_sig.tsv")

stopifnot(file.exists(primary_sig_file), file.exists(distance_sig_file))

## ----------------------------
## 1) Load significant DEGs
## ----------------------------
deg_primary  <- fread(primary_sig_file)
deg_distance <- fread(distance_sig_file)

required_cols <- c("gene", "logFC", "P.Value")
stopifnot(all(required_cols %in% colnames(deg_primary)))
stopifnot(all(required_cols %in% colnames(deg_distance)))

deg_primary[,  gene := as.character(gene)]
deg_distance[, gene := as.character(gene)]

## Ensure unique gene rows (keep the most significant if duplicated)
setorder(deg_primary,  P.Value)
setorder(deg_distance, P.Value)

deg_primary  <- deg_primary[!duplicated(gene)]
deg_distance <- deg_distance[!duplicated(gene)]

## ----------------------------
## 2) Define direction and split sets
## ----------------------------
deg_primary[,  direction := ifelse(logFC > 0, "Up", "Down")]
deg_distance[, direction := ifelse(logFC > 0, "Up", "Down")]

primary_up   <- deg_primary[direction == "Up",   gene]
primary_down <- deg_primary[direction == "Down", gene]

distance_up   <- deg_distance[direction == "Up",   gene]
distance_down <- deg_distance[direction == "Down", gene]

## ----------------------------
## 3) Intersection with consistent direction
## ----------------------------
common_up   <- intersect(primary_up,   distance_up)
common_down <- intersect(primary_down, distance_down)

consistent_genes <- c(common_up, common_down)

consistent_tbl <- rbindlist(list(
  data.table(gene = common_up,   direction = "Up"),
  data.table(gene = common_down, direction = "Down")
), use.names = TRUE)

## Merge stats from both comparisons
deg_primary_small  <- deg_primary[,  .(gene, logFC_primary = logFC, P_primary = P.Value)]
deg_distance_small <- deg_distance[, .(gene, logFC_distance = logFC, P_distance = P.Value)]

consistent_tbl <- merge(consistent_tbl, deg_primary_small,  by = "gene", all.x = TRUE)
consistent_tbl <- merge(consistent_tbl, deg_distance_small, by = "gene", all.x = TRUE)

## Add consistency checks
consistent_tbl[, same_direction := (logFC_primary * logFC_distance) > 0]
stopifnot(all(consistent_tbl$same_direction))

## Sort: Up (descending mean logFC), Down (ascending mean logFC)
consistent_tbl[, mean_logFC := (logFC_primary + logFC_distance) / 2]

consistent_tbl_up   <- consistent_tbl[direction == "Up"][order(-mean_logFC)]
consistent_tbl_down <- consistent_tbl[direction == "Down"][order(mean_logFC)]

consistent_tbl <- rbindlist(list(consistent_tbl_up, consistent_tbl_down), use.names = TRUE)

## ----------------------------
## 4) Summary stats
## ----------------------------
summary_stats <- data.table(
  metric = c(
    "Primary_sig_total",
    "Distance_sig_total",
    "Primary_sig_up",
    "Primary_sig_down",
    "Distance_sig_up",
    "Distance_sig_down",
    "Consistent_up",
    "Consistent_down",
    "Consistent_total"
  ),
  value = c(
    nrow(deg_primary),
    nrow(deg_distance),
    length(primary_up),
    length(primary_down),
    length(distance_up),
    length(distance_down),
    length(common_up),
    length(common_down),
    nrow(consistent_tbl)
  )
)

fwrite(summary_stats, file.path(output_dir, "DEG_Consistency_Summary.tsv"), sep = "\t")
fwrite(consistent_tbl, file.path(output_dir, "DEG_Consistent_Primary_Distance.tsv"), sep = "\t")

## Also export gene-only lists (for enrichment / network)
fwrite(data.table(gene = common_up),
       file.path(output_dir, "DEG_Consistent_Up_Genes.tsv"), sep = "\t")
fwrite(data.table(gene = common_down),
       file.path(output_dir, "DEG_Consistent_Down_Genes.tsv"), sep = "\t")
fwrite(data.table(gene = consistent_tbl$gene),
       file.path(output_dir, "DEG_Consistent_All_Genes.tsv"), sep = "\t")

## ----------------------------
## 5) Venn-like count visualization (bar-style)
## ----------------------------
venn_counts <- data.table(
  set = c("Primary Up", "Distance Up", "Intersection Up",
          "Primary Down", "Distance Down", "Intersection Down"),
  n = c(length(primary_up), length(distance_up), length(common_up),
        length(primary_down), length(distance_down), length(common_down))
)

p_counts <- ggplot(venn_counts, aes(x = set, y = n)) +
  geom_col() +
  coord_flip() +
  labs(title = "DEG overlap with consistent direction", x = NULL, y = "Gene count") +
  theme_classic()

ggsave(file.path(output_dir, "DEG_Consistency_Counts.png"),
       p_counts, width = 8, height = 4.8, dpi = 300)

## ----------------------------
## 6) Concordance plot (logFC Primary vs Distance)
## ----------------------------
all_merge <- merge(
  deg_primary[,  .(gene, logFC_primary = logFC, P_primary = P.Value)],
  deg_distance[, .(gene, logFC_distance = logFC, P_distance = P.Value)],
  by = "gene", all = FALSE
)

all_merge[, label := "Not consistent"]
all_merge[gene %in% common_up,   label := "Consistent Up"]
all_merge[gene %in% common_down, label := "Consistent Down"]

p_concord <- ggplot(all_merge, aes(x = logFC_primary, y = logFC_distance)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(aes(color = label), alpha = 0.7, size = 1.4) +
  labs(
    title = "Concordance of differential expression (Primary vs Distance)",
    x = "log2FC (Primary: pBOO vs Sham)",
    y = "log2FC (Distance: pBOO vs Sham)"
  ) +
  theme_classic()

ggsave(file.path(output_dir, "DEG_Concordance_logFC.png"),
       p_concord, width = 6.5, height = 5.5, dpi = 300)

## ----------------------------
## 7) Export intersecting DEGs with direction as a compact table
## ----------------------------
compact_tbl <- consistent_tbl[, .(
  gene, direction,
  logFC_primary, P_primary,
  logFC_distance, P_distance,
  mean_logFC
)]

fwrite(compact_tbl,
       file.path(output_dir, "DEG_Consistent_Compact.tsv"),
       sep = "\t")

message("\n=== DEG intersection & consistency filtering completed ===")
message("Output directory: ", output_dir)
message("Key file: DEG_Consistent_Primary_Distance.tsv")
