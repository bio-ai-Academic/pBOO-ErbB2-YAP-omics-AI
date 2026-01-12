############################################################
## Proteomics differential analysis (MaxQuant proteinGroups)
## - MaxQuant v1.6.17 output: proteinGroups.txt
## - Differential proteins (DEPs): |log2FC| > 1, P < 0.05, FDR < 0.01
## - Preprocessing: remove contaminants/reverse/only-by-site
## - Normalization: median normalization on log2(LFQ)
## - Missing value imputation: left-shifted normal (Perseus-like)
## - Statistics: limma
## - Intersection: DEGs ∩ DEPs (consistent direction)
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
  library(tibble)
  library(limma)
  library(ggplot2)
  library(VennDiagram)
  library(grid)
})

## ----------------------------
## 0) Paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

mq_dir   <- file.path(project_dir, "data", "proteomics", "maxquant")
deg_dir  <- file.path(project_dir, "results", "DEG")
out_dir  <- file.path(project_dir, "results", "Proteomics_DEPs")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

protein_groups_file <- file.path(mq_dir, "proteinGroups.txt")
sample_map_file     <- file.path(mq_dir, "proteomics_sample_map.tsv")

deg_primary_file    <- file.path(deg_dir, "DEG_Primary_Shams_vs_pBOO.tsv")
deg_distance_file   <- file.path(deg_dir, "DEG_Distance_Shams_vs_pBOO.tsv")

stopifnot(file.exists(protein_groups_file),
          file.exists(sample_map_file),
          file.exists(deg_primary_file),
          file.exists(deg_distance_file))

## ----------------------------
## 1) Load MaxQuant proteinGroups and sample map
## ----------------------------
pg <- fread(protein_groups_file, sep = "\t", header = TRUE, data.table = FALSE, quote = "")

sample_map <- fread(sample_map_file)
sample_map <- as.data.frame(sample_map)

stopifnot(all(c("mq_sample", "sample_id", "group", "tissue") %in% colnames(sample_map)))

## group: Sham / pBOO (or Sham / Metastasis etc.)
## tissue: Primary / Distance (e.g., Lung metastasis)
sample_map$group  <- as.factor(sample_map$group)
sample_map$tissue <- as.factor(sample_map$tissue)

## ----------------------------
## 2) Filter proteinGroups (remove artifacts)
## ----------------------------
## MaxQuant columns commonly used:
## - "Reverse", "Potential contaminant", "Only identified by site"
## Keep proteins with valid gene names or protein IDs
col_reverse <- intersect(c("Reverse"), colnames(pg))
col_contam  <- intersect(c("Potential contaminant"), colnames(pg))
col_site    <- intersect(c("Only identified by site"), colnames(pg))

if (length(col_reverse) == 1) pg <- pg[is.na(pg[[col_reverse]]) | pg[[col_reverse]] != "+", ]
if (length(col_contam)  == 1) pg <- pg[is.na(pg[[col_contam]])  | pg[[col_contam]]  != "+", ]
if (length(col_site)    == 1) pg <- pg[is.na(pg[[col_site]])    | pg[[col_site]]    != "+", ]

## Define identifiers
id_col <- if ("Majority protein IDs" %in% colnames(pg)) "Majority protein IDs" else colnames(pg)[1]
gene_col <- if ("Gene names" %in% colnames(pg)) "Gene names" else NA_character_

pg$protein_id <- pg[[id_col]]
pg$gene_name  <- if (!is.na(gene_col)) pg[[gene_col]] else NA_character_

## Keep rows with at least protein IDs
pg <- pg[!is.na(pg$protein_id) & pg$protein_id != "", ]

## ----------------------------
## 3) Extract LFQ intensity matrix (preferred)
## ----------------------------
lfq_prefix <- "LFQ intensity "
lfq_cols <- grep(paste0("^", lfq_prefix), colnames(pg), value = TRUE)

stopifnot(length(lfq_cols) > 0)

lfq <- pg[, c("protein_id", "gene_name", lfq_cols)]
colnames(lfq) <- gsub(paste0("^", lfq_prefix), "", colnames(lfq))

## Map MaxQuant sample names to unified sample_id
stopifnot(all(sample_map$mq_sample %in% colnames(lfq)))

lfq_mat <- lfq %>%
  select(protein_id, gene_name, all_of(sample_map$mq_sample)) %>%
  rename_with(~ sample_map$sample_id[match(.x, sample_map$mq_sample)],
              .cols = all_of(sample_map$mq_sample))

## Make rownames
lfq_mat <- as.data.frame(lfq_mat)
rownames(lfq_mat) <- lfq_mat$protein_id

protein_annot <- lfq_mat[, c("protein_id", "gene_name"), drop = FALSE]
expr_raw <- lfq_mat[, setdiff(colnames(lfq_mat), c("protein_id", "gene_name")), drop = FALSE]

expr_raw <- as.matrix(expr_raw)
mode(expr_raw) <- "numeric"

## Replace zeros with NA (MaxQuant uses 0 for missing)
expr_raw[expr_raw == 0] <- NA_real_

## ----------------------------
## 4) Log2 transform + median normalization
## ----------------------------
expr_log2 <- log2(expr_raw)

## Median normalization per sample (robust to outliers)
sample_medians <- apply(expr_log2, 2, function(x) median(x, na.rm = TRUE))
expr_norm <- sweep(expr_log2, 2, sample_medians, FUN = "-")

## ----------------------------
## 5) Missing value imputation (Perseus-like left-shifted normal)
## ----------------------------
## width = 0.3, downshift = 1.8 on per-sample distribution
impute_left_shift <- function(x, width = 0.3, downshift = 1.8) {
  mu <- mean(x, na.rm = TRUE)
  sdv <- sd(x, na.rm = TRUE)
  n_miss <- sum(is.na(x))
  if (n_miss == 0) return(x)
  x[is.na(x)] <- rnorm(n_miss, mean = mu - downshift * sdv, sd = width * sdv)
  x
}

set.seed(11)
expr_imp <- apply(expr_norm, 2, impute_left_shift)

## ----------------------------
## 6) Differential analysis by tissue using limma
## ----------------------------
run_limma_dep <- function(expr_matrix, annot_df, meta_df, tissue_name, out_prefix) {

  meta_sub <- meta_df %>% filter(tissue == tissue_name)
  stopifnot(nrow(meta_sub) >= 4)

  expr_sub <- expr_matrix[, meta_sub$sample_id, drop = FALSE]

  ## Ensure levels
  meta_sub$group <- factor(meta_sub$group)

  ## Design: compare pBOO vs Sham within tissue
  ## Expect group has Sham and pBOO
  stopifnot(all(c("Sham", "pBOO") %in% levels(meta_sub$group)))

  design <- model.matrix(~ 0 + group, data = meta_sub)
  colnames(design) <- gsub("^group", "", colnames(design))

  fit <- lmFit(expr_sub, design)
  cont <- makeContrasts(pBOO_vs_Sham = pBOO - Sham, levels = design)
  fit2 <- contrasts.fit(fit, cont)
  fit2 <- eBayes(fit2)

  tt <- topTable(fit2, coef = "pBOO_vs_Sham", number = Inf, sort.by = "P")
  tt <- tt %>% rownames_to_column("protein_id")

  tt <- tt %>%
    left_join(annot_df, by = "protein_id") %>%
    mutate(
      logFC = logFC,
      P.Value = P.Value,
      adj.P.Val = adj.P.Val
    )

  ## Apply DEP filters: |logFC| > 1, P < 0.05, FDR < 0.01
  deps <- tt %>%
    filter(abs(logFC) > 1, P.Value < 0.05, adj.P.Val < 0.01)

  dep_up <- deps %>% filter(logFC > 1)
  dep_dn <- deps %>% filter(logFC < -1)

  ## Save tables
  fwrite(as.data.table(tt),
         file = file.path(out_dir, paste0(out_prefix, "_AllProteins_Limma.tsv")),
         sep = "\t")

  fwrite(as.data.table(deps),
         file = file.path(out_dir, paste0(out_prefix, "_DEPs.tsv")),
         sep = "\t")

  fwrite(as.data.table(dep_up),
         file = file.path(out_dir, paste0(out_prefix, "_DEPs_Up.tsv")),
         sep = "\t")

  fwrite(as.data.table(dep_dn),
         file = file.path(out_dir, paste0(out_prefix, "_DEPs_Down.tsv")),
         sep = "\t")

  ## Volcano plot
  vol <- tt %>%
    mutate(
      neglog10P = -log10(P.Value),
      status = case_when(
        adj.P.Val < 0.01 & P.Value < 0.05 & logFC > 1  ~ "Up",
        adj.P.Val < 0.01 & P.Value < 0.05 & logFC < -1 ~ "Down",
        TRUE ~ "NS"
      )
    )

  p <- ggplot(vol, aes(x = logFC, y = neglog10P)) +
    geom_point(aes(shape = status), alpha = 0.85, size = 1.8) +
    theme_classic() +
    labs(
      title = paste0("Volcano plot (", tissue_name, "): pBOO vs Sham"),
      x = "log2 Fold Change",
      y = "-log10(P-value)"
    )

  ggsave(file.path(out_dir, paste0(out_prefix, "_Volcano.png")),
         p, width = 7.2, height = 5.2, dpi = 300)

  list(all = tt, deps = deps, up = dep_up, down = dep_dn)
}

## Create a protein annotation table for join
annot_df <- protein_annot %>%
  distinct(protein_id, gene_name)

## Run for Primary and Distance
res_primary  <- run_limma_dep(expr_imp, annot_df, sample_map, "Primary",  "Proteomics_Primary")
res_distance <- run_limma_dep(expr_imp, annot_df, sample_map, "Distance", "Proteomics_Distance")

## ----------------------------
## 7) Load DEGs and intersect DEGs ∩ DEPs (consistent direction)
## ----------------------------
deg_primary  <- fread(deg_primary_file)  %>% as.data.frame()
deg_distance <- fread(deg_distance_file) %>% as.data.frame()

stopifnot(all(c("gene", "logFC", "adj.P.Val") %in% colnames(deg_primary)))
stopifnot(all(c("gene", "logFC", "adj.P.Val") %in% colnames(deg_distance)))

## Use gene symbol for intersection (mouse: e.g., Erbb2, Mapk1, Tead1, Ctgf)
dep_primary_genes  <- res_primary$deps  %>% transmute(gene = gene_name, dep_logFC = logFC) %>% filter(!is.na(gene) & gene != "")
dep_distance_genes <- res_distance$deps %>% transmute(gene = gene_name, dep_logFC = logFC) %>% filter(!is.na(gene) & gene != "")

deg_primary_genes  <- deg_primary  %>% transmute(gene = gene, deg_logFC = logFC) %>% filter(!is.na(gene) & gene != "")
deg_distance_genes <- deg_distance %>% transmute(gene = gene, deg_logFC = logFC) %>% filter(!is.na(gene) & gene != "")

## Intersection (Primary)
core_primary <- inner_join(deg_primary_genes, dep_primary_genes, by = "gene") %>%
  mutate(direction_consistent = sign(deg_logFC) == sign(dep_logFC)) %>%
  filter(direction_consistent)

## Intersection (Distance)
core_distance <- inner_join(deg_distance_genes, dep_distance_genes, by = "gene") %>%
  mutate(direction_consistent = sign(deg_logFC) == sign(dep_logFC)) %>%
  filter(direction_consistent)

fwrite(as.data.table(core_primary),
       file.path(out_dir, "Core_Consistent_Genes_Primary_DEG_DEP.tsv"),
       sep = "\t")

fwrite(as.data.table(core_distance),
       file.path(out_dir, "Core_Consistent_Genes_Distance_DEG_DEP.tsv"),
       sep = "\t")

## ----------------------------
## 8) Venn diagram for DEGs ∩ DEPs (gene-level)
## ----------------------------
venn_plot <- function(deg_df, dep_df, title_text, out_png) {
  deg_set <- unique(deg_df$gene)
  dep_set <- unique(dep_df$gene)

  png(out_png, width = 1200, height = 900, res = 140)
  grid.newpage()
  v <- draw.pairwise.venn(
    area1 = length(deg_set),
    area2 = length(dep_set),
    cross.area = length(intersect(deg_set, dep_set)),
    category = c("DEGs", "DEPs"),
    cat.cex = 1.4,
    cex = 1.6,
    ind = FALSE
  )
  grid.text(title_text, y = 0.96, gp = gpar(fontsize = 16))
  dev.off()
}

venn_plot(deg_primary_genes, dep_primary_genes,
          "Intersection of DEGs and DEPs (Primary tissue)",
          file.path(out_dir, "Venn_DEG_DEP_Primary.png"))

venn_plot(deg_distance_genes, dep_distance_genes,
          "Intersection of DEGs and DEPs (Distance tissue)",
          file.path(out_dir, "Venn_DEG_DEP_Distance.png"))

## ----------------------------
## 9) Export DEP lists for downstream network analysis (STRING/Cytoscape)
## ----------------------------
dep_primary_list <- dep_primary_genes %>% distinct(gene) %>% arrange(gene)
dep_distance_list <- dep_distance_genes %>% distinct(gene) %>% arrange(gene)

fwrite(as.data.table(dep_primary_list),
       file.path(out_dir, "DEP_GeneList_Primary.txt"),
       sep = "\t", col.names = FALSE)

fwrite(as.data.table(dep_distance_list),
       file.path(out_dir, "DEP_GeneList_Distance.txt"),
       sep = "\t", col.names = FALSE)

message("\n=== Proteomics DEP analysis completed ===")
message("Output directory: ", out_dir)
message("Key outputs:")
message(" - Proteomics_Primary_DEPs.tsv / Proteomics_Distance_DEPs.tsv")
message(" - Core_Consistent_Genes_*_DEG_DEP.tsv")
message(" - Venn_DEG_DEP_*.png")
