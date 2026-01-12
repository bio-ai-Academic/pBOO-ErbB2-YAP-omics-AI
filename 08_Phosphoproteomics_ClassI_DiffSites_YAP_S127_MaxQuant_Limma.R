############################################################
## Phosphoproteomics analysis (MaxQuant phosphoSites.txt)
## - Phosphopeptide enrichment: TiO2 (wet-lab)
## - Site filtering: Localization Probability > 0.75 (Class I)
## - Differential phosphosites: limma
## - Key site tracking: YAP1 S127
## - Goal: support pathway activation (phosphorylation dynamics)
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
  library(tibble)
  library(limma)
  library(ggplot2)
})

## ----------------------------
## 0) Paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

mq_dir   <- file.path(project_dir, "data", "phosphoproteomics", "maxquant")
out_dir  <- file.path(project_dir, "results", "Phosphoproteomics")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

phosphosites_file <- file.path(mq_dir, "phosphoSites.txt")
sample_map_file   <- file.path(mq_dir, "phospho_sample_map.tsv")

stopifnot(file.exists(phosphosites_file),
          file.exists(sample_map_file))

## ----------------------------
## 1) Load sample map
## ----------------------------
sample_map <- fread(sample_map_file)
sample_map <- as.data.frame(sample_map)

stopifnot(all(c("mq_sample", "sample_id", "group", "tissue") %in% colnames(sample_map)))

sample_map$group  <- factor(sample_map$group)
sample_map$tissue <- factor(sample_map$tissue)

## ----------------------------
## 2) Load phosphoSites.txt (MaxQuant)
## ----------------------------
ps <- fread(phosphosites_file, sep = "\t", header = TRUE, data.table = FALSE, quote = "")

## Remove artifacts
col_reverse <- intersect(c("Reverse"), colnames(ps))
col_contam  <- intersect(c("Potential contaminant"), colnames(ps))

if (length(col_reverse) == 1) ps <- ps[is.na(ps[[col_reverse]]) | ps[[col_reverse]] != "+", ]
if (length(col_contam)  == 1) ps <- ps[is.na(ps[[col_contam]])  | ps[[col_contam]]  != "+", ]

## Key columns commonly present in phosphoSites.txt
## "Proteins", "Gene names", "Positions within proteins", "Amino acid", "Localization prob"
stopifnot(all(c("Proteins", "Gene names", "Positions within proteins", "Amino acid") %in% colnames(ps)))

## Localization probability column name varies slightly between versions
loc_col_candidates <- c("Localization prob", "Localization probability", "Localization Prob")
loc_col <- loc_col_candidates[loc_col_candidates %in% colnames(ps)][1]
stopifnot(!is.na(loc_col))

## ----------------------------
## 3) Define phosphosite IDs and filter Class I sites
## ----------------------------
## Site definition: Gene + AminoAcid + Position (e.g., YAP1_S127)
## Positions within proteins may be semicolon-separated; keep the primary position for site-level table
ps <- ps %>%
  mutate(
    gene_name = `Gene names`,
    aa = `Amino acid`,
    pos_raw = as.character(`Positions within proteins`),
    pos_first = str_split(pos_raw, pattern = ";", simplify = TRUE)[,1],
    pos_first = str_trim(pos_first),
    pos_first = suppressWarnings(as.integer(pos_first)),
    loc_prob = as.numeric(.data[[loc_col]]),
    site_id = paste0(gene_name, "_", aa, pos_first)
  )

## Class I site filter
ps_classI <- ps %>%
  filter(!is.na(loc_prob), loc_prob > 0.75) %>%
  filter(!is.na(gene_name) & gene_name != "",
         !is.na(pos_first),
         !is.na(aa) & aa != "")

## ----------------------------
## 4) Extract phosphosite intensity matrix
## ----------------------------
## MaxQuant options:
## - "Intensity <sample>"
## - "Reporter intensity corrected <sample>" (TMT)
## Here we prioritize "Intensity " columns.
int_prefix <- "Intensity "
int_cols <- grep(paste0("^", int_prefix), colnames(ps_classI), value = TRUE)

## If not found, fallback to "Reporter intensity corrected "
if (length(int_cols) == 0) {
  int_prefix <- "Reporter intensity corrected "
  int_cols <- grep(paste0("^", int_prefix), colnames(ps_classI), value = TRUE)
}

stopifnot(length(int_cols) > 0)

int_df <- ps_classI[, c("site_id", "Proteins", "gene_name", "aa", "pos_first", loc_col, int_cols)]
colnames(int_df) <- gsub(paste0("^", int_prefix), "", colnames(int_df))

stopifnot(all(sample_map$mq_sample %in% colnames(int_df)))

int_df <- int_df %>%
  select(site_id, Proteins, gene_name, aa, pos_first, all_of(sample_map$mq_sample)) %>%
  rename_with(~ sample_map$sample_id[match(.x, sample_map$mq_sample)],
              .cols = all_of(sample_map$mq_sample))

int_df <- as.data.frame(int_df)
rownames(int_df) <- int_df$site_id

site_annot <- int_df[, c("site_id", "Proteins", "gene_name", "aa", "pos_first"), drop = FALSE]
expr_raw <- int_df[, setdiff(colnames(int_df), colnames(site_annot)), drop = FALSE]

expr_raw <- as.matrix(expr_raw)
mode(expr_raw) <- "numeric"
expr_raw[expr_raw == 0] <- NA_real_

## ----------------------------
## 5) Log2 transform + median normalization
## ----------------------------
expr_log2 <- log2(expr_raw)

sample_medians <- apply(expr_log2, 2, function(x) median(x, na.rm = TRUE))
expr_norm <- sweep(expr_log2, 2, sample_medians, FUN = "-")

## ----------------------------
## 6) Missing value imputation (Perseus-like left-shifted normal)
## ----------------------------
impute_left_shift <- function(x, width = 0.3, downshift = 1.8) {
  mu <- mean(x, na.rm = TRUE)
  sdv <- sd(x, na.rm = TRUE)
  n_miss <- sum(is.na(x))
  if (n_miss == 0) return(x)
  x[is.na(x)] <- rnorm(n_miss, mean = mu - downshift * sdv, sd = width * sdv)
  x
}

set.seed(13)
expr_imp <- apply(expr_norm, 2, impute_left_shift)

## ----------------------------
## 7) Differential phosphosite analysis by tissue (limma)
## ----------------------------
run_limma_phospho <- function(expr_matrix, annot_df, meta_df, tissue_name, out_prefix) {

  meta_sub <- meta_df %>% filter(tissue == tissue_name)
  stopifnot(nrow(meta_sub) >= 4)

  expr_sub <- expr_matrix[, meta_sub$sample_id, drop = FALSE]
  meta_sub$group <- factor(meta_sub$group)
  stopifnot(all(c("Sham", "pBOO") %in% levels(meta_sub$group)))

  design <- model.matrix(~ 0 + group, data = meta_sub)
  colnames(design) <- gsub("^group", "", colnames(design))

  fit <- lmFit(expr_sub, design)
  cont <- makeContrasts(pBOO_vs_Sham = pBOO - Sham, levels = design)
  fit2 <- contrasts.fit(fit, cont)
  fit2 <- eBayes(fit2)

  tt <- topTable(fit2, coef = "pBOO_vs_Sham", number = Inf, sort.by = "P")
  tt <- tt %>% rownames_to_column("site_id")

  tt <- tt %>%
    left_join(annot_df, by = "site_id") %>%
    mutate(
      logFC = logFC,
      P.Value = P.Value,
      adj.P.Val = adj.P.Val
    )

  ## Output: all sites
  fwrite(as.data.table(tt),
         file = file.path(out_dir, paste0(out_prefix, "_AllClassIPhosphoSites_Limma.tsv")),
         sep = "\t")

  ## Significant sites (stringent to support "activation state")
  sig <- tt %>%
    filter(P.Value < 0.05, adj.P.Val < 0.01) %>%
    arrange(P.Value)

  fwrite(as.data.table(sig),
         file = file.path(out_dir, paste0(out_prefix, "_SignificantSites.tsv")),
         sep = "\t")

  ## Volcano plot
  vol <- tt %>%
    mutate(
      neglog10P = -log10(P.Value),
      status = case_when(
        adj.P.Val < 0.01 & P.Value < 0.05 & logFC > 0.5  ~ "Up",
        adj.P.Val < 0.01 & P.Value < 0.05 & logFC < -0.5 ~ "Down",
        TRUE ~ "NS"
      )
    )

  p <- ggplot(vol, aes(x = logFC, y = neglog10P)) +
    geom_point(aes(shape = status), alpha = 0.85, size = 1.4) +
    theme_classic() +
    labs(
      title = paste0("Class I phosphosites (", tissue_name, "): pBOO vs Sham"),
      x = "log2 Fold Change",
      y = "-log10(P-value)"
    )

  ggsave(file.path(out_dir, paste0(out_prefix, "_Volcano.png")),
         p, width = 7.2, height = 5.2, dpi = 300)

  list(all = tt, sig = sig)
}

annot_df <- site_annot %>% distinct(site_id, Proteins, gene_name, aa, pos_first)

res_primary  <- run_limma_phospho(expr_imp, annot_df, sample_map, "Primary",  "Phospho_Primary")
res_distance <- run_limma_phospho(expr_imp, annot_df, sample_map, "Distance", "Phospho_Distance")

## ----------------------------
## 8) Track key sites: YAP S127 (and close variants)
## ----------------------------
## Gene naming can be YAP1 / Yap1 depending on species annotations.
## We search both and allow protein-specific mapping by site_id pattern.
key_sites <- c("YAP1_S127", "Yap1_S127")

key_primary <- res_primary$all %>%
  filter(site_id %in% key_sites | str_detect(site_id, "^(YAP1|Yap1)_S127$"))

key_distance <- res_distance$all %>%
  filter(site_id %in% key_sites | str_detect(site_id, "^(YAP1|Yap1)_S127$"))

fwrite(as.data.table(key_primary),
       file.path(out_dir, "KeySite_YAP_S127_Primary.tsv"),
       sep = "\t")

fwrite(as.data.table(key_distance),
       file.path(out_dir, "KeySite_YAP_S127_Distance.tsv"),
       sep = "\t")

## Plot YAP S127 site abundance by group if present in dataset
plot_key_site <- function(site_expr_matrix, meta_df, site_id, tissue_name, out_png) {
  if (!(site_id %in% rownames(site_expr_matrix))) return(invisible(NULL))

  meta_sub <- meta_df %>% filter(tissue == tissue_name)
  y <- as.numeric(site_expr_matrix[site_id, meta_sub$sample_id])

  df <- data.frame(
    sample_id = meta_sub$sample_id,
    group = meta_sub$group,
    value = y
  )

  p <- ggplot(df, aes(x = group, y = value)) +
    geom_point(size = 2.2, alpha = 0.9) +
    theme_classic() +
    labs(
      title = paste0(site_id, " (", tissue_name, ")"),
      x = "Group",
      y = "Normalized log2 phosphosite intensity"
    )

  ggsave(out_png, p, width = 5.0, height = 4.2, dpi = 300)
}

plot_key_site(expr_imp, sample_map, "YAP1_S127", "Primary",
              file.path(out_dir, "YAP1_S127_Primary.png"))
plot_key_site(expr_imp, sample_map, "YAP1_S127", "Distance",
              file.path(out_dir, "YAP1_S127_Distance.png"))

plot_key_site(expr_imp, sample_map, "Yap1_S127", "Primary",
              file.path(out_dir, "Yap1_S127_Primary.png"))
plot_key_site(expr_imp, sample_map, "Yap1_S127", "Distance",
              file.path(out_dir, "Yap1_S127_Distance.png"))

## ----------------------------
## 9) Export phosphosite lists for downstream interpretation
## ----------------------------
sig_primary_list <- res_primary$sig %>%
  transmute(site_id = site_id, gene = gene_name, aa = aa, position = pos_first, logFC = logFC, adj.P.Val = adj.P.Val) %>%
  arrange(adj.P.Val)

sig_distance_list <- res_distance$sig %>%
  transmute(site_id = site_id, gene = gene_name, aa = aa, position = pos_first, logFC = logFC, adj.P.Val = adj.P.Val) %>%
  arrange(adj.P.Val)

fwrite(as.data.table(sig_primary_list),
       file.path(out_dir, "Significant_ClassI_Sites_Primary.tsv"),
       sep = "\t")

fwrite(as.data.table(sig_distance_list),
       file.path(out_dir, "Significant_ClassI_Sites_Distance.tsv"),
       sep = "\t")

message("\n=== Phosphoproteomics Class I site analysis completed ===")
message("Output directory: ", out_dir)
message("Key outputs:")
message(" - Phospho_*_AllClassIPhosphoSites_Limma.tsv")
message(" - Phospho_*_SignificantSites.tsv")
message(" - KeySite_YAP_S127_*.tsv (if present)")
message(" - YAP1/Yap1_S127_*.png (if present)")
