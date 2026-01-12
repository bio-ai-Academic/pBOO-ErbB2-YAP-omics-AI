############################################################
## Functional Enrichment Analysis
##  - GO enrichment (BP / MF / CC)
##  - KEGG pathway enrichment
## Species: Mouse (org.Mm.eg.db)
############################################################

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Mm.eg.db)
  library(enrichplot)
  library(data.table)
  library(ggplot2)
  library(stringr)
})

## ----------------------------
## 0) Paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

deg_dir    <- file.path(project_dir, "results", "DEG_consistency")
output_dir <- file.path(project_dir, "results", "Functional_Enrichment")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

deg_file <- file.path(deg_dir, "DEG_Consistent_All_Genes.tsv")
stopifnot(file.exists(deg_file))

## ----------------------------
## 1) Load gene list
## ----------------------------
deg_genes <- fread(deg_file)$gene
deg_genes <- unique(as.character(deg_genes))

## ----------------------------
## 2) Convert gene symbols to Entrez IDs
## ----------------------------
gene_mapping <- bitr(
  deg_genes,
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb    = org.Mm.eg.db
)

entrez_genes <- unique(gene_mapping$ENTREZID)

fwrite(
  gene_mapping,
  file.path(output_dir, "GeneSymbol_to_EntrezID.tsv"),
  sep = "\t"
)

## ----------------------------
## 3) GO enrichment analysis
## ----------------------------
run_go <- function(ontology) {
  enrichGO(
    gene          = entrez_genes,
    OrgDb         = org.Mm.eg.db,
    keyType       = "ENTREZID",
    ont           = ontology,
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.25,
    readable      = TRUE
  )
}

ego_bp <- run_go("BP")
ego_mf <- run_go("MF")
ego_cc <- run_go("CC")

## Save GO tables
write_go <- function(ego, name) {
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) return(NULL)
  fwrite(
    as.data.frame(ego),
    file.path(output_dir, paste0("GO_", name, "_enrichment.tsv")),
    sep = "\t"
  )
}

write_go(ego_bp, "BP")
write_go(ego_mf, "MF")
write_go(ego_cc, "CC")

## ----------------------------
## 4) GO visualization
## ----------------------------
plot_go_dot <- function(ego, title, file_name) {
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) return(NULL)

  p <- dotplot(
    ego,
    showCategory = 15,
    orderBy = "GeneRatio"
  ) +
    labs(title = title) +
    theme_classic()

  ggsave(
    file.path(output_dir, file_name),
    p,
    width = 8,
    height = 6,
    dpi = 300
  )
}

plot_go_dot(ego_bp, "GO Biological Process enrichment", "GO_BP_dotplot.png")
plot_go_dot(ego_mf, "GO Molecular Function enrichment", "GO_MF_dotplot.png")
plot_go_dot(ego_cc, "GO Cellular Component enrichment", "GO_CC_dotplot.png")

## ----------------------------
## 5) KEGG pathway enrichment
## ----------------------------
## Mouse KEGG organism code: mmu
ekegg <- enrichKEGG(
  gene          = entrez_genes,
  organism      = "mmu",
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  qvalueCutoff  = 0.25
)

## Convert Entrez IDs back to gene symbols
ekegg <- setReadable(ekegg, OrgDb = org.Mm.eg.db, keyType = "ENTREZID")

fwrite(
  as.data.frame(ekegg),
  file.path(output_dir, "KEGG_enrichment.tsv"),
  sep = "\t"
)

## ----------------------------
## 6) KEGG pathway filtering (mechanism-oriented)
## ----------------------------
kegg_df <- as.data.frame(ekegg)

kegg_df$Category <- "Other"
kegg_df$Category[str_detect(kegg_df$Description, regex("EMT|adhesion|junction", ignore_case = TRUE))] <- "EMT"
kegg_df$Category[str_detect(kegg_df$Description, regex("MAPK", ignore_case = TRUE))] <- "MAPK"
kegg_df$Category[str_detect(kegg_df$Description, regex("Hippo|YAP", ignore_case = TRUE))] <- "Hippo"
kegg_df$Category[str_detect(kegg_df$Description, regex("smooth muscle|contraction", ignore_case = TRUE))] <- "Smooth muscle"
kegg_df$Category[str_detect(kegg_df$Description, regex("bladder cancer", ignore_case = TRUE))] <- "Bladder cancer"

fwrite(
  kegg_df,
  file.path(output_dir, "KEGG_enrichment_annotated.tsv"),
  sep = "\t"
)

## ----------------------------
## 7) KEGG visualization
## ----------------------------
p_kegg_dot <- dotplot(
  ekegg,
  showCategory = 20,
  orderBy = "GeneRatio"
) +
  labs(title = "KEGG pathway enrichment") +
  theme_classic()

ggsave(
  file.path(output_dir, "KEGG_dotplot.png"),
  p_kegg_dot,
  width = 8,
  height = 6,
  dpi = 300
)

## ----------------------------
## 8) Focused KEGG subset for manuscript figures
## ----------------------------
target_terms <- c(
  "MAPK signaling pathway",
  "Hippo signaling pathway",
  "Regulation of actin cytoskeleton",
  "Focal adhesion",
  "Adherens junction",
  "Smooth muscle contraction",
  "Bladder cancer"
)

kegg_focus <- kegg_df[kegg_df$Description %in% target_terms, ]

fwrite(
  kegg_focus,
  file.path(output_dir, "KEGG_focus_pathways.tsv"),
  sep = "\t"
)

## ----------------------------
## 9) Final message
## ----------------------------
message("\n=== Functional enrichment analysis completed ===")
message("Output directory: ", output_dir)
message("GO results: GO_BP/MF/CC_enrichment.tsv")
message("KEGG results: KEGG_enrichment.tsv")
message("Focused pathways: KEGG_focus_pathways.tsv")
