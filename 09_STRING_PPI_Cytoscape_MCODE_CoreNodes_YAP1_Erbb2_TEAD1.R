############################################################
## PPI network analysis using STRING v11.5 (interaction score > 0.7)
## - Input: gene list (DEGs/DEPs intersection or union)
## - Output:
##   1) STRING interactions table filtered by score
##   2) Cytoscape-ready edge list + node attributes
##   3) Core node report (YAP1, Erbb2, Tead1)
##   4) Optional: MCODE-like module detection inside R (igraph)
## Notes:
## - Cytoscape visualization and MCODE plugin run are performed in Cytoscape.
## - This script exports files that can be imported into Cytoscape directly.
############################################################

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(stringr)
  library(tibble)
  library(httr)
  library(jsonlite)
  library(igraph)
})

## ----------------------------
## 0) Paths
## ----------------------------
project_dir <- normalizePath("D:/RNAseq_pBOO_BladderCancer", winslash = "/", mustWork = FALSE)

in_dir  <- file.path(project_dir, "results", "MultiOmics")
out_dir <- file.path(project_dir, "results", "PPI_STRING_Cytoscape")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ----------------------------
## 1) Input gene list
## ----------------------------
## Provide a TSV with at least one column named "gene"
## Example sources:
## - DEG ∩ DEP core genes
## - union of significant DEGs and DEPs (recommended for richer network)
gene_file <- file.path(in_dir, "CoreGeneList_for_PPI.tsv")
stopifnot(file.exists(gene_file))

genes_df <- fread(gene_file)
genes_df <- as.data.frame(genes_df)

stopifnot("gene" %in% colnames(genes_df))

## Clean gene symbols (mouse)
genes <- genes_df$gene %>%
  as.character() %>%
  str_trim() %>%
  str_replace_all("\\s+", "") %>%
  unique()

stopifnot(length(genes) >= 5)

## ----------------------------
## 2) STRING API settings (v11.5)
## ----------------------------
## Use STRING API (string-db.org) compatible endpoints.
## Species: Mus musculus = 10090
string_base <- "https://string-db.org/api"
output_fmt  <- "tsv-no-header"
method      <- "network"
species_id  <- 10090

## Interaction score threshold > 0.7 (STRING score is 0-1000)
min_score <- 700

## ----------------------------
## 3) Query STRING: network interactions
## ----------------------------
## STRING accepts identifiers separated by %0d (carriage return) or newline.
identifiers <- paste(genes, collapse = "%0d")

url <- paste0(
  string_base, "/", output_fmt, "/", method,
  "?identifiers=", identifiers,
  "&species=", species_id,
  "&required_score=", min_score
)

resp <- httr::GET(url)
stopifnot(httr::status_code(resp) == 200)

txt <- httr::content(resp, as = "text", encoding = "UTF-8")

## Parse STRING TSV output (no header)
## Columns (STRING network endpoint, typical order):
## 1 stringId_A
## 2 stringId_B
## 3 preferredName_A
## 4 preferredName_B
## 5 ncbiTaxonId
## 6 score
ppi_raw <- fread(text = txt, sep = "\t", header = FALSE)
stopifnot(ncol(ppi_raw) >= 6)

colnames(ppi_raw)[1:6] <- c("stringId_A", "stringId_B", "gene_A", "gene_B", "taxon", "score")

ppi_raw <- as.data.frame(ppi_raw) %>%
  mutate(
    score = as.numeric(score),
    score_0_1 = score / 1000
  ) %>%
  filter(!is.na(score), score >= min_score)

## Save raw interactions
fwrite(as.data.table(ppi_raw),
       file.path(out_dir, "STRING_PPI_raw_requiredScore700.tsv"),
       sep = "\t")

## ----------------------------
## 4) Build Cytoscape-ready edge list and node table
## ----------------------------
edges <- ppi_raw %>%
  transmute(
    source = gene_A,
    target = gene_B,
    interaction = "pp_interaction",
    combined_score = score_0_1
  ) %>%
  distinct()

fwrite(as.data.table(edges),
       file.path(out_dir, "Cytoscape_Edges_STRING_score_gt_0p7.tsv"),
       sep = "\t")

## Build node table with degree centrality and flags for core nodes
g <- graph_from_data_frame(edges, directed = FALSE)

node_tbl <- data.frame(
  gene = V(g)$name,
  degree = degree(g, mode = "all"),
  betweenness = betweenness(g, directed = FALSE, normalized = TRUE),
  closeness = closeness(g, normalized = TRUE),
  stringsAsFactors = FALSE
)

## Core nodes (mouse gene symbols: Yap1, Erbb2, Tead1)
core_nodes <- c("Yap1", "Erbb2", "Tead1")
node_tbl$core_flag <- ifelse(node_tbl$gene %in% core_nodes, "Core", "Other")

## Rank nodes by degree (proxy for hub)
node_tbl <- node_tbl %>%
  arrange(desc(degree), desc(betweenness))

fwrite(as.data.table(node_tbl),
       file.path(out_dir, "Cytoscape_Nodes_Centrality.tsv"),
       sep = "\t")

## ----------------------------
## 5) Core node report
## ----------------------------
core_report <- node_tbl %>%
  filter(gene %in% core_nodes) %>%
  mutate(
    in_network = TRUE
  )

## If a core node is missing, add row to report
missing_core <- setdiff(core_nodes, core_report$gene)
if (length(missing_core) > 0) {
  add_tbl <- data.frame(
    gene = missing_core,
    degree = 0,
    betweenness = 0,
    closeness = 0,
    core_flag = "Core",
    in_network = FALSE,
    stringsAsFactors = FALSE
  )
  core_report <- bind_rows(core_report, add_tbl)
}

fwrite(as.data.table(core_report),
       file.path(out_dir, "CoreNodes_Yap1_Erbb2_Tead1_Report.tsv"),
       sep = "\t")

## ----------------------------
## 6) Module detection (MCODE-style) inside R (optional approximation)
## ----------------------------
## Cytoscape MCODE is the standard for publication workflows.
## Here we provide a reproducible module approximation:
## - Find communities using fast-greedy clustering
## - Identify top dense module by within-module edge density
if (ecount(g) > 0 && vcount(g) > 0) {

  cl <- cluster_fast_greedy(g)

  memb <- membership(cl)
  comm_ids <- sort(unique(memb))

  module_stats <- lapply(comm_ids, function(k) {
    nodes_k <- names(memb[memb == k])
    subg <- induced_subgraph(g, vids = nodes_k)

    n <- vcount(subg)
    m <- ecount(subg)
    density <- edge_density(subg, loops = FALSE)

    data.frame(
      module_id = k,
      n_nodes = n,
      n_edges = m,
      density = density,
      stringsAsFactors = FALSE
    )
  }) %>% bind_rows() %>%
    arrange(desc(density), desc(n_nodes), desc(n_edges))

  fwrite(as.data.table(module_stats),
         file.path(out_dir, "R_ModuleStats_DensityRanking.tsv"),
         sep = "\t")

  ## Export the top module node list for Cytoscape selection
  top_module_id <- module_stats$module_id[1]
  top_nodes <- names(memb[memb == top_module_id])

  top_module_nodes <- data.frame(
    gene = top_nodes,
    module_id = top_module_id,
    stringsAsFactors = FALSE
  ) %>% arrange(gene)

  fwrite(as.data.table(top_module_nodes),
         file.path(out_dir, "TopModule_NodeList.tsv"),
         sep = "\t")

  ## Add module labels to node table for Cytoscape coloring
  node_tbl$module_id <- memb[node_tbl$gene]
  fwrite(as.data.table(node_tbl),
         file.path(out_dir, "Cytoscape_Nodes_Centrality_withModules.tsv"),
         sep = "\t")
}

## ----------------------------
## 7) Export an overview summary
## ----------------------------
summary_txt <- c(
  "STRING PPI analysis summary",
  paste0("Species (NCBI taxon): ", species_id),
  paste0("Input gene count: ", length(genes)),
  paste0("Edges returned (score > 0.7): ", nrow(edges)),
  paste0("Nodes in network: ", vcount(g)),
  "Outputs:",
  "- Cytoscape_Edges_STRING_score_gt_0p7.tsv",
  "- Cytoscape_Nodes_Centrality.tsv",
  "- CoreNodes_Yap1_Erbb2_Tead1_Report.tsv",
  "- STRING_PPI_raw_requiredScore700.tsv",
  "- (Optional) R_ModuleStats_DensityRanking.tsv, TopModule_NodeList.tsv"
)

writeLines(summary_txt, con = file.path(out_dir, "PPI_STRING_RunSummary.txt"))

message("\n=== STRING PPI export completed ===")
message("Output directory: ", out_dir)
message("Next step in Cytoscape:")
message("1) Import edges table as Network (source/target/combined_score).")
message("2) Import node table (gene as key).")
message("3) Use MCODE plugin to detect modules and highlight hub nodes (Yap1, Erbb2, Tead1).")
