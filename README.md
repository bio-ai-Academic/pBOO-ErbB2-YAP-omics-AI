# pBOO-ErbB2-YAP-omics-AI

This repository provides the bioinformatics R code supporting the study:

**“Multi-omics analysis and AI-based prediction reveal that pBOO-induced mechanical stress upregulates ErbB2 to promote EMT-driven distant metastasis in bladder cancer.”**

The code focuses on downstream analysis of bulk RNA-seq, proteomics, and phosphoproteomics data, pathway activity scoring, network analysis, and AI-assisted feature selection used to identify the **ErbB2–ERK–YAP axis** as a key driver of bladder cancer metastasis under mechanical stress.

---

## Overview

Lower urinary tract obstruction (pBOO) induces chronic mechanical stress in the bladder, which we demonstrate acts as a physical driver of epithelial–mesenchymal transition (EMT) and distant metastasis in bladder cancer.  
This repository contains the R scripts used for:

- Differential expression analysis (RNA-seq and proteomics)
- Functional enrichment (GO / KEGG)
- Pathway activity scoring (GSVA / ssGSEA)
- EMT and ErbB2–YAP axis scoring
- Protein–protein interaction (PPI) and regulon analysis
- Visualization of omics results
- Preparation of features for AI-based prediction models

AI model training (CNN/RF) and deep learning implementation were performed separately; this repository focuses on **bioinformatics preprocessing, feature construction, and statistical analysis**.

---

## Data Sources

The analyses in this repository are based on the following data types:

- **Mouse bulk RNA-seq**  
  - Primary bladder tumors and distant metastases  
  - Sham vs. pBOO conditions

- **Mouse proteomics and phosphoproteomics**  
  - LC–MS/MS–based quantitative proteomics  
  - Phosphosite-level analysis

- **Public human dataset**
  - TCGA-BLCA RNA-seq data (HTSeq-FPKM)
  - Clinical annotations downloaded from UCSC Xena

> **Note:** Raw sequencing and mass spectrometry data are not included in this repository due to size and privacy constraints.

---

## Repository Structure (example)

```text
.
├── RNAseq/
│   ├── differential_expression.R
│   ├── volcano_plot.R
│   └── enrichment_GO_KEGG.R
├── Proteomics/
│   ├── DEP_analysis.R
│   ├── phosphoproteomics_analysis.R
│   └── PPI_STRING_input.R
├── GSVA_EMT/
│   ├── GSVA_EMT_score.R
│   ├── ErbB2_YAP_axis_score.R
│   └── correlation_analysis.R
├── TCGA_BLCA/
│   ├── TCGA_download.R
│   ├── subtype_analysis.R
│   └── survival_analysis.R
├── Visualization/
│   ├── heatmap.R
│   ├── boxplot.R
│   └── figure_export.R
└── README.md
