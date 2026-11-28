# Differential Gene Expression Analysis in Bladder Cancer (TCGA-BLCA)

**Primary Tumor vs. Solid Tissue Normal — Bulk RNA-seq Analysis with `DESeq2`**

![R](https://img.shields.io/badge/R-%3E%3D%204.0-276DC3?style=for-the-badge&logo=r&logoColor=white)
![Bioconductor](https://img.shields.io/badge/Bioconductor-DESeq2-87B13F?style=for-the-badge)
![Dataset](https://img.shields.io/badge/Dataset-TCGA--BLCA-blue?style=for-the-badge)
![Status](https://img.shields.io/badge/Status-Completed-success?style=for-the-badge)

---

## Overview

This project identifies genes that are differentially expressed between **bladder urothelial carcinoma tumors** and **adjacent normal bladder tissue** using bulk RNA-seq data from the **TCGA-BLCA** cohort. The differential expression pipeline is implemented in **R** using `DESeq2`, and results are explored through Principal Component Analysis (PCA), a Volcano plot, and a Heatmap of the top 50 DEGs.

> **Research Question:** Which genes change significantly in expression between primary bladder tumors and normal bladder tissue, and what biological processes do they point to?

---

## Repository Structure

```text
├── Script.R                                     # Main DESeq2 differential expression analysis script
├── data/
│   ├── bladder_counts.csv                       # Raw HTSeq count matrix (25,554 genes x 428 samples)
│   └── bladder_sample_sheet.csv                 # Sample metadata (TCGA file/case IDs, Sample.Type)
├── Results/
│   ├── DEG-results.csv                          # Significant DEGs, standard DESeq2 LFC (2,394 genes)
│   ├── DEG-results_filtered_shrunk.csv          # Significant DEGs, shrunken LFC (1,925 genes)
│   ├── DEG_Up_PrimaryTumor_vs_Normal.csv        # Upregulated in tumor (1,126 genes)
│   └── DEG_Down_PrimaryTumor_vs_Normal.csv      # Downregulated in tumor (799 genes)
└── Visualization/
    ├── PCA_plot.png                             # Principal Component Analysis plot
    ├── Volcano_plot.png                         # Volcano plot (shrunken LFC vs. -log10 padj)
    └── heatmap_top50.png                        # Z-scored expression heatmap of top 50 DEGs  

```
## Dataset
Source              : TCGA-BLCA (Bladder Urothelial Carcinoma), HTSeq raw counts
Total Genes         : 25,554 (gene symbols)
Total Samples       : 428
Primary Tumor       : 409 samples
Solid Tissue Normal : 19 samples

Note on Experimental Design:
The sample groups are highly unbalanced (409 tumors vs. 19 normals). While
DESeq2 handles unbalanced designs via median-of-ratios normalization and
dispersion shrinkage, statistical power and the stability of normal-group
variance estimates are inherently limited by the small normal sample size.


