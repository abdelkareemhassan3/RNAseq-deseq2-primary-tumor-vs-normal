Differential Gene Expression Analysis in Bladder Cancer (TCGA-BLCA)
Primary Tumor vs Solid Tissue Normal — RNA-seq analysis with DESeq2
📌 Overview

This project identifies genes that are differentially expressed between bladder urothelial carcinoma tumors and adjacent normal bladder tissue using bulk RNA-seq data from the TCGA-BLCA cohort. The analysis is done in R with DESeq2, and the results are explored with PCA, a volcano plot and a heatmap of the top DEGs.

Main question: Which genes change significantly in expression between primary bladder tumors and normal bladder tissue, and what biological processes do they point to?

📂 Repository Structure
├── Script.R                                # DESeq2 analysis script
├── data/
│   ├── bladder_counts.csv                  # Raw count matrix (25,554 genes x 428 samples)
│   └── bladder_sample_sheet.csv            # Sample metadata (TCGA file/case IDs, Sample.Type)
├── Results/
│   ├── DEG-results.csv                     # Significant DEGs, standard DESeq2 LFC (2,394 genes)
│   ├── DEG-results_filtered_shrunk.csv     # Significant DEGs, shrunken LFC (1,925 genes)
│   ├── DEG_Up_PrimaryTumor_vs_Normal.csv   # Upregulated in tumor (1,126 genes)
│   └── DEG_Down_PrimaryTumor_vs_Normal.csv # Downregulated in tumor (799 genes)
└── Visualization/
    ├── PCA_plot.png
    ├── Volcano_plot.png
    └── heatmap_top50.png
🧬 Dataset
Item	Details
Source	TCGA-BLCA (Bladder Urothelial Carcinoma), HTSeq raw counts
Genes	25,554 (gene symbols)
Samples	428
Primary Tumor	409
Solid Tissue Normal	19

⚠️ Note on design: the groups are highly unbalanced (409 vs 19). DESeq2 handles this, but statistical power and the stability of the normal-group estimates are limited by the small number of normal samples.

⚙️ Methodology
Load data – raw count matrix + sample metadata.
Quality checks – inspect count distribution (raw and log2(count+1)), check for missing values, make sure sample order in metadata matches the count matrix columns.
Build DESeq2 object – design formula: ~ Sample.Type.
Run DESeq2 – size-factor normalization, dispersion estimation, Wald test.
Extract results – contrast: Primary Tumor (numerator) vs Solid Tissue Normal (reference). Positive log2FC = higher in tumor.
Filter – remove genes with NA adjusted p-value, then keep DEGs with:
adj. p-value (padj, Benjamini–Hochberg) < 0.05
|log2 Fold Change| > 2 (i.e. more than 4-fold change)
Shrinkage & visualization – log2FC shrinkage was applied for the volcano plot / filtered shrunk table; PCA and heatmap were generated for exploration.
Export – full DEG table plus separate up/down lists.
Requirements
R (≥ 4.0)
Bioconductor package DESeq2
r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("DESeq2")
How to run

Open script.R in R/RStudio and run it step by step. It will prompt you (file.choose()) to select the counts file and then the sample sheet; the results are written to DEG-results.csv.

📊 Results
Summary
	Count
DEGs (padj < 0.05 & |log2FC| > 2), standard LFC	2,394 (1,415 up / 979 down)
DEGs after LFC shrinkage (same thresholds)	1,925
↳ Upregulated in tumor	1,126
↳ Downregulated in tumor	799

Shrinkage removed ~470 genes whose large fold changes were mostly driven by noise (low counts / high variance). An extreme example is CT45A10: unshrunk log2FC ≈ 21.5 (baseMean ≈ 19), which disappears after shrinkage — a typical artifact of very low expression, not real biology.

1) PCA

PCA

PC1 explains 21% and PC2 11% of the variance (~32% in total).
Most normal samples cluster away from the bulk of tumors (a group of ~5 normals sits clearly apart in the bottom-left), but several normals overlap with tumors, so the separation on the first two PCs is only partial.
Tumor samples are widely spread, reflecting strong inter-tumor heterogeneity (e.g. molecular subtypes, stromal/immune content, tumor purity).
2) Volcano plot

Volcano

Dashed vertical lines: log2FC = ±2. Horizontal line: padj = 0.05.
🔴 Red = upregulated in tumor, 🔵 Blue = downregulated, ⚪ Grey = not significant (by the combined thresholds).
Many genes are highly statistically significant but fall inside the grey fold-change zone (padj as low as 10⁻⁴⁹), i.e. small but very consistent changes. The fold-change cut-off is therefore quite stringent.
Downregulated genes tend to reach higher significance; upregulated genes show larger fold changes (up to log2FC ≈ 11).
3) Heatmap of top 50 DEGs

Heatmap

Rows = genes (z-scored expression), columns = samples, annotated by sample type.
The top DEGs clearly discriminate the two groups: the 19 normal samples show a consistent opposite pattern to the tumors for almost every gene.
Two main gene blocks appear:
Up in tumor / low in normal (top block): CDK1, KIF18B, HJURP, UHRF1, IQGAP3, TROAP, TEDC2, EME1, XRCC2, MMP11, COL10A1, CST1
Down in tumor / high in normal (bottom block): LMOD3, MYOM1, KLHL41, TPM1, SMTN, CSRP1, RYR3, PYGM, TNS1, FILIP1, PLCD4, CLEC3B, TCF21 …
Top genes

Most significant (smallest padj) — upregulated in tumor

Gene	log2FC (shrunk)	padj
TEDC2	2.05	1.3e-30
KIF18B	2.81	3.6e-30
ESM1	4.40	7.4e-30
COL10A1	6.71	2.8e-29
IQGAP3	2.21	1.2e-27
MMP11	5.32	2.5e-27

Most significant — downregulated in tumor

Gene	log2FC (shrunk)	padj
EPM2A	−2.69	7.1e-44
SLMAP	−2.65	5.6e-42
PLCD4	−2.93	1.7e-40
LMOD3	−3.89	2.1e-38
SMTN	−3.28	1.8e-36
CSRP1	−3.36	1.4e-35

Largest fold changes

Up: PRSS56 (11.0), GC (9.9), KRT38 (9.7), SSX1 (9.6), FABP1 (8.7)
Down: HCG22 (−7.0), MUC21 (−6.2), MYOC (−5.4), SYNM (−5.3), PI16 (−5.3), MYH11 (−5.2)
💡 Interpretation & Conclusions
Large transcriptional reprogramming in bladder cancer. Almost 2,000 genes pass a strict threshold (padj < 0.05, ≥ 4-fold change), with more genes gained (1,126) than lost (799) in tumors.
Upregulated genes reflect proliferation and genome instability. Top tumor-upregulated genes include cell-cycle/mitosis and DNA-repair-related genes (CDK1, KIF18B, HJURP, TROAP, UHRF1, EME1, XRCC2, IQGAP3), consistent with the high proliferation rate of tumor cells.
Extracellular-matrix / invasion genes are up. MMP11 and COL10A1 are associated with matrix remodeling and tumor invasion/stroma reaction, and ESM1 with angiogenesis — all frequently reported in several carcinomas.
Downregulated genes are dominated by muscle and cytoskeletal genes. LMOD3, MYOM1, KLHL41, SMTN, TPM1, CSRP1, MYH11, ACTC1, SYNM and related genes are typical of smooth/striated muscle. Their decrease most likely reflects a difference in tissue composition (normal bladder samples contain more muscle wall, while the tumor is dominated by urothelial cancer cells) and/or the loss of differentiated smooth-muscle features — not necessarily a cancer-driver mechanism. This is an important caveat when interpreting DEGs from bulk tissue.
Several cancer–testis and tissue-ectopic genes appear strongly up (e.g. SSX1, PRSS56, CST1, and in the unshrunk results CTAG2, BAGE2), which could be interesting candidates for biomarker/immunotherapy follow-up, but they need validation (often low expression).
Normal vs tumor separation is clear in the DEGs but only partial in PCA. The heatmap of top DEGs separates the groups cleanly, while PCA on the global expression shows tumor heterogeneity dominating the main axes.
⚠️ Limitations
Unbalanced groups: 409 tumors vs only 19 normals.
Bulk RNA-seq: DEGs mix true tumor-cell changes with differences in cell-type composition (muscle, stroma, immune cells, tumor purity).
No covariate adjustment: the model is ~ Sample.Type only; clinical covariates (sex, age, stage, batch/plate, tissue source) were not included. Unpaired design was used even though some normals may come from the same patients as tumors.
Strict LFC cutoff (|log2FC| > 2) excludes many highly significant but smaller changes; a more permissive cutoff (e.g. |log2FC| > 1) would increase sensitivity.
Low-count genes can show inflated fold changes (e.g. CT45A10); LFC shrinkage and an expression filter help.
Results are associations, not proof of function; findings need experimental or independent-cohort validation.
🔭 Possible Next Steps
Functional enrichment (GO, KEGG, Reactome) and GSEA on the up/down lists.
Pre-filter low-count genes and add covariates to the model.
Use paired analysis for patients having both tumor and normal samples.
Subtype analysis (e.g. luminal vs basal) and survival analysis of top genes.
Validate candidate genes in independent datasets (GEO).
📁 Output file columns

baseMean (mean normalized count), log2FoldChange (Tumor vs Normal), lfcSE, stat, pvalue, padj (BH-adjusted). The shrunk file has no stat column.

📚 References
Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology, 2014.
The Cancer Genome Atlas Research Network. Comprehensive molecular characterization of urothelial bladder carcinoma. Nature, 2014.
👤 Author

Abdelkareem hassan / abdelkareemhassan3@gmail.com / https://www.linkedin.com/in/abdelkareem-hassan/ .
