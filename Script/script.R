# ================================================================
# Differential Expression Analysis: Primary Tumor vs Solid Tissue Normal
# ================================================================

# ---- 1. Load packages ----
library(DESeq2)
library(apeglm)
library(ggplot2)
library(pheatmap)

# ---- 2. Load data (select files interactively) ----
# Raw counts (rows = genes, columns = samples)
count <- as.matrix(read.csv(file.choose(), row.names = 1))
# Metadata (rows = samples)
sample <- read.csv(file.choose(), row.names = 1)


# ---- 3. Inspect data ----
head(count)
dim(count)

head(sample)
table(sample$Sample.Type)
dim(sample)

hist(count, col = "red", main = "Histogram", breaks = 10)
hist(log2(count + 1), col = "red", main = "Distribution of log2(count+1)")


# ---- 4. Check sample consistency ----
all(colnames(count) == rownames(sample))
anyNA(sample)

# Reorder metadata to match the counts columns
sample <- sample[colnames(count), , drop = FALSE]
all(colnames(count) == rownames(sample))   # must be TRUE

genes <- row.names(count)


# ---- 5. Define groups & set reference level ----
cond1 <- "Primary Tumor"          # group of interest (numerator)
cond2 <- "Solid Tissue Normal"    # reference group (baseline)

sample$Sample.Type <- factor(sample$Sample.Type)
sample$Sample.Type <- relevel(sample$Sample.Type, ref = cond2)


# ---- 6. Build DESeq2 object & pre-filter low-count genes ----
dds <- DESeqDataSetFromMatrix(countData = count,
                              colData   = sample,
                              design    = ~ Sample.Type)

smallest_group <- min(table(sample$Sample.Type))
keep <- rowSums(counts(dds) >= 10) >= smallest_group
dds_filt <- dds[keep, ]


# ---- 6b. Standard DESeq2 run on ALL genes (no filtering, no shrinkage) ----
# Produces the original DEG-results.csv (2,394 DEGs)
dds.run <- DESeq(dds)
res <- results(dds.run, contrast = c("Sample.Type", cond1, cond2))
res <- res[!is.na(res$padj), ]
deseq.deg <- res[res$padj < 0.05 & abs(res$log2FoldChange) > 2, ]
nrow(deseq.deg)                       # expected: 2394

write.csv(as.matrix(deseq.deg), file = "DEG-results.csv",
          quote = FALSE, row.names = TRUE)


# ---- 7. Run DESeq2 & log2FC shrinkage (apeglm) ----
dds_filt.run <- DESeq(dds_filt)

# Extract results for Primary Tumor vs Solid Tissue Normal
res_filt <- results(dds_filt.run, contrast = c("Sample.Type", cond1, cond2))
res_filt <- res_filt[!is.na(res_filt$padj), ]

# Shrink log2FoldChange using apeglm in the same contrast direction
coef_name <- resultsNames(dds_filt.run)[2]
res_shrunk <- lfcShrink(dds_filt.run, coef = coef_name, type = "apeglm")
res_shrunk <- res_shrunk[rownames(res_filt), ]
res_shrunk$padj <- res_filt$padj

# Sanity check on shrunk fold changes and CT45A10
range(res_shrunk$log2FoldChange)
"CT45A10" %in% rownames(res_shrunk)


# ---- 8. Filter significant DEGs & save results ----
# Thresholds: padj < 0.05 and |log2FC| > 2
deg_shrunk <- res_shrunk[res_shrunk$padj < 0.05 &
                         abs(res_shrunk$log2FoldChange) > 2, ]
nrow(deg_shrunk)
head(deg_shrunk[order(deg_shrunk$padj), ], 5)

write.csv(as.data.frame(res_shrunk), file = "DEG-results_all_shrunk.csv",
          quote = FALSE, row.names = TRUE)
write.csv(as.data.frame(deg_shrunk), file = "DEG-results_filtered_shrunk.csv",
          quote = FALSE, row.names = TRUE)


# ---- 9. Separate Up- and Down-regulated DEGs ----
up_deg   <- deg_shrunk[deg_shrunk$log2FoldChange > 2, ]
down_deg <- deg_shrunk[deg_shrunk$log2FoldChange < -2, ]

cat("Up-regulated genes:", nrow(up_deg), "\n")
cat("Down-regulated genes:", nrow(down_deg), "\n")

head(up_deg[order(up_deg$padj), ], 5)
head(down_deg[order(down_deg$padj), ], 5)

write.csv(as.data.frame(up_deg),   file = "DEG_Up_PrimaryTumor_vs_Normal.csv",
          quote = FALSE, row.names = TRUE)
write.csv(as.data.frame(down_deg), file = "DEG_Down_PrimaryTumor_vs_Normal.csv",
          quote = FALSE, row.names = TRUE)


# ================================================================
# 10. Volcano plot
# ================================================================
volcano <- as.data.frame(res_shrunk)
volcano$status <- "Not Significant"
volcano$status[volcano$padj < 0.05 & volcano$log2FoldChange > 2]  <- "Up"
volcano$status[volcano$padj < 0.05 & volcano$log2FoldChange < -2] <- "Down"
table(volcano$status)

ggplot(volcano, aes(x = log2FoldChange, y = -log10(padj), color = status)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue",
                                "Not Significant" = "grey")) +
  geom_vline(xintercept = c(-2, 2), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "Volcano Plot: Primary Tumor vs Solid Tissue Normal",
       x     = "log2FoldChange (shrunk)",
       y     = "-log10(padj)") +
  theme_bw()

ggsave("Volcano_plot.png", width = 7, height = 6, dpi = 300)


# ================================================================
# 11. PCA plot
# ================================================================
vsd <- vst(dds_filt.run, blind = FALSE)
dim(vsd)
dim(count)

plotPCA(vsd, intgroup = "Sample.Type", ntop = 1000)
ggsave("PCA_plot.png", width = 7, height = 6, dpi = 300)


# ================================================================
# 12. Heatmap (top 50 DEGs)
# ================================================================
deg_ordered <- deg_shrunk[order(deg_shrunk$padj), ]
top50 <- rownames(deg_ordered)[seq_len(min(50, nrow(deg_ordered)))]
length(top50)
head(top50)

# Expression values (vst) for top 50 DEGs
mat <- assay(vsd)[top50, ]
dim(mat)

# Annotation bar (Primary Tumor / Solid Tissue Normal)
annotation_col <- data.frame(Sample.Type = sample$Sample.Type,
                             row.names   = rownames(sample))
annotation_col <- annotation_col[colnames(mat), , drop = FALSE]
annotation_col$Sample.Type <- factor(annotation_col$Sample.Type, levels = c(cond1, cond2))
all(rownames(annotation_col) == colnames(mat))    # must be TRUE

# Scale each gene (row) and clip z-scores to [-2, 2]
mat_scaled <- t(scale(t(mat)))
mat_scaled[mat_scaled > 2]  <- 2
mat_scaled[mat_scaled < -2] <- -2
range(mat_scaled)                                 # should be within [-2, 2]

# Order samples by group while preserving alignment
ord <- order(annotation_col$Sample.Type)
mat_scaled <- mat_scaled[, ord]
annotation_col2 <- annotation_col[ord, , drop = FALSE]
all(rownames(annotation_col2) == colnames(mat_scaled))   # must be TRUE

# Draw and save directly to a file
pheatmap(mat_scaled,
         annotation_col = annotation_col2,
         cluster_cols   = FALSE,
         show_colnames  = FALSE,
         fontsize_row   = 8,
         main           = "Top 50 DEGs: Primary Tumor vs Solid Tissue Normal",
         filename       = "heatmap_top50.png",
         width          = 8,
         height         = 7)
